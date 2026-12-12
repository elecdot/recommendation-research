"""Swap within-market orders between two archived Yelp rules on screening users only."""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ease-background-range"))
from range_rank import components
from settings import fold_for, load_model
from workspace import OUT, read, read_json, write_rows

K = 100


def grouped_positions(order, groups):
    """Positions grouped by known market, retaining the scorer's order within each group."""
    labels = groups[order]
    positions = np.flatnonzero(labels >= 0)
    return positions[np.argsort(labels[positions], kind="stable")]


def swap_orders(off, on, groups):
    # Process the entire eligible catalog so an item below K can enter its group's top slots.
    from_off, from_on = (grouped_positions(order, groups) for order in (off, on))
    np.testing.assert_array_equal(groups[off[from_off]], groups[on[from_on]])
    within_on, within_off = off.copy(), on.copy()
    within_on[from_off] = on[from_on]
    within_off[from_on] = off[from_off]
    return within_on, within_off


def main():
    # The range experiment's workspace adds the historical scorer and city lookup to sys.path.
    from city import cities

    setting = "yelp-pilot"
    base = OUT / "screen" / setting
    lock = read_json(base / "lock.json")
    rules = lock["sets"]["finite"]
    a, c, _ = rules["degree"]
    beta = rules["full"][2]
    sc, table, scale = load_model(setting)
    fold = fold_for(setting, "screen")
    market = cities()
    assert len(market) == fold.h.shape[1] and len(fold.sample) == lock["screen_users"]
    # Bin zero is reserved for train-cold items. Positive counts use [1,2), [2,4), ...
    octave = np.zeros_like(sc.freq)
    octave[sc.warm] = 1 + np.floor(np.log2(sc.freq[sc.warm])).astype(int)
    groups = {
        "market": market,
        "market_and_octave": market * (octave.max() + 1) + octave,
    }
    events = {key: [] for key in groups}
    replacements = {key: [] for key in groups}
    discount = 1 / np.log2(np.arange(K) + 2)
    ideal = np.cumsum(discount)
    for p, e, _, _, labels, m, n in components(sc, fold, table, scale):
        baseline = p + np.float32(a) * e + np.float32(c * scale) * n
        augmented = baseline + np.float32(beta) * (m - n)
        for target, left, right in zip(labels, baseline, augmented):
            eligible = np.flatnonzero(target != -2)
            off, on = (
                eligible[np.argsort(-s[eligible], kind="stable")] for s in (left, right)
            )
            norm = ideal[min(K, np.count_nonzero(target == 1)) - 1]
            for key, group in groups.items():
                hybrids = swap_orders(off, on, group)
                replacements[key].append(
                    [
                        np.count_nonzero(~np.isin(hybrid[:K], original[:K]))
                        for hybrid, original in zip(hybrids, (off, on))
                    ]
                )
                events[key].append(
                    [
                        np.dot(target[order[:K]] == 1, discount) / norm
                        for order in (off, on, *hybrids)
                    ]
                )
    prior = next(
        r for r in read(base / "direct-vs-full.csv") if r["analysis"] == "finite"
    )
    assert float(prior["direct_beta"]) == beta
    rows = []
    for key, outcomes in events.items():
        off, on, within_on, within_off = np.asarray(outcomes).T
        off_changes, on_changes = np.mean(replacements[key], axis=0)
        np.testing.assert_allclose(
            [on.mean(), (on - off).mean()],
            [float(prior["direct_screen_ndcg100"]), float(prior["direct_minus_zero"])],
            atol=1e-12,
            rtol=0,
        )
        rows.append(
            {
                "fixed_slots": key,
                "users": len(off),
                "k": K,
                "off": off.mean(),
                "on": on.mean(),
                "full_gain": (on - off).mean(),
                "off_slots_on_order": within_on.mean(),
                "gain_at_off_slots": (within_on - off).mean(),
                "on_slots_off_order": within_off.mean(),
                "gain_at_on_slots": (on - within_off).mean(),
                "mean_top100_replacements_off_slots": off_changes,
                "mean_top100_replacements_on_slots": on_changes,
            }
        )
    write_rows(HERE / "screen.csv", rows)


if __name__ == "__main__":
    main()
