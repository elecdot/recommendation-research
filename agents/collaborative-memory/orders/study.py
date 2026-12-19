"""Three ordered phases. Keep member data, policies and per-person results private."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import NormalDist
from zipfile import ZipFile

import numpy as np

from moments import ATOM, BLOCK, NB, NQ, OBS, empirical, expected, fit, signs

ROOT = Path(__file__).resolve().parents[3] / "artifacts/collaborative-memory/orders"
SOURCE = "4f8bbf3acd6f796cb3d0add6c73c394664982c57d3b48e75e92014e5278558a8"
MEMBER = "sushi3-2016/sushi3a.5000.10.order"
SPLIT = dict(zip("TSGE", np.split(np.random.default_rng(461903).permutation(5000), [2000, 2500, 3000])))
K = 315
COST = 0.0001
LISTS = ("frequency", "training", "raw", "projected", "public")
BETS = np.array([.125, .25, .5, .75, 1.])
METHODS = ("me6", "full", "me3", "zero", "single", *LISTS)
COMPARISONS = (
    ("full", "me6"), ("me6", "me3"), ("projected", "me6"),
    ("projected", "frequency"), ("projected", "training"), ("cautious", "new_me6")
)
CRIT = NormalDist().inv_cdf(1 - .05 / (2 * len(COMPARISONS)))


def cohort(roles, archive=ROOT / "sushi3-2016.zip"):
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == SOURCE
    ids = np.concatenate([SPLIT[r] for r in roles])
    take = np.full(5000, -1)
    take[ids] = np.arange(len(ids))
    matrix = np.empty((len(ids), 10), dtype=int)
    kept = 0
    with ZipFile(archive) as z, z.open(MEMBER) as stream:
        assert next(stream).split() == [b"10", b"1"]
        for i, line in enumerate(stream):
            if take[i] == -1:
                continue  # No parsing or decoding of other survey records.
            start, width, *row = map(int, line.split())
            assert (start, width) == (0, 10) and sorted(row) == list(range(10))
            matrix[take[i]] = row
            kept += 1
    assert i == 4999 and kept == len(ids)
    return signs(matrix)


def digest(bits):
    return hashlib.sha256(np.ascontiguousarray(bits, dtype=np.uint8).tobytes()).hexdigest()


def mask(score):
    # Original index order is lexicographic in (six-set, sorted pairs).
    top = np.argsort(-np.round(score, 12), kind="stable")[:K]
    return np.isin(np.arange(NB), top)


def public_mask():
    return np.isin(np.arange(NB), np.random.default_rng(461911).permutation(NB)[:K])


def selection(train, calibration):
    actions, model, diagnostics = fit(train)
    frequency, training_joint = empirical(train)
    weight = (actions["full"] - actions["me6"]) // 2
    feature = dict(
        constant=np.ones(NB), changed=np.abs(weight).mean(axis=(1, 2)),
        frequency=expected(abs(weight), frequency),
        training=expected(weight, training_joint),
        me6=expected(weight, model["me6"]), me3=expected(weight, model["me3"]),
        zero=expected(weight, model["zero"]),
    )
    design = np.column_stack(list(feature.values()))
    raw = expected(weight, empirical(calibration)[1])
    coef, _, rank, _ = np.linalg.lstsq(design, raw, rcond=1e-10)
    predicted = design @ coef
    score = dict(frequency=feature["frequency"], training=feature["training"],
                 raw=raw, projected=predicted)
    subsets = {k: mask(v) for k, v in score.items()}
    subsets["public"] = public_mask()
    scores = dict(training=score["training"], calibration=raw, projected=predicted)
    info = dict(
        split={k: len(v) for k, v in SPLIT.items()}, source=SOURCE, diagnostics=diagnostics,
        coefficients=dict(zip(feature, map(float, coef))), rank=int(rank), lists={},
        all_1k={k: float(v.mean() * 1000) for k, v in scores.items()},
        fitted_score_digest_1e12=hashlib.sha256(
            np.rint(1e12 * predicted).astype("<i8").tobytes()).hexdigest()
    )
    for k, keep in subsets.items():
        assert keep.sum() == K
        actions[k] = np.where(keep[:, None, None], actions["full"], actions["me6"])
        info["lists"][k] = dict(
            mask_digest=digest(keep),
            changed=int(np.sum(actions[k] != actions["me6"])),
            forecast_1k={name: float(values[keep].sum() * 1000 / NB)
                         for name, values in scores.items()}
        )
    return actions, info


def encode(x):
    """Block patterns, preceding the lookup of exact person-level hit sums."""
    code = np.zeros((len(x), NB), np.uint8)
    for c in BLOCK.T:
        code *= 2
        code += x[:, c] > 0
    return code


def hit_table(action):
    """Count hits across the three target choices for every signed atom."""
    table = np.zeros((NB, 8), np.int8)
    for t, (a, b) in enumerate(OBS):
        h = 2 * (ATOM[:, a] > 0).astype(int) + (ATOM[:, b] > 0)
        table += action[:, t, h] == ATOM[:, t]
    return table


def hits(tab, code):
    return tab[np.arange(NB), code].sum(axis=1)


def gates(gain_counts, bound_count, price=COST):
    """Use exact thresholds. The original small-sample display is kept if accurate."""
    if not bound_count and not price:
        return dict(point=False, cautious=False, statistic=None)
    assert np.abs(gain_counts).max() <= bound_count
    if price == COST:
        point = int(gain_counts.sum()) * 10000 > NQ * len(gain_counts)
    else:
        assert price == 0
        point = int(gain_counts.sum()) > 0
    ratio = (gain_counts - price * NQ) / (bound_count + price * NQ)
    factors = 1 + BETS[:, None] * ratio
    assert np.min(factors) >= 0
    # Exact product check added after the registered experiment. Direct
    # floating products can overflow on long streams even for small final values.
    offset = NQ if price else 0
    unit = 10000 * int(bound_count) + offset
    v, n = np.unique(gain_counts, return_counts=True)
    assert np.array_equal(v, v.astype(np.int64))
    num = sum(math.prod((8 * unit + k * (10000 * int(g) - offset)) ** int(count)
                        for g, count in zip(v, n, strict=True))
              for k in (1, 2, 4, 6, 8))
    den = 5 * (8 * unit) ** len(gain_counts)
    decision = num >= 20 * den
    try:
        exact_display = num / den
    except OverflowError:
        return dict(point=point, cautious=decision, statistic=None,
                    log_statistic=math.log(num) - math.log(den))
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        value = float(np.prod(factors, axis=1).mean())
    if not math.isclose(value, exact_display, rel_tol=1e-12) or (value >= 20) != decision:
        value = exact_display
    return dict(point=point, cautious=decision, statistic=value)


def summary(counts):
    return dict(mean=float(counts.mean() * 1000 / NQ),
                se=float(counts.std(ddof=1) * 1000 / (NQ * np.sqrt(len(counts)))))


def acquire(actions, old, extra):
    result = actions.copy()
    c = encode(extra)
    base = hits(hit_table(result["me6"]), c)
    gain = {k: hits(hit_table(rule), c) - base for k, rule in result.items()}
    b = int((result["projected"] != result["me6"]).any(axis=2).sum())
    gate = gates(gain["projected"], b)
    free = gates(gain["projected"], b, 0.)
    for label in ("point", "cautious"):
        result[label] = result["projected" if gate[label] else "me6"]
    updated, _, diagnostics = fit(np.vstack((old, extra)), controls=False)
    for k, rule in updated.items():
        result["new_" + k] = rule
    return result, dict(
        changed_targets=b, charge=COST, gates=gate, free=free,
        gains_1k={k: summary(v) for k, v in gain.items()}, refreshed=diagnostics
    )


def contrast(a, b, code, ha, hb, charge=0.):
    """Benefit and harm before price. Count only different predictions."""
    count = ha - hb
    different = (a != b).astype(np.int8)
    # 0/1 entries are counted on the observed context irrespective of the target.
    freq = np.zeros((NB, 8), np.int8)
    for t, (j, k) in enumerate(OBS):
        pos = 2 * (ATOM[:, j] > 0).astype(int) + (ATOM[:, k] > 0)
        freq += different[:, t, pos]
    changes = hits(freq, code)
    gains, losses = changes + count, changes - count
    assert not np.any((gains | losses) & 1) and min(gains.min(), losses.min()) >= 0
    gain, loss = int(gains.sum()) // 2, int(losses.sum()) // 2
    d = summary(count)
    d.update(changed_cells=int(different.sum()), benefits=gain, harms=loss,
             better_off=int(np.sum(count > 0)), worse_off=int(np.sum(count < 0)),
             charge_1k=charge * 1000, net_1k=d["mean"] - charge * 1000)
    if not different.any():
        rad, method = 0., "identical"
    elif count.min() == count.max():
        u = different.any(axis=2).mean() * 1000
        rad = float(u * np.sqrt(2 * np.log(2 * len(COMPARISONS) / .05) / len(code)))
        method = "Hoeffding"
    else:
        rad, method = CRIT * d["se"], "normal"
    d.update(interval=[d["net_1k"] - rad, d["net_1k"] + rad], method=method)
    return d


def evaluate(actions, gate, test):
    code = encode(test)
    per_person = {k: hits(hit_table(p), code) for k, p in actions.items()}
    charge = {k: COST * int(gate["gates"][k]) for k in ("point", "cautious")}
    measures, primary = {}, {}
    for k, rule in actions.items():
        d = contrast(rule, actions["me6"], code, per_person[k], per_person["me6"],
                     charge.get(k, 0.))
        for key in ("method", "interval"):
            d.pop(key)
        d["hits"] = int(per_person[k].sum())
        d["hit_1k"] = summary(per_person[k])["mean"]
        measures[k] = d
    for a, b in COMPARISONS:
        primary[a + "_minus_" + b] = contrast(
            actions[a], actions[b], code, per_person[a], per_person[b],
            charge.get(a, 0.) - charge.get(b, 0.))
    weight = (actions["full"] - actions["me6"]) // 2
    hindsight = expected(weight, empirical(test)[1])
    assert abs(hindsight.mean() * 1000 - measures["full"]["mean"]) < 1e-9
    return dict(n=len(test), requests=NQ * len(test),
                hindsight_1k=float(hindsight[mask(hindsight)].sum() * 1000 / NB),
                comparison_to_old_me6=measures, primary=primary, critical=CRIT)


def costs():
    def bits(n):
        return (n - 1).bit_length()

    return dict(identities=bits(math.comb(NB, K)), supplement_counts=bits(2001) * K,
                public_table=1035 * bits(2001), full_archive=2000 * bits(math.factorial(10)),
                fixed_response_map=4 * NQ, updated_table=1035 * bits(3001),
                all_triples=NB * bits(2001))


def lock(actions):
    return {k: digest(v > 0) for k, v in actions.items()}


def resume(stage, private, out):
    with np.load(private / (stage + ".npz"), allow_pickle=False) as data:
        actions = dict(data)
    record = json.loads((out / (stage + ".json")).read_text())
    assert lock(actions) == record["digests"]
    assert all(v.shape == (NB, 3, 4) and np.all(np.abs(v) == 1) for v in actions.values())
    return actions, record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("select", "gate", "test"))
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--private", type=Path, default=ROOT / "fitted")
    args = parser.parse_args()
    name, private, out = args.stage, args.private.resolve(), args.out.resolve()
    assert private.is_relative_to(ROOT) or private.is_relative_to("/tmp")
    if name == "select":
        actions, record = selection(cohort("T"), cohort("S"))
        record["cost_bits"] = costs()
    elif name == "gate":
        previous, _ = resume("select", private, out)
        actions, record = acquire(previous, cohort("TS"), cohort("G"))
    else:
        previous, gate = resume("gate", private, out)
        record = evaluate(previous, gate, cohort("E"))
    if name != "test":
        private.mkdir(exist_ok=True, parents=True)
        np.savez_compressed(private / (name + ".npz"), **actions)
        record["digests"] = lock(actions)
    out.mkdir(parents=True, exist_ok=True)
    path = out / (name + ".json")
    path.write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(path)


if __name__ == "__main__":
    main()
