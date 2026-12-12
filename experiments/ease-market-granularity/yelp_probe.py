"""Development comparisons at the previously selected positive and degree background."""

import numpy as np
from arms import (
    Branch,
    group_branch,
    groups_for,
    permute_markets,
    pool_small,
    source_diagnostics,
    target_mean,
    target_score,
)
from common import OUT, load, yelp_bank, yelp_cohorts, yelp_train
from metrics import sweep
from range_rank import components
from ranking import Scorer
from study import write_rows
from tables import degree_reference, empirical_cell_mean, market_reference
from worlds import RESULT, checked_length

SLOPES = (
    -16,
    -8,
    -4,
    -2,
    -1,
    -0.5,
    -0.25,
    -0.125,
    0,
    0.125,
    0.25,
    0.5,
    0.75,
    1,
    1.25,
    1.5,
    1.75,
    2,
    3,
    4,
    8,
    16,
)


def yelp_basis():
    x, market = yelp_train()
    sc = Scorer(x, yelp_bank())
    d = degree_reference(sc)
    params = load(RESULT / "screen/00-pilot.json")
    selected = params["selection"]["primary"]
    a, c, _ = selected["degree"]
    scale = sc.scale(d)
    assert (a, c, selected["full"][2]) == (-2.5, 2.0, 1.75)
    return sc, market, d, (a, c * scale)


def structures(sc, market):
    length = checked_length("training")
    codes = groups_for("exact", sc.freq, market)
    yield "M", Branch(explicit=sc.negative).score
    yield "N", market_reference(sc.freq, market, length).score
    yield "A", empirical_cell_mean(sc.negative, codes).score
    target = target_mean(sc, codes)
    yield "target_class", lambda h: target_score(target, h)
    yield "Q", group_branch(sc, codes, weighted=False).score
    for name in ("degree", "octave", "market", "both", "backoff", "permuted"):
        c = permute_markets(market, sc.freq, 12027) if name == "permuted" else market
        groups = groups_for("both" if name in ("backoff", "permuted") else name, sc.freq, c)
        if name == "backoff":
            groups = pool_small(groups, sc.freq)
        for reuse in (False, True):
            yield name + ("_mask" if reuse else ""), group_branch(sc, groups, reuse=reuse).score


def main():
    sc, market, d, (a, gamma) = yelp_basis()
    fold = yelp_cohorts()[0]
    rows = []
    for name, predict in structures(sc, market):
        scores = []
        offset = 0
        for p, e, _, _, labels, _, n in components(sc, fold, d, sc.scale(d)):
            part = fold.h[offset : offset + len(p)]
            off = p + np.float32(a) * e + np.float32(gamma) * n
            scores.append(sweep(off, predict(part) - n, SLOPES, labels)[:, :, 0])
            offset += len(p)
        v = np.concatenate(scores).mean(0)
        for b, score in zip(SLOPES, v):
            rows.append(
                {"method": name, "beta": b, "screen100": score, "gain": score - v[SLOPES.index(0)]}
            )
        print(
            name,
            "best beta",
            SLOPES[np.argmax(v)],
            "best",
            v.max(),
            "frozen",
            v[SLOPES.index(1.75)],
            flush=True,
        )
        write_rows(OUT / "development/screen-replacements.csv", rows)
    exposure = []
    for name in ("degree", "octave", "market", "both", "backoff", "exact"):
        groups = groups_for("both" if name == "backoff" else name, sc.freq, market)
        if name == "backoff":
            groups = pool_small(groups, sc.freq)
        exposure.append({"method": name, **source_diagnostics(sc, groups, fold.h)})
    write_rows(OUT / "development/identity-exposure.csv", exposure)


if __name__ == "__main__":
    main()
