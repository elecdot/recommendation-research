"""Post-review held-profile checks for H, keeping M and adding exactly the positive-position change."""

import argparse
import sys
from collections import defaultdict

import numpy as np
from common import CACHE, HERE, OUT, save_arrays
from context import context, features
from metrics import paired, stable_top
from operating import selected
from sealed import open_role, verify
from study import write_rows
from supplement import CORRECTED, make
from utility import compare, partitions

KEYS = ("F", "C", "G", "H")
PAIRS = (("G", "F"), ("G", "C"), ("H", "F"), ("G", "H"), ("F", "C"))


def rows(name, role):
    ctx = context(name)
    arm = make(ctx, CORRECTED, None)
    b = selected(name, "full")
    f = open_role(name, role, True)

    def iterate():
        for h, y, _, _, d, m, base in features(ctx, f):
            g = arm.groups.score(h)
            marker = -(h @ arm.explicit).toarray()
            yield y, base, d, m, g, marker

    return f.y, [(1, iterate)], ctx.sc.freq, ctx.market, b


def contexts(which, depth):
    sys.path.insert(0, str(HERE / "fragment"))
    from cohorts import sample
    from scorers import controller, inputs, multiplication, queries

    f = sample("test")
    sc, codes, d, x = inputs(which, "intact")
    c = controller(sc, codes, which, "intact", d, x)
    market = context("fsq").market

    def iterate():
        for start, end, h, y in queries(f, depth):
            p = multiplication(h, sc.positive)
            m = multiplication(h, sc.negative)
            g = c.original.groups.score(h)
            marker = -multiplication(h, c.original.explicit)
            v = h[:, sc.warm]
            e = (v @ sc.octave_hist.T).toarray() @ sc.mean
            r = (v @ sc.degree_hist.T).toarray() @ np.asarray(d, np.float32)
            degree = np.zeros_like(p)
            degree[:, sc.warm] = r[:, sc.codes]
            base = p - 1.5 * e + np.float32(c.gamma) * degree
            yield y, base, degree, m, g, marker

    return f.y, [(6 // depth, iterate)], sc.freq, market, 1.0


def values(inputs):
    targets, batches, freq, market, b = inputs
    codes = dict(partitions(market, freq))["market_degree"]
    n = targets.shape[0]
    totals = targets.getnnz(axis=0)
    metric = defaultdict(list)
    for repeats, items in batches:
        for y, base, d, m, g, z in items():
            assert z.min() >= 0
            beta = np.float32(b)
            scores = np.ascontiguousarray(
                np.stack([base + beta * (v - d) for v in (m, g - z, g, m + z)]), np.float32
            )
            np.testing.assert_allclose(
                scores[3] - scores[0], scores[2] - scores[1], atol=2e-6, rtol=0
            )
            ids = np.array(
                [[stable_top(v, row) for v, row in zip(order, y)] for order in scores],
                dtype=np.uint16,
            )
            utility, win, supported = compare(y, scores, ids, codes, [(j, j) for j in range(4)])
            truth = np.take_along_axis(
                np.broadcast_to(y, scores.shape), ids.astype(np.int32), axis=2
            )
            macro = (truth / np.maximum(1, totals[ids])).sum(2).T * n / np.count_nonzero(totals)
            recall = (truth.sum(2) / (y == 1).sum(1)).T
            auc = np.divide(
                win[:, :, 0],
                supported[:, 0, None],
                out=np.zeros_like(utility),
                where=supported[:, 0, None] > 0,
            )
            metric["matched"].append((supported[:, 0] > 0).astype(float)[:, None])
            for label, x in (("ndcg", utility), ("item", macro), ("user", recall), ("auc", auc)):
                metric[label].append(x)

    # The three length-two requests for a user are contiguous within each batch of <=32 users.
    def merge(data):
        chunks = []
        for j in range(0, len(data), repeats):
            chunks.append(np.mean(data[j : j + repeats], axis=0))
        a = np.concatenate(chunks)
        assert len(a) == n
        return a

    aggregated = {label: merge(v) for label, v in metric.items()}
    return aggregated


def effects(dataset, arr):
    result = []
    for name, key in (
        ("ndcg100", "ndcg"),
        ("matched_auc", "auc"),
        ("item_macro_recall", "item"),
        ("user_macro_recall", "user"),
    ):
        scores = arr[key]
        if key == "auc":
            scores = scores[arr["matched"][:, 0] > 0]
        lookup = dict(zip(KEYS, scores.T))
        for a, b in PAIRS:
            result.append(
                dict(dataset=dataset, metric=name, lhs=a, rhs=b, **paired(lookup[a], lookup[b]))
            )
        result.append(
            dict(
                dataset=dataset,
                metric=name,
                lhs="G-C",
                rhs="H-F",
                **paired(lookup["G"] - lookup["C"], lookup["H"] - lookup["F"]),
            )
        )
    return result


def execute(name, role):
    verify(name)
    key = f"{name}-{role}"
    target = OUT / "assessment" / key
    actual = values(rows(name, role))
    with np.load(CACHE / name / "events" / role / "paired-support.npz") as original:
        for i, method in enumerate(("M", "C", "G", "M_plus")):
            np.testing.assert_allclose(original[method], actual["ndcg"][:, i], atol=2.0e-13, rtol=0)
    save_arrays(CACHE / name / "events" / role / "reward.npz", **actual)
    result = effects(key, actual)
    write_rows(target / "reward.csv", result)
    print(key, [(v["lhs"], v["rhs"], round(v["delta"], 7)) for v in result[:6]], flush=True)


def fragment():
    sys.path.insert(0, str(HERE / "fragment"))
    from cohorts import RESULT, WORK
    from decision import open_test
    from scorers import cached

    open_test()
    details = []
    for which in (-1, 0):
        with np.load(cached(which, "intact", "test")) as archive:
            scores = {}
            for depth in (2, 6):
                data = values(contexts(which, depth))
                for i, ref in enumerate(("BM", "BC", "BG")):
                    np.testing.assert_allclose(
                        data["ndcg"][:, i], archive[ref + str(depth)], rtol=0, atol=2.0e-13
                    )
                save_arrays(WORK / f"reward-{which}-{depth}.npz", **data)
                scores[depth] = data["ndcg"][:, 2] - data["ndcg"][:, 0]
                tag = f"fit{which}-depth{depth}"
                details.extend(effects(tag, data))
            details.append(
                dict(
                    dataset=f"fit{which}",
                    metric="ndcg100",
                    lhs="G-F at two",
                    rhs="G-F at six",
                    **paired(scores[2], scores[6]),
                )
            )
            print(which, details[-1], flush=True)
    write_rows(RESULT / "reward.csv", details)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target", nargs="+", choices=("fragment", "yelp", "bright", "fsq"))
    for k in p.parse_args().target:
        if k == "fragment":
            fragment()
        elif k == "yelp":
            execute(k, "development")
        elif k == "fsq":
            execute(k, "test")
            execute(k, "chronology")
        else:
            execute(k, "test")
