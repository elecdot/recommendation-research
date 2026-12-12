"""Post-review controls. Change the degree subtraction or positive marker without changing slopes."""

import argparse

import numpy as np
from assess import locked
from banks import context as new_context
from population import RESULT
from scipy import sparse
from split import profiles as new_profiles

# isort: split
from collections import defaultdict

from common import CACHE, OUT, digest, load
from context import context, features
from metrics import paired, rank, stable_top
from operating import selected
from sealed import open_role, verify
from study import write_rows
from supplement import CORRECTED, make
from tables import subtract_at_support


def scale(m, freq):
    return float(np.sum(m.T @ freq.astype(float)))


def markers(ctx):
    sc = ctx.sc
    preferred = -make(ctx, CORRECTED, None).explicit
    goal = scale(preferred, sc.freq)
    candidates = {
        "H": preferred,
        "flat": sc.positive.sign(),
        "octave_M": subtract_at_support(
            make(ctx, "alt:octave:nonzero_mean", None).groups, sc.positive
        ),
        "group_P": subtract_at_support(
            make(ctx, "alt:visits-64:positive_plain", None).groups, sc.positive
        ),
    }
    degree = sc.positive.copy()
    degree.data = sc.freq[degree.indices].astype(np.float32)
    candidates["degree"] = degree
    records = []
    for key, term in candidates.items():
        before = scale(term, sc.freq)
        term.data *= np.float32(goal / before)
        after = scale(term, sc.freq)
        np.testing.assert_allclose(after, goal, rtol=1.0e-6)
        assert term.multiply(sc.positive).nnz == term.nnz
        records.append(
            {
                "marker": key,
                "entries": term.nnz,
                "raw": before,
                "multiplier": goal / before,
                "total": after,
            }
        )
    return candidates, records


def run(name, role):
    if name == "transfer":
        locked()
        ctx = new_context()
        fold = new_profiles("test")
        b = load(RESULT / "conditional.json")["choices"]["full"]["winner"]["b"]
        dest = RESULT
        with np.load(CACHE / name / "test-ndcg.npz") as f:
            saved = {k: f[k][:, 1] for k in ("F", "B", "H", "C", "common_G")}
        reconstruction = None
    else:
        verify(name)
        ctx = context(name)
        fold = open_role(name, role, True)
        b = selected(name, "full")
        dest = OUT / "assessment" / (name + "-" + role)
        with np.load(CACHE / name / "events" / role / "paired-support.npz") as f:
            saved = {"F": f["M"], "H": f["M_plus"], "C": f["C"], "common_G": f["G"]}
        path = CACHE / name / "nnls-fit.npz"
        assert digest(path) == load(OUT / name / "recovery.json")["fit"]["sha256"]
        reconstruction = sparse.load_npz(path)
    if not dest.exists():
        raise FileNotFoundError(dest)
    ops, records = markers(ctx)
    write_rows(dest / "marker-scale.csv", records)
    deltas = defaultdict(list)
    overlap = []
    weights = np.float32(b)
    for h, y, p, e, d, m, base in features(ctx, fold):
        a = base + weights * (m - d)
        for tag, score in (
            ("B", base),
            ("F", a),
            ("only_D", base - weights * d),
            ("only_M", base + weights * m),
        ):
            deltas[tag].append(rank(score, y, (100,))[:, 0])
        for key, mat in ops.items():
            plus = (h @ mat).toarray()
            test = base + weights * (m + plus - d)
            deltas[key].append(rank(test, y, (100,))[:, 0])
        if reconstruction is None:
            continue
        rebuilt = base + weights * ((h @ reconstruction).toarray() - d)
        deltas["recovered"].append(rank(rebuilt, y, (100,))[:, 0])
        for i, labels in enumerate(y):
            truth = stable_top(a[i], labels)
            challenger = stable_top(rebuilt[i], labels)
            overlap.append(
                [
                    len(set(truth[:20]) & set(challenger[:20])),
                    len(set(truth) & set(challenger)),
                    np.sum(truth == challenger),
                ]
            )
    data = {k: np.concatenate(v) for k, v in deltas.items()}
    for k in ("F", "B", "H"):
        if k in saved:
            np.testing.assert_allclose(data[k], saved[k], atol=1e-13, rtol=0)
    stats = []

    def record(a, b, rival, result):
        interval = paired(rival, result, 60)
        stats.append(
            dict(
                lhs=a,
                rhs=b,
                coefficient=float(weights),
                **paired(rival, result),
                lo60=interval["lo"],
                hi60=interval["hi"],
            )
        )

    for j, k in (
        ("only_D", "B"),
        ("only_M", "B"),
        ("F", "only_D"),
        ("F", "only_M"),
        ("H", "F"),
        ("H", "degree"),
        ("H", "flat"),
        ("H", "octave_M"),
        ("H", "group_P"),
    ):
        record(j, k, data[j], data[k])
    record("H-F", "G-C", data["H"] - data["F"], saved["common_G"] - saved["C"])
    record(
        "M order average",
        "zero",
        0.5 * (data["F"] - data["only_D"] + data["only_M"] - data["B"]),
        0.0,
    )
    record(
        "D order average",
        "zero",
        0.5 * (data["F"] - data["only_M"] + data["only_D"] - data["B"]),
        0.0,
    )
    write_rows(dest / "review-controls.csv", stats)
    if overlap:
        first, all_items, ranked = np.array(overlap).T
        write_rows(
            dest / "recovery-impact.csv",
            [
                dict(
                    top20=(first / 20).mean(),
                    top100=(all_items / 100).mean(),
                    same_positions=(ranked / 100).mean(),
                    exact_sets=np.mean(all_items == 100),
                    exact_order=np.mean(ranked == 100),
                    **paired(data["recovered"], data["F"]),
                )
            ],
        )
    print(
        name,
        role,
        "D,M,H,degree,octave,positive",
        [(v["lhs"], v["rhs"], round(v["delta"], 7)) for v in stats],
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+", choices=("transfer", "fsq", "yelp", "bright"))
    for name in parser.parse_args().names:
        for role in {
            "transfer": ["test"],
            "fsq": ["test", "chronology"],
            "yelp": ["development"],
            "bright": ["test"],
        }[name]:
            run(name, role)
