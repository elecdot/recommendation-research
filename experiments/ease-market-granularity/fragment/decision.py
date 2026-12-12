"""Pre-test coverage, power and numerical gates, followed by the 16 prespecified paired changes."""

import argparse
import math
import subprocess

import numpy as np
from cohorts import ARMS, BLOCKS, HERE, RESULT, WORK, allocate, query_data, sample
from scorers import cached, cases, evaluate, specpath

# isort: split
from common import OUT, ROOT, digest, load, save_json
from metrics import paired
from sealed import verify
from study import write_rows

LOCK = RESULT / "lock.json"


def events(role):
    data = {}
    for b, k in cases():
        path = cached(b, k, role)
        meta = load(specpath(b, k) if role == "development" else path.with_suffix(".json"))
        assert meta["outcomes"] == digest(path)
        with np.load(path) as archive:
            values = dict(archive)
        n = len(sample(role if role == "test" else "validation").ids)
        assert all(v.shape == (n,) and np.isfinite(v).all() for v in values.values())
        data[b, k] = values
    return data


def stack(data, bset, arm, k, method):
    return np.stack([data[b, arm][method + str(k)] for b in bset])


def contrast_cube(data, left="G", right="M"):
    def effect(arm, k):
        return stack(data, BLOCKS, arm, k, left) - stack(data, BLOCKS, arm, k, right)

    i6, i2 = effect("intact", 6), effect("intact", 2)
    r6, r2 = effect("fragmented", 6), effect("fragmented", 2)
    a6, a2 = effect("expected", 6), effect("expected", 2)
    return {
        "intact6": i6,
        "intact2": i2,
        "fragmented6": r6,
        "fragmented2": r2,
        "query_on_intact": i2 - i6,
        "fragment_on_six": r6 - i6,
        "interaction": (r2 - i2) - (r6 - i6),
        "combined": r2 - i6,
        "attenuate_on_six": a6 - i6,
        "scatter_on_six": r6 - a6,
        "attenuate_on_two": a2 - i2,
        "scatter_on_two": r2 - a2,
    }


def complete(data, k, g="BG", m="BM"):
    values = data[k, "intact"]
    return {
        ("original" if k == -1 else "second") + str(d): values[g + str(d)] - values[m + str(d)]
        for d in (6, 2)
    }


def interval(v):
    r = paired(v)
    joint = paired(v, comparisons=16)
    return dict(**r, lo16=joint["lo"], hi16=joint["hi"])


def assemble(role):
    data = events(role)
    primary = contrast_cube(data)
    estimates = {k: row.mean(0) for k, row in primary.items()}
    estimates.update(complete(data, -1))
    estimates.update(complete(data, 0))
    assert len(estimates) == 16
    write_rows(
        RESULT / f"{role}-primary.csv",
        [dict(id=i, name=k, **interval(v)) for i, (k, v) in enumerate(estimates.items(), 1)],
    )
    variation = []
    for label, v in primary.items():
        for b, row in zip(BLOCKS, v):
            variation.append(
                {
                    "term": label,
                    "block": b,
                    "estimate": row.mean(),
                    "without_block": ((v.sum(0) - row) / (len(v) - 1)).mean(),
                }
            )
    write_rows(RESULT / f"{role}-block-variation.csv", variation)
    paths = {
        key: contrast_cube(data, a, b)
        for key, a, b in (
            ("within_support", "S", "M"),
            ("locations", "C", "S"),
            ("broadcast", "G", "C"),
            ("augment_full", "Mplus", "M"),
            ("equal_counts", "Gcount", "Mcount"),
            ("retune", "Gtuned", "Mtuned"),
            ("full_gain", "M", "P"),
            ("broadcast_gain", "G", "P"),
        )
    }
    for term, values in primary.items():
        np.testing.assert_allclose(
            values,
            sum(paths[key][term] for key in ("within_support", "locations", "broadcast")),
            atol=3e-15,
        )
    sensitivity = []
    for field, path in paths.items():
        for term, v in path.items():
            sensitivity.append(dict(variant=field, term=term, **paired(v.mean(0))))
    for k in (6, 2):
        for kind in ("intact", "fragmented"):
            fresh = stack(data, BLOCKS, kind, k, "Gfresh") - stack(data, BLOCKS, kind, k, "M")
            sensitivity.append(
                dict(variant="refit_partition", term=kind + str(k), **paired(fresh.mean(0)))
            )
        for b in (-1, 0):
            label = ("original" if b == -1 else "second") + str(k)
            values = data[b, "intact"]
            for key, a, m in (
                ("pure_fixed", "G", "M"),
                ("pure_refit", "Gfresh", "M"),
                ("prior_fixed", "BGfixed", "BM"),
                ("prior_refit", "BG", "BM"),
                ("full_prior_gain", "BM", "B"),
                ("positive_boost", "BG", "BC"),
                ("empirical_vs_positive", "M", "P"),
                ("add_to_full", "Mplus", "M"),
                ("static_vs_direct", "static", "walk"),
                ("dynamic_vs_direct", "dynamic", "walk"),
                ("static_vs_BM", "static", "BM"),
                ("dynamic_vs_BM", "dynamic", "BM"),
                ("static_vs_dynamic", "static", "dynamic"),
            ):
                l, r = values[a + str(k)], values[m + str(k)]
                sensitivity.append(dict(variant=key, term=label, **paired(l, r)))
            fixed = values["G" + str(k)] - values["M" + str(k)]
            sensitivity.append(
                dict(
                    variant="smaller_fit_minus_complete",
                    term=label,
                    **paired(estimates["intact" + str(k)], fixed),
                )
            )
    write_rows(RESULT / f"{role}-sensitivity.csv", sensitivity)
    return data, estimates


def lock():
    assert not (WORK / "test.npz").exists() and not (RESULT / "test.json").exists()
    verify("fsq")
    fit = load(RESULT / "fit-lock.json")
    for key, path in (
        ("split", RESULT / "split.json"),
        ("design", HERE / "design.md"),
        ("code", HERE / "fits.py"),
        ("degree", WORK / "models/degree.npz"),
        ("rows", RESULT / "fits.csv"),
    ):
        assert fit[key] == digest(path)
    assert load(RESULT / "split.json")["implementation"] == digest(HERE / "cohorts.py")
    data, stats = assemble("development")
    activation = []
    for (b, k), row in data.items():
        for d in ("2", "6"):
            activation.append(
                dict(
                    block=b,
                    arm=k,
                    depth=int(d),
                    **{
                        z: float(row[z + d].mean())
                        for z in (
                            "P_none",
                            "P_less100",
                            "M_none",
                            "G_none",
                            "M_changed",
                            "G_changed",
                            "warm_target",
                        )
                    },
                )
            )
    write_rows(RESULT / "activation.csv", activation)
    for item in activation:
        assert max(item["P_none"], item["M_none"], item["G_none"]) < 0.5
    for arm in ARMS:
        for depth in (2, 6):
            controls = [
                max(x["M_changed"], x["G_changed"])
                for x in activation
                if x["block"] > 0 and x["depth"] == depth and x["arm"] == arm
            ]
            assert len(controls) == 6 and max(controls) > 0.01
    standard = stats["interaction"].std(ddof=1)
    needed = max(12000, math.ceil((2.8 * standard / 0.002) ** 2))
    assert needed <= 34895 - 3072
    sources = {
        str(p.relative_to(ROOT)): digest(p)
        for p in [
            *(HERE.glob("*.py")),
            HERE / "design.md",
            HERE.parent / "joint_support.py",
            RESULT / "fit-lock.json",
            RESULT / "development-primary.csv",
            OUT / "fsq/pre-assessment.json",
        ]
    }
    selected = {specpath(*s).name: digest(specpath(*s)) for s in cases()}
    fits = {p.name: digest(p) for p in (RESULT / "fits").glob("*.json")}
    assert len(fits) == 19
    sizes = []
    for k in (6, 2):
        u = data[0, "intact"]
        sizes.append(float((stats["intact" + str(k)] - u[f"G{k}"] + u[f"M{k}"]).mean()))
    info = {
        "sources": sources,
        "choices": selected,
        "models": fits,
        "paired_sd": float(standard),
        "detectable": float(2.8 * standard / np.sqrt(12000)),
        "n": needed,
        "size_gap_on_6_and_2": sizes,
        "size_warning": all(abs(z) >= 0.002 for z in sizes),
        "zero_max": max(x["P_none"] for x in activation),
    }
    save_json(LOCK, info)
    print(
        "Fresh user checks",
        {k: v for k, v in info.items() if k not in ("sources", "choices", "models")},
    )
    print("Development", [(label, round(v.mean(), 7)) for label, v in stats.items()])


def open_test():
    verify("fsq")
    spec = load(LOCK)
    assert (
        subprocess.check_output(["git", "show", "HEAD:" + str(LOCK.relative_to(ROOT))], cwd=ROOT)
        == LOCK.read_bytes()
    )
    for k, v in spec["sources"].items():
        assert digest(ROOT / k) == v, k
    for k, v in spec["choices"].items():
        assert digest(RESULT / "choices" / k) == v
    for k, v in spec["models"].items():
        assert digest(RESULT / "fits" / k) == v
    r = load(RESULT / "fit-lock.json")
    assert r["split"] == digest(RESULT / "split.json") and r["degree"] == digest(
        WORK / "models/degree.npz"
    )
    archive = RESULT / "test.json"
    if archive.exists():
        assert len(sample("test").ids) == spec["n"]
        return
    x, _, users, rest, summary = allocate()
    original = load(RESULT / "split.json")
    assert all(original[k] == v for k, v in summary.items())
    rec = query_data(x, users, rest, "test", spec["n"])
    if spec["n"] == 12000:
        assert rec["users"] == original["proposed_test_users"]
    save_json(archive, {**rec, "lock": digest(LOCK)})
    print("Sealed cases", rec["n"], rec["n_targets"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("lock", "test", "summarize"))
    p.add_argument("--workers", default=2, type=int)
    args = p.parse_args()
    if args.mode == "lock":
        lock()
    else:
        open_test()
        if args.mode == "test":
            evaluate("test", args.workers)
        _, summary = assemble("test")
        print([(key, round(values.mean(), 7)) for key, values in summary.items()])
