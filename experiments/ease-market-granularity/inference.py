"""User-paired intervals, frozen contrast families and explanatory score differences."""

import argparse

import numpy as np
from common import KS, OUT, digest, load, save_json
from context import TASKS, base_data
from contrasts import JOINT, MAIN, TRANSFER, manual
from exposure import ORDERS, pieces
from mechanism_paths import RESOLUTION, STATIONARY, aggregate
from metrics import paired
from readout import available, folder, read_events
from sealed import ROLES, open_role, seal_path, verify
from study import write_rows
from supplement import CITY, CORRECTED, PLAIN, RESTORE, G


def resample(values, repeat=5000):
    """The same users are resampled across all decisions and their controls."""
    n, m = values.shape
    rng = np.random.default_rng(112842)
    estimates = np.empty((repeat, m))
    for a in range(0, repeat, 64):
        end = min(a + 64, repeat)
        idx = rng.integers(0, n, size=(end - a, n), dtype=np.int32)
        counts = np.stack([np.bincount(r, minlength=n) for r in idx])
        estimates[a:end] = counts @ values / n
    return np.quantile(estimates, [0.025, 0.975], axis=0)


def tests(data, definitions, families, bootstrap=True):
    rows = []
    sample = []
    for i, (label, left, right) in enumerate(definitions, 1):
        x, y = data[left][:, 1], data[right][:, 1]
        sample.append(x - y)
        info = paired(x, y)
        row = dict(id=i, comparison=label, lhs=left, rhs=right, **info)
        for count in families:
            k = paired(x, y, count)
            row[f"lo_{count}"] = k["lo"]
            row[f"hi_{count}"] = k["hi"]
        rows.append(row)
    if bootstrap:
        limits = resample(np.stack(sample, axis=1))
        for r, lo, hi in zip(rows, *limits):
            r.update(bootstrap_lo=lo, bootstrap_hi=hi)
    return rows


def confirmatory(group, role, name, dest):
    data = group["ndcg"]
    if role != "suffix":
        data = {**data, **manual(data)}
        table = MAIN if name == "yelp" else MAIN + TRANSFER
        rows = tests(
            data, table, [8, 12] if name != "yelp" else [8], role == "test" and name == "fsq"
        )
        for item in rows[len(MAIN) :]:
            item["lo_8"] = item["hi_8"] = ""
        write_rows(dest / "conditional.csv", rows)
    if name != "fsq" or role != "test":
        rows = tests(data, JOINT, [8, 18, 25, 37], role == "suffix")
        for i, r in enumerate(rows):
            for count in (8, 18, 25):
                if i >= count:
                    r[f"lo_{count}"] = r[f"hi_{count}"] = ""
            r["lo_encoding4"] = r["hi_encoding4"] = ""
            if 25 <= i < 29:
                c = paired(data[r["lhs"]][:, 1], data[r["rhs"]][:, 1], 4)
                r["lo_encoding4"], r["hi_encoding4"] = c["lo"], c["hi"]
        write_rows(dest / "propagation.csv", rows)


def model_summary(data):
    records = []
    for key, scores in data["ndcg"].items():
        for j, k in enumerate(KS):
            row = {
                "model": key,
                "k": k,
                "users": len(scores),
                "ndcg": scores[:, j].mean(),
                "se": scores[:, j].std(ddof=1) / np.sqrt(len(scores)),
                "recall": "",
            }
            if key in data["recall"]:
                row["recall"] = data["recall"][key][:, j].mean()
            records.append(row)
    return records


def contrasts(data):
    series = data["ndcg"]
    needed = set()

    def add(a, b):
        if a in series and b in series and a != b:
            needed.add((a, b))

    for _, a, b in (*MAIN, *TRANSFER, *JOINT):
        add(a, b)
    for a in series:
        if a.startswith("ref_"):
            add(a, "ref_background")
            add("ref_full", a)
        elif a.startswith("common_"):
            add("ref_full", a)
        elif a.startswith("historic_"):
            add("historic_b", a)
        elif a.startswith(("finite_", "block_", "wide_")):
            add("ref_full", a)
            add(a, "ref_background")
        elif a.startswith("locked_"):
            add("ref_" + G, a)
            add(a, "ref_background")
        elif a.startswith(
            (
                "prune:",
                "group:",
                "alt:",
                "exceptions:",
                "support:",
                "matched:",
                "rank",
                "two:",
                "within:",
                "gate-",
            )
        ):
            add("full", a)
            add(a, "background")
            add(G, a)
        if a.endswith("-int8"):
            add(a[:-5], a)
        if a.startswith(("relay_centered_", "relay_degree_")):
            add(a, a.rsplit("_", 1)[0] + "_base")
        if a.startswith("joint_") and a.endswith("_without"):
            add(a.removesuffix("without") + "with_M", a)
            add(a.removesuffix("without") + "nonzero", a)
        if a.startswith(
            (
                "walk_",
                "ease_",
                "chosen_P_",
                "own_",
                "unpruned_",
                "positive_group",
                "user_",
                "graph_",
                "static_",
                "incidence_",
                "joint_",
                "curve_",
                "soft_",
                "expected_",
                "only_prior",
            )
        ):
            add("walk_centered_best", a)
            add("ease_centered_128", a)
            add(a, "graph_walk")
            add(a, "own_tuned")
        if a.startswith(("walk_", "ease_")):
            add(a.split("_", 1)[0] + "_hard_held", a)
    for tag in RESTORE:
        for key in ("winner", "positive", "negative", "b", "zero"):
            add("restore_" + tag + "_" + key, "ref_" + tag)
    for key in (
        G,
        CORRECTED,
        PLAIN,
        CITY,
        "group:exact",
        "group:exact:reuse",
        "group:backoff:reuse",
        "group:both",
        "group:market",
        "alt:visits-64:strict_broadcast",
        "matched:rows",
        "prune:rows:0.25",
    ):
        add(G, key)
        add("full", key)
        add("own_tuned", key)
    for key in ("full", "background", G, CORRECTED, CITY, "group:exact"):
        add(key, "ref_" + key)
    for a, b in (
        ("degree_best", "relay_degree_base"),
        ("ease_centered_128", "relay_centered_base"),
        ("walk_centered_best", "walk_hard_held"),
        ("ease_centered_128", "ease_hard_held"),
        ("graph_walk", "walk_first"),
        ("P", "ease_first"),
        ("incidence_walk_centered_best", "graph_walk"),
        ("incidence_walk_static_centered", "graph_walk"),
        ("incidence_walk_centered_all", "incidence_graph_walk"),
        ("walk_static_centered", "graph_walk"),
        ("walk_centered_all", "graph_walk"),
        ("full", "background"),
        ("ref_extra", "ref_market_null"),
        ("extra_at_main", "ref_market_null"),
        ("ref_full", "extra_at_main"),
        ("ease_centered_128", "walk_centered_128"),
        ("ease_centered_best", "walk_centered_best"),
        ("own_tuned", "unpruned_tuned"),
        ("ref_full", "full_grid_rebased"),
        ("full_grid_rebased", "ref_background"),
        ("transfer_b", "ref_background"),
        ("direct_b", "ref_background"),
        ("historic_b", "ref_background"),
        ("own_tuned", "full"),
        ("ref_full", "locked_plain"),
        ("common_group:exact:reuse", "common_group:exact"),
        ("ref_nplus_market", "ref_market_null"),
        ("ref_nplus_extra", "ref_extra"),
        ("ref_full", "joint_baseline_with_M"),
    ):
        add(a, b)
    result = []
    for a, b in sorted(needed):
        for z, k in enumerate(KS):
            result.append(dict(lhs=a, rhs=b, k=k, **paired(series[a][:, z], series[b][:, z])))
    return result


def attribution(ds, dest):
    raw = ds.get("attribution")
    if not raw:
        return
    rows = aggregate(raw["factors"], RESOLUTION, "resolution") + aggregate(
        raw["penalty"], STATIONARY, "stationarity"
    )
    for table in raw.values():
        np.testing.assert_array_equal(table[0], ds["ndcg"]["ref_background"][:, 1])
        np.testing.assert_array_equal(table[-1], ds["ndcg"]["ref_full"][:, 1])
    write_rows(dest / "paths.csv", rows)


def diagnostics(data, dest):
    rows = []
    pairs = [
        ("ref_full", "ref_background"),
        ("ref_full", "ref_market_null"),
        ("ref_full", "ref_group:exact"),
        ("ref_full", "ref_group:exact:reuse"),
        ("ref_full", "ref_" + G),
        ("ref_" + G, "ref_background"),
        ("ref_full", "ref_" + CITY),
        ("ref_full", "ref_" + CORRECTED),
        ("ref_full", "ref_cell"),
        ("walk_hard_held", "walk_first"),
        ("ease_hard_held", "ease_first"),
    ]
    proj = data["projection"]
    for a, b in pairs:
        if a not in proj:
            continue
        for i, mode in enumerate(ORDERS):
            v = pieces(proj[a][:, i] - proj[b][:, i])
            np.testing.assert_allclose(
                v["total"],
                v["market_average"] + v["degree_average"] + v["within_joint"],
                atol=1e-12,
                rtol=0,
            )
            for k, delta in v.items():
                rows.append(dict(lhs=a, rhs=b, ties=mode, term=k, **paired(delta)))
    write_rows(dest / "target-projection.csv", rows)
    rows = []
    for label, stat in data["diagnostics"].items():
        pivots, known, mass, first, work = stat.T
        fraction = np.divide(mass, first, out=np.zeros_like(first), where=first > 0)
        rows.append(
            {
                "configuration": label,
                "mean": pivots.mean(),
                "p95": np.quantile(pivots, 0.95),
                "known": known.mean(),
                "any_known": (known > 0).mean(),
                "positive_mass": mass.mean(),
                "fraction_mean": fraction.mean(),
                "reads": work.mean(),
                "reads_p50": np.median(work),
                "reads_p95": np.quantile(work, 0.95),
                "empty": int((first == 0).sum()),
            }
        )
    write_rows(dest / "pivots.csv", rows)
    reach = data["reach"]
    rows = []
    for label, values in reach.items():
        a, b, c = values.T
        rows.append(
            {
                "arm": label,
                "direct_dcg": a.mean(),
                "not_direct_dcg": b.mean(),
                "positions": c.mean(),
                "users_with_indirect": ((100 - c) > 0).mean(),
            }
        )
    write_rows(dest / "coverage.csv", rows)
    rows = []
    for a, b in (
        ("full", "background"),
        ("full", G),
        ("full", "group:exact:reuse"),
        ("ease_centered_128", "P"),
        ("walk_centered_best", "graph_walk"),
        ("walk_static_centered", "graph_walk"),
        ("walk_centered_all", "graph_walk"),
    ):
        for j, k in enumerate(("direct", "non_direct", "positions")):
            rows.append(dict(lhs=a, rhs=b, slice=k, **paired(reach[a][:, j], reach[b][:, j])))
    write_rows(dest / "coverage-change.csv", rows)
    rows = []
    for label, values in data["membership"].items():
        order, count = values.T
        rows.append(
            {
                "label": label,
                "users": len(values),
                "any_order": (order > 0).sum(),
                "any_set": (count > 0).sum(),
                "positions_mean": order.mean(),
                "replacements_mean": count.mean(),
                "worst": count.max(),
            }
        )
    write_rows(dest / "ranking-change.csv", rows)


def group_summary(name, role, group, dest):
    fold = open_role(name, role, True)
    x, _ = base_data(name)
    freq = x.getnnz(axis=0)
    d = fold.h.getnnz(axis=1)
    count = fold.y.getnnz(axis=1)
    empty = fold.h[:, freq > 0].getnnz(axis=1) == 0
    cold = fold.y[:, freq == 0].getnnz(axis=1)
    share = np.asarray(fold.h @ np.log2(np.maximum(1, freq))).ravel() / d
    split = 5 if name == "bright" else 10
    rows = []
    for label, select in (
        ("all", np.ones(len(d), bool)),
        ("cold_inputs_only", empty),
        ("warm_input", ~empty),
        ("cold_target", cold > 0),
        ("short", d < (2 if name == "bright" else split)),
        ("long", d >= (2 if name == "bright" else split)),
        ("low_popularity", share < np.median(share)),
        ("high_popularity", share >= np.median(share)),
    ):
        if select.sum() < 2:
            continue
        for a, b in (
            ("full", "background"),
            ("full", G),
            ("full", "group:exact:reuse"),
            ("full", CITY),
            ("degree_best", "full"),
            ("walk_centered_best", "graph_walk"),
            ("walk_centered_best", "walk_centered_all"),
            ("walk_centered_best", "own_tuned"),
            ("walk_centered_best", "walk_static_centered"),
            ("ease_centered_128", "P"),
            ("incidence_walk_centered_best", "incidence_graph_walk"),
        ):
            if a not in group["ndcg"] or b not in group["ndcg"]:
                continue
            rows.append(
                dict(
                    profile=label,
                    lhs=a,
                    rhs=b,
                    inputs=d[select].mean(),
                    targets=count[select].mean(),
                    cold_targets=int(cold[select].sum()),
                    **paired(group["ndcg"][a][select, 1], group["ndcg"][b][select, 1]),
                )
            )
    write_rows(dest / "profiles.csv", rows)


def summarize(name, role, group, location=None):
    dest = location if location is not None else OUT / "assessment" / f"{name}-{role}"
    dest.mkdir(exist_ok=True, parents=True)
    write_rows(dest / "scores.csv", model_summary(group))
    write_rows(dest / "paired.csv", contrasts(group))
    confirmatory(group, role, name, dest)
    attribution(group, dest)
    diagnostics(group, dest)
    group_summary(name, role, group, dest)
    archive = [load(folder(name, role) / (p + ".json")) for p in available(name, role)]
    save_json(
        dest / "manifest.json",
        {"seal": digest(seal_path(name)) if location is None else "trial", "records": archive},
    )
    print(name, role, len(group["ndcg"]), len(group["recall"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", nargs="+", choices=TASKS)
    args = parser.parse_args()
    for name in args.platform:
        verify(name)
        for role in ROLES[name]:
            summarize(name, role, read_events(name, role))
