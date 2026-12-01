"""Evaluate and independently price a category-only and a graph/category packet."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from analyze import DISCOUNT, file_hash, write_csv
from category_data import Taxonomy
from frozen import PRIMARY, read_choices
from run import ART, HERE, compile_replay
from snapshots import WINDOWS, folder


def evaluate(ds, split):
    table = Taxonomy(ds)
    choices = read_choices(ds)
    exe = compile_replay()
    for date in WINDOWS[ds][3 if split == "dev" else 4]:
        src = folder(ds, date)
        dst = ART / "categories" / f"{ds}-{date}"
        dst.mkdir(parents=True, exist_ok=True)
        raw = np.fromfile(src / "raw.bin", dtype="<u4")
        cutoff = np.datetime64(date, "ms").astype("i8")
        table.at(raw, cutoff - 1).tofile(dst / "static.bin")
        with np.load(src / "queries.npz") as data:
            limit = 4000 if split == "dev" else 8000
            pick = np.arange(len(data["session"]))
            if len(pick) > limit:
                pick = np.sort(
                    np.random.default_rng(20261201).choice(pick, limit, replace=False)
                )
            q = np.column_stack(
                [data[k][pick] for k in ("session", "user", "length", "item", "time")]
            ).astype("<u8")
        q.tofile(dst / "queries.bin")
        table.at(q[:, 3:9], q[:, 9:15]).tofile(dst / "observed.bin")
        ran = set()
        for regime in ["packet", "browsed"]:
            graph_server, graph = choices[PRIMARY, regime, "routed"]
            plain_server, plain = choices[PRIMARY, regime, "plain"]
            for server, layout, hybrid in [
                (graph_server, graph, True),
                (graph_server, plain, False),
                (plain_server, plain, False),
            ]:
                key = f"{server}_{int(hybrid)}_{layout.name}"
                if key in ran:
                    continue
                (dst / "config.tsv").write_text(layout.native() + "\n")
                subprocess.run(
                    [
                        exe,
                        "--categories",
                        src,
                        dst / "queries.bin",
                        dst / "observed.bin",
                        dst / "static.bin",
                        dst / "config.tsv",
                        dst / key,
                        server,
                        str(int(hybrid)),
                    ],
                    check=True,
                )
                ran.add(key)
        manifest = {
            "dataset": ds, "origin": date, "stage": split, "sessions": len(q),
            "code_revision": subprocess.check_output(["git","rev-parse","HEAD"],cwd=HERE,text=True).strip(),
            "source_sha256": {n:file_hash(HERE/n) for n in ["category.hpp","category_data.py","category_study.py","packet.hpp","replay.cpp"]},
            "input_sha256": {n:file_hash(dst/n) for n in ["queries.bin","static.bin","observed.bin"]},
            "outcome_sha256": {n:file_hash(dst/n) for n in sorted(ran)}
        }
        (dst/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
        print(ds, date, split, len(q), len(ran), flush=True)


def make_keys(choices, regime, hybrid):
    graph_s, graph = choices[PRIMARY, regime, "routed"]
    plain_s, plain = choices[PRIMARY, regime, "plain"]
    if hybrid:
        return [f"{graph_s}_1_{graph.name}"]
    return sorted({f"{s}_0_{plain.name}" for s in (graph_s, plain_s)})


def read_block(ds, date, key):
    dst = ART / "categories" / f"{ds}-{date}"
    q = np.memmap(dst / "queries.bin", mode="r", dtype="<u8").reshape(-1, 15)
    y = np.memmap(dst / key, mode="r", dtype="u1", shape=(8, len(q), 5, 4))
    stats = list(map(int, Path(str(dst / key) + ".tsv").read_text().split()))
    mask = (np.arange(1, 6)[None, :] < q[:, 2, None]) & (np.arange(5) > 0)
    return q, y, mask, stats


def select(ds):
    choices = read_choices(ds)
    winners = {}
    for regime in ["packet", "browsed"]:
        for hybrid in (0, 1):
            for external in (0, 1):
                rows = []
                for key in make_keys(choices, regime, hybrid):
                    agg = np.zeros((4, 2))
                    for date in WINDOWS[ds][3]:
                        _, y, mask, _ = read_block(ds, date, key)
                        for k in range(4):
                            ranks = y[4 * external + k, :, :, 0][mask]
                            agg[k] += [(ranks > 0).sum(), DISCOUNT[ranks].sum()]
                    for k in range(4):
                        rows.append((agg[k, 0], agg[k, 1], -k, key))
                _, _, neg, key = max(rows)
                winners[regime, hybrid, external] = [key, external * 4 - neg]
    return winners


def pool(ds):
    choices = read_choices(ds)
    rows = []
    locked = json.loads((HERE / "category-choices.json").read_text())[ds]
    for record in locked:
        regime, hybrid, external, key, variant = record
        nums = []
        dens = []
        owners = []
        dcgnums = []
        periods = []
        totals = np.zeros(9)
        for date in WINDOWS[ds][4]:
            q, y, mask, stats = read_block(ds, date, key)
            a = y[variant]
            server, c = choices[PRIMARY, regime, "routed"]
            main = ART / "runs" / f"main-{server}" / f"{ds}-{date}"
            info = json.loads((main / "run.json").read_text())
            baseline = np.memmap(main / "queries.bin", mode="r", dtype="<u8").reshape(
                -1, 15
            )
            ix = np.searchsorted(baseline[:, 0], q[:, 0])
            assert np.array_equal(q, baseline[ix])
            indexed = [
                line.split()[0]
                for line in (main / "configs.tsv").read_text().splitlines()
            ]
            full = np.memmap(
                main / "outcome.bin",
                mode="r",
                dtype="u1",
                shape=(len(indexed), len(baseline), 5, 4),
            )
            b = full[indexed.index(c.name), ix]
            delta = (a[..., 0] > 0).astype(np.int8) - (b[..., 0] > 0)
            num = (mask * delta).sum(axis=1)
            den = mask.sum(axis=1)
            nums.append(num)
            dens.append(den)
            owners.append(q[:, 1])
            dcgnums.append(
                (mask * (DISCOUNT[a[..., 0]] - DISCOUNT[b[..., 0]])).sum(axis=1)
            )
            periods.append(num.sum() / den.sum())
            totals += [
                ((a[..., 0] > 0) & mask).sum(),
                (a[..., 1] * mask).sum(),
                (a[..., 2] * mask).sum(),
                (a[..., 3] * mask).sum(),
                *stats,
                ((b[..., 0] > 0) & mask).sum(),
            ]
        users, groups = np.unique(np.concatenate(owners), return_inverse=True)
        n = np.bincount(groups, weights=np.concatenate(dens))

        def interval(v):
            v = np.bincount(groups, weights=np.concatenate(v))
            d = v.sum() / n.sum()
            g = (n > 0).sum()
            se = np.sqrt(g / (g - 1) * np.square(v - d * n).sum()) / n.sum()
            return d, d - 1.96 * se, d + 1.96 * se

        d, lo, hi = interval(nums)
        ndcg, _, _ = interval(dcgnums)
        rows.append(
            dict(
                dataset=ds,
                eligibility=regime,
                hybrid=hybrid,
                page_supplies_category=external,
                selected=key,
                promote=[0, 3, 6, 10][variant % 4],
                fresh_events=int(n.sum()),
                hit=totals[0] / n.sum(),
                graph_hit=totals[8] / n.sum(),
                delta=d,
                lo95=lo,
                hi95=hi,
                delta_ndcg=ndcg,
                reachable=totals[1] / n.sum(),
                source_category_available=totals[2] / n.sum(),
                graph_active=totals[3] / n.sum(),
                wire_bytes=totals[5] / totals[4],
                labeled_item_fraction=totals[6] / totals[7],
                min_origin=min(periods),
                max_origin=max(periods),
            )
        )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["dev", "freeze", "confirm", "results"])
    p.add_argument("dataset", nargs="?", choices=WINDOWS)
    args = p.parse_args()
    if args.action == "freeze":
        winners = {ds: [[*k, *v] for k, v in select(ds).items()] for ds in WINDOWS}
        (HERE / "category-choices.json").write_text(
            json.dumps(winners, indent=2) + "\n"
        )
    elif args.action == "results":
        write_csv("categories.csv", [r for ds in WINDOWS for r in pool(ds)])
    else:
        evaluate(args.dataset, args.action)
