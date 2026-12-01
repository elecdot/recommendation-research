"""Compare physically packed global and packet-fitted source/destination factors."""

import argparse
import json
from dataclasses import dataclass
import subprocess
import numpy as np
from analyze import DISCOUNT, file_hash, write_csv
from frozen import PRIMARY, read_choices
from reprice import EXTRA
from run import ART, HERE, compile_replay
from snapshots import WINDOWS, folder, build


@dataclass(frozen=True)
class Packing:
    bits: int
    dim: int
    fraction: int
    quota: int
    fitted: bool
    repeat: bool
    opened: bool
    exclude: bool

    @property
    def name(self):
        return "-".join(str(int(v)) for v in self.__dict__.values())

    def line(self):
        return self.name + " " + self.name.replace("-", " ")


def layouts(ds, regime):
    _, c = read_choices(ds)[PRIMARY, regime, "plain"]
    return [
        Packing(b, d, f, q, local, c.repeat, c.history_open, c.exclude)
        for b in [1, 2, 4, 8, 32]
        for d in [8, 16, 32]
        for f in [0, 50]
        for q in [3, 8]
        for local in [False, True]
    ]


def run(ds, stage):
    server, _ = read_choices(ds)[PRIMARY, "browsed", "routed"]
    if stage == "dev":
        grid = {p.name: p for r in ["packet", "browsed"] for p in layouts(ds, r)}
    else:
        selected = {
            x[-1]
            for x in json.loads((HERE / "precision-choices.json").read_text())
            if x[0] == ds
        }
        grid = {
            p.name: p
            for r in ["packet", "browsed"]
            for p in layouts(ds, r)
            if p.name in selected
        }
    for date in WINDOWS[ds][3] if stage == "dev" else [*WINDOWS[ds][4], EXTRA[ds]]:
        src = folder(ds, date)
        if not (src / "model.json").exists():
            build(ds, date)
        dst = ART / "precision" / f"{ds}-{date}"
        dst.mkdir(parents=True, exist_ok=True)
        with np.load(src / "queries.npz") as q:
            ix = np.arange(len(q["session"]))
            limit = 2000 if stage == "dev" else 5000
            if len(ix) > limit:
                ix = np.sort(
                    np.random.default_rng(20261201).choice(ix, limit, replace=False)
                )
            query = np.column_stack(
                [q[k][ix] for k in ["session", "user", "length", "item", "time"]]
            ).astype("<u8")
        query.tofile(dst / "queries.bin")
        (dst / "grid.tsv").write_text("\n".join(p.line() for p in grid.values()) + "\n")
        subprocess.run(
            [
                compile_replay(),
                "--precision",
                src,
                dst / "queries.bin",
                dst / "grid.tsv",
                dst / "outcome.bin",
                server,
            ],
            check=True,
        )
        manifest = dict(
            dataset=ds,
            stage=stage,
            origin=date,
            server=server,
            limit=limit,
            seed=20261201,
            revision=subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=HERE, text=True
            ).strip(),
            run_sha256={
                s: file_hash(dst / s)
                for s in ["queries.bin", "grid.tsv", "outcome.bin", "outcome.bin.tsv"]
            },
            source_sha256={
                s: file_hash(HERE / s)
                for s in [
                    "precision.py",
                    "precision.hpp",
                    "factor.hpp",
                    "replay.cpp",
                    "packet.hpp",
                    "snapshots.py",
                ]
            },
        )
        (dst / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        print(ds, date, len(ix), len(grid), flush=True)


def block(ds, date):
    p = ART / "precision" / f"{ds}-{date}"
    q = np.memmap(p / "queries.bin", dtype="<u8", mode="r").reshape(-1, 15)
    grid = [s.split()[0] for s in (p / "grid.tsv").read_text().splitlines()]
    stats = {
        s.split()[0]: list(map(int, s.split()[1:]))
        for s in (p / "outcome.bin.tsv").read_text().splitlines()
    }
    a = np.memmap(
        p / "outcome.bin", dtype="u1", mode="r", shape=(len(grid), len(q), 5, 5)
    )
    mask = (np.arange(1, 6) < q[:, 2, None]) & (np.arange(5) > 0)
    return q, {name: a[i] for i, name in enumerate(grid)}, mask, stats


def freeze():
    selections = []
    for ds in WINDOWS:
        scores = {}
        for date in WINDOWS[ds][3]:
            _, a, mask, _ = block(ds, date)
            for name, y in a.items():
                pair = scores.setdefault(name, np.zeros(2))
                r = y[..., 0][mask]
                pair += np.array([(r > 0).sum(), DISCOUNT[r].sum()])
        for reg in ["packet", "browsed"]:
            for local in [False, True]:
                for bits in [1, 2, 4, 8, 32, 0]:
                    pool = [
                        p
                        for p in layouts(ds, reg)
                        if p.fitted == local and (p.bits == bits or bits == 0)
                    ]
                    best = max(pool, key=lambda p: (*scores[p.name], p.name))
                    selections.append([ds, reg, int(local), bits, best.name])
    (HERE / "precision-choices.json").write_text(
        json.dumps(selections, indent=2) + "\n"
    )


def results():
    rows = []
    selections = json.loads((HERE / "precision-choices.json").read_text())
    for ds in WINDOWS:
        choices = read_choices(ds)
        for period, dates in [
            ("original_blocks", WINDOWS[ds][4]),
            ("additional_block", [EXTRA[ds]]),
        ]:
            # Obtain the frozen sparse comparator on the same sampled sessions. The additional
            # block has no primary run, so evaluate both selected sparse layouts there first.
            if period == "additional_block":
                from run import replay

                for s in {
                    choices[PRIMARY, r, "routed"][0] for r in ["packet", "browsed"]
                }:
                    cs = {
                        choices[PRIMARY, r, "routed"][1].name: choices[
                            PRIMARY, r, "routed"
                        ][1]
                        for r in ["packet", "browsed"]
                        if choices[PRIMARY, r, "routed"][0] == s
                    }
                    replay(
                        ds, dates[0], list(cs.values()), "precision-ref-" + s, 5000, s
                    )
            data = [block(ds, date) for date in dates]
            for d, reg, local, bits, name in selections:
                if d != ds:
                    continue
                own = []
                nums = []
                dens = []
                total = np.zeros(10)
                s, c = choices[PRIMARY, reg, "routed"]
                for date, (q, all_y, mask, stats) in zip(dates, data):
                    p = (
                        ART
                        / "runs"
                        / (
                            (
                                "main-"
                                if period == "original_blocks"
                                else "precision-ref-"
                            )
                            + s
                        )
                        / f"{ds}-{date}"
                    )
                    refq = np.memmap(p / "queries.bin", dtype="<u8", mode="r").reshape(
                        -1, 15
                    )
                    ix = np.searchsorted(refq[:, 0], q[:, 0])
                    assert np.array_equal(q, refq[ix])
                    cfg = [
                        line.split()[0]
                        for line in (p / "configs.tsv").read_text().splitlines()
                    ]
                    ref = np.memmap(
                        p / "outcome.bin",
                        dtype="u1",
                        mode="r",
                        shape=(len(cfg), len(refq), 5, 4),
                    )[cfg.index(c.name), ix, :, 0]
                    y = all_y[name]
                    z = y[mask]
                    r = z[:, 0]
                    rm = z[:, 1]
                    hr = ref[mask]
                    stat = stats[name]
                    total += [
                        (r > 0).sum(),
                        (rm > 0).sum(),
                        (hr > 0).sum(),
                        z[:, 2].sum(),
                        z[:, 3].sum(),
                        z[:, 4].sum(),
                        *stat,
                    ]
                    diff = (y[..., 0] > 0).astype(np.int8) - (ref > 0)
                    nums.append((diff * mask).sum(axis=1))
                    dens.append(mask.sum(axis=1))
                    own.append(q[:, 1])
                _, grp = np.unique(np.concatenate(own), return_inverse=True)
                n = np.bincount(grp, weights=np.concatenate(dens))
                x = np.bincount(grp, weights=np.concatenate(nums))
                delta = x.sum() / n.sum()
                g = (n > 0).sum()
                se = np.sqrt(g / (g - 1) * np.square(x - delta * n).sum()) / n.sum()
                (
                    hits,
                    float_hits,
                    graph,
                    active,
                    tied,
                    reach,
                    ns,
                    wire,
                    count,
                    featured,
                ) = total
                rows.append(
                    dict(
                        dataset=ds,
                        eligibility=reg,
                        period=period,
                        cache_fitted=local,
                        bits_family=bits,
                        layout=name,
                        fresh_events=int(n.sum()),
                        hit=hits / n.sum(),
                        same_pool_float_hit=float_hits / n.sum(),
                        sparse_hit=graph / n.sum(),
                        delta=delta,
                        lo95=delta - 1.96 * se,
                        hi95=delta + 1.96 * se,
                        activation=active / n.sum(),
                        tie_if_active=tied / active if active else 0,
                        coverage=reach / n.sum(),
                        wire_bytes=wire / ns,
                        ids=count / ns,
                        featured=featured / ns,
                    )
                )
    write_csv("precision.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["dev", "freeze", "confirm", "results"])
    p.add_argument("dataset", nargs="?", choices=WINDOWS)
    args = p.parse_args()
    if args.stage == "freeze":
        freeze()
    elif args.stage == "results":
        results()
    else:
        run(args.dataset, args.stage)
