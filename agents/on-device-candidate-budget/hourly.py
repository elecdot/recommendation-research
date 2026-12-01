"""Challenge G1 results with hourly global model updates on identical session prefixes."""

import argparse

import numpy as np
from analyze import Run, write_csv
from frozen import read_choices, PRIMARY
from run import ART, replay
from snapshots import WINDOWS, folder, build

HOUR = 3_600_000
ORIGINS = [*WINDOWS["globo"][4], "2017-10-10T18"]
HALVES = {"hourly": 0.35, "hourly2h": 2 / 24}


def settings():
    choices = read_choices("globo")
    s, a = choices[PRIMARY, "browsed", "routed"]
    s0, b = choices[PRIMARY, "browsed", "static"]
    assert s == s0
    return s, [a, b]


def execute():
    server, configs = settings()
    for date in ORIGINS:
        root = folder("globo", date)
        if not (root / "model.json").exists():
            build("globo", date)
        cutoff = int(np.datetime64(date, "ms").astype("i8"))
        with np.load(root / "queries.npz") as original:
            ix = np.arange(len(original["session"]))
            if len(ix) > 8000:
                ix = np.sort(
                    np.random.default_rng(20261201).choice(ix, 8000, replace=False)
                )
            data = {k: original[k][ix] for k in original}
        parent = ART / "hourly" / date
        parent.mkdir(parents=True, exist_ok=True)
        np.savez(parent / "whole.npz", **data)
        replay(
            "globo",
            date,
            configs,
            "six-hour-" + server,
            0,
            server,
            queries_path=parent / "whole.npz",
        )
        for hour in range(6):
            start = cutoff + hour * HOUR
            stamp = str(np.datetime64(start, "ms").astype("datetime64[h]"))
            use = (data["time"][:, 0] >= start) & (data["time"][:, 0] < start + HOUR)
            if not np.any(use):
                continue
            qfile = parent / f"hour-{hour}.npz"
            np.savez(qfile, **{k: v[use] for k, v in data.items()})
            for tag, half in HALVES.items():
                model = ART / "hourly-models" / f"{tag}-{stamp}"
                if hour == 0 and tag == "hourly":
                    model = root
                elif not (model / "model.json").exists():
                    build("globo", stamp, destination=model, half_life=half)
                replay(
                    "globo",
                    stamp,
                    configs,
                    tag + "-" + server,
                    0,
                    server,
                    snapshot_dir=model,
                    queries_path=qfile,
                )


def collect():
    server, configs = settings()
    rows = []
    for period, origins in [
        ("original_blocks", ORIGINS[:-1]),
        ("additional_block", ORIGINS[-1:]),
    ]:
        for mode in ["six-hour", *HALVES]:
            users = []
            counts = []
            graph = []
            flat = []
            for date in origins:
                reference = Run("globo", date, "six-hour", server)
                date_ids = []
                times = (
                    [date]
                    if mode == "six-hour"
                    else [
                        str(np.datetime64(date, "h") + np.timedelta64(i, "h"))
                        for i in range(6)
                    ]
                )
                for stamp in times:
                    r = Run("globo", stamp, mode, server)
                    a, b = [r.view(c.name) for c in configs]
                    ix = np.searchsorted(reference.q[:, 0], r.q[:, 0])
                    assert np.array_equal(reference.q[ix], r.q)
                    date_ids.extend(r.q[:, 0])
                    users.append(r.q[:, 1])
                    counts.append(r.fresh.sum(axis=1))
                    graph.append(((a[..., 0] > 0) & r.fresh).sum(axis=1))
                    flat.append(((b[..., 0] > 0) & r.fresh).sum(axis=1))
                assert np.array_equal(np.sort(date_ids), reference.q[:, 0])
            _, grp = np.unique(np.concatenate(users), return_inverse=True)
            n = np.bincount(grp, weights=np.concatenate(counts))
            x = np.bincount(grp, weights=np.concatenate(graph) - np.concatenate(flat))
            d = x.sum() / n.sum()
            g = (n > 0).sum()
            se = np.sqrt(g / (g - 1) * np.square(x - d * n).sum()) / n.sum()
            rows.append(
                dict(
                    period=period,
                    global_update=mode,
                    events=int(n.sum()),
                    clusters=g,
                    static=np.concatenate(flat).sum() / n.sum(),
                    routed=np.concatenate(graph).sum() / n.sum(),
                    delta=d,
                    lo95=d - 1.96 * se,
                    hi95=d + 1.96 * se,
                )
            )
    write_csv("news_refresh.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["run", "results"])
    if p.parse_args().action == "run":
        execute()
    else:
        collect()
