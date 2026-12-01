"""Post-confirmation challenge: choose the allocation with side data already priced."""

import argparse
import json

import numpy as np

from analyze import Run, write_csv
from design import (
    POLICIES,
    SERVERS,
    accuracy,
    best,
    choose_server,
    static_grid,
    summaries,
)
from frozen import PRIMARY, from_native
from run import HERE, Layout, replay
from snapshots import WINDOWS, build, folder

EXTRA = {
    "yoochoose": "2014-09-22",
    "retailrocket": "2015-09-06",
    "globo": "2017-10-10T12",
}


def graph_grid(ds):
    policies = (
        ["neutral", "exclude"] if ds == "globo" else ["neutral", "closed", "open"]
    )
    result = []
    for name in policies:
        for kind in ["local", "dictionary", "branch"]:
            for fraction in [25, 60, 80, 95, 100]:
                for d in [2, 4, 8]:
                    for shared in [False, True]:
                        result.append(
                            Layout(
                                kind,
                                PRIMARY,
                                fraction,
                                d,
                                d,
                                shared=shared,
                                **POLICIES[name],
                            )
                        )
    return result


def tune(ds):
    cloud = choose_server(ds)
    static = [c for c in static_grid() if c.budget == PRIMARY]
    for asset in (16, 64):
        for s in SERVERS:
            grid = static + (graph_grid(ds) if s == cloud else [])
            for date in WINDOWS[ds][3]:
                replay(ds, date, grid, f"retune{asset}-{s}", 2500, s, asset)


def freeze():
    rows = []
    for ds in WINDOWS:
        cloud = choose_server(ds)
        for asset in (16, 64):
            scores = {s: summaries(ds, f"retune{asset}-{s}") for s in SERVERS}
            for regime in ["packet", "browsed"]:
                ok = lambda c: regime == "browsed" or not c.history_open
                flat = [c for c in static_grid() if c.budget == PRIMARY and ok(c)]
                winners = [(s, best(flat, scores[s])) for s in SERVERS]
                s, win = max(
                    winners,
                    key=lambda t: (
                        *accuracy(scores[t[0]][t[1].name]),
                        -scores[t[0]][t[1].name]["bytes"],
                        t[0],
                    ),
                )
                graph = best([c for c in graph_grid(ds) if ok(c)], scores[cloud])
                rows.extend(
                    [
                        [ds, asset, regime, "static", s, win.native()],
                        [ds, asset, regime, "routed", cloud, graph.native()],
                    ]
                )
    (HERE / "reprice-choices.json").write_text(json.dumps(rows, indent=2) + "\n")


def selected(ds, asset):
    return {
        (r, role): (s, from_native(v))
        for d, a, r, role, s, v in json.loads(
            (HERE / "reprice-choices.json").read_text()
        )
        if d == ds and a == asset
    }


def confirm(ds):
    if not (folder(ds, EXTRA[ds]) / "model.json").exists():
        build(ds, EXTRA[ds])
    for asset in (16, 64):
        choice = selected(ds, asset)
        for date in [*WINDOWS[ds][4], EXTRA[ds]]:
            for s in sorted({v[0] for v in choice.values()}):
                unique = {c.name: c for server, c in choice.values() if server == s}
                replay(
                    ds,
                    date,
                    list(unique.values()),
                    f"repriced{asset}-{s}",
                    5000,
                    s,
                    asset,
                )


def report():
    rows = []
    for ds in WINDOWS:
        for asset in (16, 64):
            choice = selected(ds, asset)
            for regime in ["packet", "browsed"]:
                for label, dates in [
                    ("original_blocks", WINDOWS[ds][4]),
                    ("additional_block", [EXTRA[ds]]),
                ]:
                    delta = []
                    count = []
                    users = []
                    sa = sb = 0
                    for date in dates:
                        s, c = choice[regime, "routed"]
                        a = Run(ds, date, f"repriced{asset}", s)
                        s, c0 = choice[regime, "static"]
                        b = Run(ds, date, f"repriced{asset}", s)
                        assert a.info["query_sha256"] == b.info["query_sha256"]
                        ha = a.view(c.name)[..., 0] > 0
                        hb = b.view(c0.name)[..., 0] > 0
                        sa += int((ha & a.fresh).sum())
                        sb += int((hb & a.fresh).sum())
                        delta.append(((ha.astype(np.int8) - hb) * a.fresh).sum(axis=1))
                        count.append(a.fresh.sum(axis=1))
                        users.append(a.q[:, 1])
                    uid, grp = np.unique(np.concatenate(users), return_inverse=True)
                    n = np.bincount(grp, weights=np.concatenate(count))
                    x = np.bincount(grp, weights=np.concatenate(delta))
                    d = x.sum() / n.sum()
                    g = (n > 0).sum()
                    se = np.sqrt(g / (g - 1) * np.square(x - d * n).sum()) / n.sum()
                    rows.append(
                        dict(
                            dataset=ds,
                            asset=asset,
                            eligibility=regime,
                            period=label,
                            events=int(n.sum()),
                            routed=sa / n.sum(),
                            static=sb / n.sum(),
                            delta=d,
                            lo95=d - 1.96 * se,
                            hi95=d + 1.96 * se,
                            route_layout=c.name,
                            static_layout=c0.name,
                        )
                    )
    write_csv("repriced.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["tune", "freeze", "confirm", "results"])
    parser.add_argument("dataset", nargs="?", choices=WINDOWS)
    args = parser.parse_args()
    if args.stage == "tune":
        tune(args.dataset)
    if args.stage == "freeze":
        freeze()
    if args.stage == "confirm":
        confirm(args.dataset)
    if args.stage == "results":
        report()
