"""Audit event-level outputs, compute paired cluster intervals and write compact evidence."""

import csv
import hashlib
import json
import platform
import subprocess

import numpy as np
from scipy import __version__ as scipy_version
from scipy.stats import norm

from frozen import PRIMARY, read_choices
from design import BUDGETS
from run import HERE
from snapshots import ART, WINDOWS

RESULTS = HERE / "results"
MODES = ["main", "side16", "side64", "two_clicks"]
DISCOUNT = np.r_[0.0, 1 / np.log2(np.arange(2, 12))]
NATIVE_FIELDS = 4


def write_csv(name, rows):
    with (RESULTS / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: round(v, 9) if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def file_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


class Run:
    def __init__(self, ds, date, mode, server):
        self.path = ART / "runs" / f"{mode}-{server}" / f"{ds}-{date}"
        self.info = json.loads((self.path / "run.json").read_text())
        self.stats = {
            row["name"]: row
            for row in csv.DictReader((self.path / "summary.csv").open())
        }
        self.names = {name: i for i, name in enumerate(self.stats)}
        n = self.info["sessions"]
        self.q = np.memmap(
            self.path / "queries.bin", dtype="<u8", mode="r", shape=(n, 15)
        )
        shape = (len(self.names), n, 5, NATIVE_FIELDS)
        assert (self.path / "outcome.bin").stat().st_size == np.prod(shape)
        self.y = np.memmap(self.path / "outcome.bin", dtype="u1", mode="r", shape=shape)
        self.valid = (np.arange(1, 6)[None, :] < self.q[:, 2, None]) & (
            np.arange(1, 6) >= self.info["prefix"]
        )
        self.fresh = self.valid & (np.arange(1, 6) > self.info["prefix"])
        assert self.info["outcome_fields"] == NATIVE_FIELDS
        assert (
            self.info["snapshot"]["max_train_ms"]
            < self.info["snapshot"]["min_query_ms"]
        )
        for name, s in self.stats.items():
            y = self.y[self.names[name]]
            fresh = y[self.fresh]
            assert np.all(y[..., 0] <= 10) and np.all((y[..., 0] > 0) <= y[..., 1])
            assert (fresh[:, 0] > 0).sum() == int(s["fresh_hit"])
            assert fresh[:, 1].sum() == int(s["fresh_covered"])
            assert fresh[:, 3].sum() == int(s["fresh_relation"])
            assert len(fresh) == int(s["fresh_n"])

    def view(self, name):
        return self.y[self.names[name]]


class Blocks:
    def __init__(self, ds, mode, choices):
        self.ds = ds
        self.mode = mode
        self.dates = WINDOWS[ds][4]
        servers = {s for (s, _) in choices.values()}
        self.by_server = {
            s: [Run(ds, d, mode, s) for d in self.dates]
            for s in sorted(servers)
            if (
                ART / "runs" / f"{mode}-{s}" / f"{ds}-{self.dates[0]}" / "run.json"
            ).exists()
        }
        example = next(iter(self.by_server.values()))
        for runs in self.by_server.values():
            assert all(
                a.info["query_sha256"] == b.info["query_sha256"]
                for a, b in zip(example, runs)
            )
        self.choices = choices
        self.groups = []
        for r in example:
            q = r.q
            item = q[:, 3:9]
            tm = q[:, 9:15].astype(np.int64)
            adjacent = item[:, 1:] == item[:, :-1]
            repeat = np.stack(
                [np.any(item[:, :i] == item[:, i, None], axis=1) for i in range(1, 6)],
                axis=1,
            )
            delta = tm[:, :-1] - tm[:, r.info["prefix"] - 1, None]
            target = item[:, 1:]
            trained = np.fromfile(
                ART / "snapshots" / f"{ds}-{r.info['origin']}" / "raw.bin", dtype="<u4"
            )
            seen_train = np.isin(target, trained)
            self.groups.append(
                {
                    "fresh": r.fresh,
                    "all": r.valid,
                    "immediate": r.valid & ~r.fresh,
                    "first_visit": r.fresh & ~repeat,
                    "immediate_repeat": r.fresh & adjacent,
                    "revisit": r.fresh & repeat & ~adjacent,
                    "under_60s": r.fresh & (delta < 60000),
                    "1_to_5min": r.fresh & (delta >= 60000) & (delta < 300000),
                    "5_to_30min": r.fresh & (delta >= 300000) & (delta < 1800000),
                    "30min_plus": r.fresh & (delta >= 1800000),
                    "warm_target": r.fresh & seen_train,
                    "cold_target": r.fresh & ~seen_train,
                    **{
                        f"fresh_clicks_{i}": r.fresh
                        & (np.arange(1, 6) == r.info["prefix"] + i)
                        for i in range(1, 5)
                    },
                }
            )
        users = np.concatenate([r.q[:, 1] for r in example])
        self.clusters, self.group_id = np.unique(users, return_inverse=True)
        self.sessions = sum(len(r.q) for r in example)

    def available(self, key):
        s, c = self.choices[key]
        return s in self.by_server and c.name in self.by_server[s][0].stats

    def metrics(self, key):
        server, c = self.choices[key]
        records = [r.stats[c.name] for r in self.by_server[server]]

        def total(field):
            return sum(float(r[field]) for r in records)

        row = {
            "sessions": int(total("packets")),
            "fresh_events": int(total("fresh_n")),
            "fresh_hits": int(total("fresh_hit")),
            "all_events": int(total("all_n")),
            "payload_bytes": total("bytes") / total("packets"),
            "requests": total("requests") / total("packets"),
            "ids": total("unique_ids") / total("packets"),
        }
        for period in ("fresh", "all", "immediate"):
            for column in ("hit", "dcg", "covered", "active", "relation"):
                row[f"{period}_{column}"] = total(f"{period}_{column}") / total(
                    f"{period}_n"
                )
        asset = self.by_server[server][0].info["asset_bytes"]
        row["stored_bytes"] = (
            None if c.cloud else row["payload_bytes"] + 20 + asset * row["ids"]
        )
        if not c.cloud:
            assert row["stored_bytes"] <= c.budget + 1e-7
        return row

    def contrast(self, key1, key0, stratum="fresh"):
        s1, c1 = self.choices[key1]
        s0, c0 = self.choices[key0]
        numerator, denominator, dcgs, bydate = [], [], [], []
        gained = lost = common = 0
        for g, a, b in zip(self.groups, self.by_server[s1], self.by_server[s0]):
            ya, yb = a.view(c1.name), b.view(c0.name)
            mask = g[stratum]
            ha, hb = ya[..., 0] > 0, yb[..., 0] > 0
            ca, cb = ya[..., 1] > 0, yb[..., 1] > 0
            delta = ha.astype(np.int8) - hb.astype(np.int8)
            num = (mask * delta).sum(axis=1)
            den = mask.sum(axis=1)
            d = (mask * (DISCOUNT[ya[..., 0]] - DISCOUNT[yb[..., 0]])).sum(axis=1)
            numerator.append(num)
            denominator.append(den)
            dcgs.append(d)
            n = den.sum()
            bydate.append(
                dict(
                    origin=a.info["origin"],
                    n=int(n),
                    hit_a=int((ha & mask).sum()),
                    hit_b=int((hb & mask).sum()),
                    delta=float(num.sum() / n) if n else None,
                )
            )
            gained += int((mask & ha & ~cb).sum())
            lost += int((mask & hb & ~ca).sum())
            common += int((mask * delta * ca * cb).sum())
            if key0[2] == "shuffle":
                assert np.array_equal(ya[..., 1:3], yb[..., 1:3])
            if key0[2] == "no_routing":
                assert np.array_equal(ya[..., 1], yb[..., 1])
        n = sum(r["n"] for r in bydate)
        if not n:
            return None, bydate

        def cluster(values):
            return np.bincount(
                self.group_id,
                weights=np.concatenate(values),
                minlength=len(self.clusters),
            )

        nc = cluster(denominator)
        active = nc > 0
        nc = nc[active]
        groups = len(nc)

        def paired(values):
            sums = cluster(values)[active]
            point = sums.sum() / n
            error = (
                np.sqrt(groups / max(1, groups - 1) * np.sum((sums - nc * point) ** 2))
                / n
            )
            return point, error, np.mean(sums / nc)

        h, se, macro = paired(numerator)
        dcg, se_dcg, _ = paired(dcgs)
        assert abs(h - (gained - lost + common) / n) < 1e-12
        low, high = h - 1.95996398454 * se, h + 1.95996398454 * se
        z = norm.ppf(1 - 0.05 / (2 * 5))
        deltas = [r["delta"] for r in bydate if r["delta"] is not None]
        base = sum(r["hit_b"] for r in bydate) / n
        return dict(
            events=n,
            clusters=groups,
            hit_a=base + h,
            hit_b=base,
            delta=h,
            lo95=low,
            hi95=high,
            lo_family=h - z * se,
            hi_family=h + z * se,
            delta_ndcg=dcg,
            ndcg_lo95=dcg - 1.95996398454 * se_dcg,
            ndcg_hi95=dcg + 1.95996398454 * se_dcg,
            equal_cluster_delta=macro,
            min_origin=min(deltas),
            max_origin=max(deltas),
            equal_origin=np.mean(deltas),
            only_a=gained / n,
            only_b=-lost / n,
            both=common / n,
        ), bydate


def main():
    RESULTS.mkdir(exist_ok=True)
    metrics, effects, strata, origins, provenance = [], [], [], [], []
    for ds in WINDOWS:
        choices = read_choices(ds)
        for mode in MODES:
            blocks = Blocks(ds, mode, choices)
            for server, runs in blocks.by_server.items():
                for r in runs:
                    provenance.append(
                        {
                            "mode": mode,
                            "server": server,
                            **r.info,
                            "configs_sha256": hashlib.sha256(
                                (r.path / "configs.tsv").read_bytes()
                            ).hexdigest(),
                            "summary_sha256": hashlib.sha256(
                                (r.path / "summary.csv").read_bytes()
                            ).hexdigest(),
                            "outcome_sha256": file_hash(r.path / "outcome.bin"),
                        }
                    )
            for key, (server, c) in choices.items():
                b, regime, role = key
                if mode != "main" and b != PRIMARY:
                    continue
                if not blocks.available(key):
                    continue
                ident = dict(
                    dataset=ds,
                    mode=mode,
                    cap=b,
                    eligibility=regime,
                    role=role,
                    server=server,
                    layout=c.name,
                )
                metrics.append({**ident, **blocks.metrics(key)})
            for b in BUDGETS if mode == "main" else [PRIMARY]:
                for regime in ["packet", "browsed"]:
                    pairs = [("routed", "static")]
                    if b == PRIMARY and mode == "main":
                        pairs.extend(
                            [
                                ("routed", r)
                                for r in [
                                    "plain",
                                    "no_routing",
                                    "no_fresh",
                                    "shuffle",
                                    "other_relation",
                                    "local_factors",
                                    "global_factors",
                                    "best_unpruned",
                                ]
                            ]
                        )
                        pairs.extend(
                            [
                                ("local_factors", "same_factor_layout_global"),
                                ("best_dictionary", "best_local"),
                                ("set_prune_matched", "best_unpruned"),
                                ("order_prune_matched", "best_unpruned"),
                                ("fresh_cloud", "routed"),
                                ("fresh_cloud_direct", "routed"),
                                ("transfer_server", "static"),
                                ("graph_on_knn", "static"),
                            ]
                        )
                    for ra, rb in pairs:
                        ident = dict(
                            dataset=ds, mode=mode, cap=b, eligibility=regime, a=ra, b=rb
                        )
                        ka, kb = (b, regime, ra), (b, regime, rb)
                        result, dates = blocks.contrast(ka, kb)
                        effects.append({**ident, **result})
                        if ra == "routed" and rb == "static" and b == PRIMARY:
                            origins.extend([{**ident, **v} for v in dates])
                            if mode == "main":
                                for group in blocks.groups[0]:
                                    if group == "fresh":
                                        continue
                                    row, _ = blocks.contrast(ka, kb, group)
                                    if row:
                                        strata.append(
                                            {**ident, "stratum": group, **row}
                                        )
            print("Analyzed", ds, mode, flush=True)
    for name, rows in [
        ("metrics.csv", metrics),
        ("effects.csv", effects),
        ("strata.csv", strata),
        ("origins.csv", origins),
    ]:
        write_csv(name, rows)
    # Intern repeated fingerprints for compact archival provenance.
    sources = {}
    snapshots = {}
    for r in provenance:
        src = r.pop("source_sha256")
        sid = hashlib.sha256(json.dumps(src, sort_keys=True).encode()).hexdigest()[:12]
        sources[sid] = src
        r["source_set"] = sid
        key = r["dataset"] + "-" + r["origin"]
        snap = r.pop("snapshot")
        assert key not in snapshots or snapshots[key] == snap
        snapshots[key] = snap
    manifest = dict(
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy_version,
        compiler=subprocess.check_output(
            ["g++", "-dumpfullversion"], text=True
        ).strip(),
        sources=sources,
        snapshots=snapshots,
        runs=provenance,
    )
    (RESULTS / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
