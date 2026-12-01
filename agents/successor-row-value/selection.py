"""Calibrate operating points on earlier blocks, write an immutable policy manifest, then test."""

import argparse
import csv
import json
from dataclasses import replace
import numpy as np

from data import ART, HERE
from inference import SIMPLE, VALUE, FAMILIES, MARGINS, REF, summary, pick, write
from trial import Policy, parse, evaluate
from models import old_origins

CAL = {
    "otto": ["2022-08-26T22", "2022-08-27T22"],
    "adressa": ["2017-01-05T00", "2017-01-05T12"],
}
SIMPLE = SIMPLE | {"prior-prune", "pairmass"}
FAMILIES = {
    **FAMILIES,
    "simple": SIMPLE,
    "value": VALUE,
    "prior_pruning": {"old-grid", "prior-prune"},
    "pair_frequency": {"pairmass"},
    "exposure": {"reach"},
    "impact_only": {"impact"},
    "placebo": {"placebo"},
    "empirical": {"source"},
}


def grids(ds, tags):
    rows = {}
    for tag in tags:
        for r in summary(ds, CAL[ds], tag):
            if r["name"] in rows:
                assert (
                    abs(rows[r["name"]]["hit"] - r["hit"]) < 1e-12
                    and abs(rows[r["name"]]["bytes"] - r["bytes"]) < 1e-8
                )
            rows[r["name"]] = r
    return list(rows.values())


def full_cap(rows, methods):
    ref = next(r for r in rows if r["name"] == REF)
    eligible = [
        r
        for r in rows
        if (p := parse(r["name"])).method in methods
        and p.scope == 1
        and p.mode in ("cap", "layer-cap")
        and p.cap == 1004
        and r["ndcg"] >= ref["ndcg"] - 0.001
    ]
    return max(eligible + [ref], key=lambda r: (r["hit"], r["ndcg"], -r["bytes"]))


def old_transfer():
    domains = []
    for ds in ("yoochoose", "retailrocket", "globo"):
        path = ART / "summaries" / f"{ds}-sweep.csv"
        if not path.exists():
            summary(ds, old_origins(ds)[-3:], "sweep")
        with path.open() as f:
            domains.append({r["name"]: r for r in csv.DictReader(f)})
    winners = {}
    for group, methods in [
        ("simple", SIMPLE),
        ("value", {"plug", "impact", "transfer"}),
    ]:
        admissible = []
        for name in domains[0]:
            p = parse(name)
            if p.method not in methods | {"canonical"}:
                continue
            records = [d[name] for d in domains]
            if all(
                float(r["hit_upper"]) <= MARGINS[0]
                and float(r["ndcg_upper"]) <= MARGINS[1]
                for r in records
            ):
                cost = np.mean(
                    [
                        float(r["bytes"])
                        / float(d[Policy("canonical", "exact").name]["bytes"])
                        for d, r in zip(domains, records)
                    ]
                )
                admissible.append((cost, name))
        winners["old_" + group] = min(admissible)[1]
    return winners


def refine(ds):
    rows = grids(ds, ["sweep", "layers", "baselines"])
    already = {r["name"] for r in rows}
    extra = {}
    for family in FAMILIES.values():
        for mul in [0.5, 1.0, 2.0]:
            chosen = pick(rows, family, tuple(m * mul for m in MARGINS))
            p = parse(chosen["name"])
            if p.mode in ("exact", "empty", "small", "reference"):
                continue
            if p.mode.endswith("cap") or p.mode == "legacyalt":
                proposals = [
                    replace(p, cap=max(80, min(1004, p.cap + d)))
                    for d in [-80, -48, -24, 24, 48, 80]
                ]
            elif p.mode.endswith("mass"):
                proposals = [
                    replace(p, rule=round(max(0.0, min(1.0, 1 - (1 - p.rule) * f)), 6))
                    for f in [0.45, 0.7, 0.85, 1.15, 1.4, 1.8]
                ]
            else:
                proposals = [
                    replace(p, rule=round(p.rule * f, 7))
                    for f in [0.45, 0.7, 0.85, 1.15, 1.4, 1.8]
                ]
            for c in proposals:
                if c.name not in already:
                    extra[c.name] = c
    options = [parse(REF), Policy("canonical", "exact"), *extra.values()]
    for date in CAL[ds]:
        evaluate(ds, date, options, "refine")


def freeze(ds):
    rows = grids(ds, ["sweep", "layers", "baselines", "refine"])
    byname = {r["name"]: r for r in rows}
    choices = {role: pick(rows, family)["name"] for role, family in FAMILIES.items()}
    choices.update(
        reference=REF,
        exact=Policy("canonical", "exact").name,
        history=Policy("history", "empty").name,
    )
    for kind, family in [("simple", SIMPLE), ("value", VALUE)]:
        choices["secondary_" + kind] = full_cap(rows, family)["name"]
        for label, mul in [("zero", 0.0), ("half", 0.5), ("double", 2.0)]:
            choices[label + "_" + kind] = pick(
                rows, family, tuple(m * mul for m in MARGINS)
            )["name"]
        choices["whole_" + kind] = pick(
            [r for r in rows if not parse(r["name"]).mode.startswith("layer-")], family
        )["name"]
    # Independently chosen higher-quality incumbent, with a separate calibration of the cheaper policies.
    stronger = max(
        [
            byname[choices["secondary_simple"]],
            byname[choices["secondary_value"]],
            byname[REF],
        ],
        key=lambda r: (r["hit"], r["ndcg"]),
    )
    choices["strong_reference"] = stronger["name"]
    choices.update(old_transfer())
    for kind, methods in [("simple", SIMPLE), ("value", VALUE)]:
        for h, d in [
            (0, 0.001),
            (0.001, 0.001),
            (0.0025, 0),
            (0.0025, 0.0005),
            (0.0025, 0.002),
            (0.005, 0.001),
        ]:
            choices[f"surface_{h:g}_{d:g}_{kind}"] = pick(rows, methods, (h, d))["name"]
        for cap in [160, 256, 384, 512, 768, 1004]:
            options = [
                r
                for r in rows
                if (p := parse(r["name"])).method in methods
                and p.scope == 1
                and p.mode in ("cap", "layer-cap")
                and p.cap == cap
            ]
            choices[f"budget_{cap}_{kind}"] = max(
                options, key=lambda r: (r["hit"] + 2.5 * r["ndcg"], -r["bytes"])
            )["name"]
    # Prespecified mechanistic controls at the same cap and candidate pool.
    for k in ["reach", "turnover", "plug", "impact", "residual", "placebo", "safe"]:
        choices["mechanism_" + k] = Policy(k, "cap", 0, 512).name
    for k in ["reach", "turnover", "plug", "pairmass", "safe"]:
        choices["extension_" + k] = Policy(k, "layer-cap", 1, 512).name
    choices["unshipped_control"] = Policy("plug", "cap", 0, 1004).name
    choices["expand_control"] = Policy("plug", "cap", 1, 1004).name
    # An ordinary deployable baseline whose development mean payload is closest to the value winner.
    v = byname[choices["value"]]
    peers = [
        r
        for r in rows
        if parse(r["name"]).method in SIMPLE and r["bytes"] <= v["bytes"] + 1
    ]
    choices["matched_simple"] = max(
        peers,
        key=lambda r: min(
            (r["hit"] - byname[REF]["hit"]) / 0.0025,
            (r["ndcg"] - byname[REF]["ndcg"]) / 0.001,
        ),
    )["name"]
    if ds == "adressa":
        transfer = json.loads((HERE / "frozen-otto.json").read_text())["roles"]
        for name in ["simple", "value", "secondary_simple", "secondary_value"]:
            choices["otto_" + name] = transfer[name]
    frozen = dict(
        dataset=ds,
        calibration=CAL[ds],
        margins=list(MARGINS),
        mean_byte_unit="issued refresh",
        rules_searched=len(rows),
        roles=choices,
    )
    (HERE / f"frozen-{ds}.json").write_text(json.dumps(frozen, indent=2) + "\n")
    selected = []
    for role, name in choices.items():
        if name in byname:
            selected.append({"role": role, **byname[name]})
    write(HERE / "results" / f"{ds}-calibration.csv", selected)
    print(
        ds,
        "selected",
        [
            (k, choices[k], round(byname[choices[k]]["bytes"], 2))
            for k in ["simple", "value", "secondary_simple", "secondary_value"]
        ],
    )


def locked(ds):
    return json.loads((HERE / f"frozen-{ds}.json").read_text())["roles"]


def final(ds, dates, tag="test"):
    options = {n: parse(n) for n in locked(ds).values()}
    for d in dates:
        evaluate(ds, d, list(options.values()), tag, True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["refine", "freeze", "test"])
    p.add_argument("ds", choices=CAL)
    p.add_argument("dates", nargs="*")
    a = p.parse_args()
    if a.action == "refine":
        refine(a.ds)
    if a.action == "freeze":
        freeze(a.ds)
    if a.action == "test":
        final(a.ds, a.dates)
