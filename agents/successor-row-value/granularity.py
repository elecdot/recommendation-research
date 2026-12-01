"""Cross the row score with the allowed lengths under identical marginal-byte allocation."""

import argparse
import json
import struct

import numpy as np
from check_wire import decode
from data import HERE
from external import TEST as OTTO
from inference import MARGINS, REF, Paired, write
from news import TEST as NEWS
from scipy.stats import norm
from selection import CAL
from study import bank_path
from trial import Policy, Trial, evaluate, parse

METHODS = ("reach", "pairmass", "plug")
MODES = {"whole": "layer-full-risk", "prefix": "layer-risk"}
EXACT = Policy("canonical", "exact")


def grid():
    risks = sorted(
        {round(float(v), 7) for v in np.geomspace(0.0003, 0.05, 32)} | {0.0023, 0.005}
    )
    return [
        parse(REF),
        EXACT,
        *(
            Policy(method, mode, 0, 1004, risk)
            for method in METHODS
            for mode in MODES.values()
            for risk in risks
        ),
    ]


def calibrate(dataset):
    tag = "granularity-cal"
    for date in CAL[dataset]:
        evaluate(dataset, date, grid(), tag)
    paired = Paired(dataset, CAL[dataset], tag)
    stats = [paired.stats(name) for name in paired.names]
    exact = next(s for s in stats if s["name"] == EXACT.name)
    choices = {}
    for method in METHODS:
        for depth, mode in MODES.items():
            candidates = [
                s
                for s in stats
                if s["pass_both"]
                and parse(s["name"]).method == method
                and parse(s["name"]).mode == mode
            ]
            best = min(
                [exact, *candidates], key=lambda s: (s["bytes"], -s["ndcg"], s["name"])
            )
            choices[f"{method}_{depth}"] = best["name"]
    # Fixed thresholds distinguish a change in feasible lengths from threshold retuning.
    for method, risk in [("pairmass", 0.0023), ("plug", 0.005)]:
        for depth, mode in MODES.items():
            choices[f"matched_{method}_{depth}"] = Policy(
                method, mode, 0, 1004, risk
            ).name
    (HERE / f"granularity-{dataset}.json").write_text(
        json.dumps(choices, indent=2) + "\n"
    )


def confirm(dataset):
    choices = json.loads((HERE / f"granularity-{dataset}.json").read_text())
    dates = OTTO if dataset == "otto" else NEWS
    tag = "granularity-test"
    options = [parse(name) for name in dict.fromkeys([REF, *choices.values()])]
    for date in dates:
        evaluate(dataset, date, options, tag, True)
        fresh, primary = Trial(dataset, date, tag), Trial(dataset, date, "test")
        for name in set(fresh.names) & set(primary.names):
            i, j = fresh.index[name], primary.index[name]
            assert np.array_equal(fresh.ranks[i], primary.ranks[j]), name
            assert np.array_equal(fresh.bytes[i], primary.bytes[j]), name
    paired = Paired(dataset, dates, tag)
    rows = [dict(role=role, **paired.stats(name)) for role, name in choices.items()]
    for prefix, methods in [("", METHODS), ("matched_", ("pairmass", "plug"))]:
        for method in methods:
            base = prefix + method
            rows.append(
                dict(
                    role=base + "_prefix_vs_whole",
                    **paired.stats(choices[base + "_prefix"], choices[base + "_whole"]),
                )
            )
    write(HERE / "results" / f"{dataset}-granularity.csv", rows)
    audit_depth(dataset)


def audit_depth(dataset):
    decisions = json.loads((HERE / f"granularity-{dataset}.json").read_text())
    records = []
    for date in OTTO if dataset == "otto" else NEWS:
        run = Trial(dataset, date, "granularity-test")
        bank = bank_path(dataset, date)
        meta = np.memmap(bank / "rows.bin", "<u4", "r").reshape(-1, 4)
        features = np.memmap(bank / "features.bin", "<f4", "r").reshape(-1, 18)
        indices = {
            run.index[decisions["matched_pairmass_" + mode]]: mode for mode in MODES
        }
        anchors = set(np.linspace(0, len(run.a) - 1, min(192, len(run.a)), dtype=int))
        counts = {
            "whole_rows": 0,
            "prefix_rows": 0,
            "shortened_prefix_rows": 0,
            "source_sets_differ": 0,
        }
        with (run.dir / "packets.bin").open("rb") as stream:
            for group, (_, start, size, _) in enumerate(run.a):
                selected = {}
                for index in range(len(run.names)):
                    length = struct.unpack("<I", stream.read(4))[0]
                    if group not in anchors or index not in indices:
                        stream.seek(length, 1)
                        continue
                    assert length == run.bytes[index, group]
                    selected[indices[index]] = decode(stream.read(length))[1]
                if selected:
                    block = slice(start, start + size)
                    full_lengths = dict(
                        zip(
                            meta[block, 1], features[block, 13].astype(int), strict=True
                        )
                    )
                    for mode, rows in selected.items():
                        counts[mode + "_rows"] += len(rows)
                        for source, row in rows.items():
                            assert 0 < len(row) <= full_lengths[source]
                            if mode == "whole":
                                assert len(row) == full_lengths[source]
                            else:
                                counts["shortened_prefix_rows"] += int(
                                    len(row) < full_lengths[source]
                                )
                    counts["source_sets_differ"] += int(
                        selected["whole"].keys() != selected["prefix"].keys()
                    )
            assert not stream.read(1)
        records.append(
            {"dataset": dataset, "origin": date, "anchors": len(anchors), **counts}
        )
    write(HERE / "results" / f"{dataset}-row-depth-audit.csv", records)


def compare_context():
    from disjoint import TEST as EARLY

    whole = json.loads((HERE / "granularity-otto.json").read_text())["pairmass_whole"]
    shrink, signed = json.loads((HERE / "context-otto.json").read_text())["utility"]
    transfer_tag = "granularity-transfer"
    for date in EARLY:
        evaluate("otto", date, [parse(REF), parse(whole)], transfer_tag, True)
    rows = []
    # Two quality metrics for each nominee and one byte comparison, in each of two periods.
    joint_z = norm.ppf(1 - 0.05 / 10)
    for period, dates, simple_tag, signed_tag in [
        ("official", OTTO, "granularity-test", f"context-test-{shrink}"),
        ("earlier", EARLY, transfer_tag, "disjoint-test-context"),
    ]:
        probability = Paired("otto", dates, simple_tag)
        contextual = Paired("otto", dates, signed_tag)
        for role, record in [
            ("whole_probability", probability.stats(whole)),
            ("contextual_signed", contextual.stats(signed)),
            (
                "signed_vs_whole",
                contextual.stats(signed, whole, reference_run=probability),
            ),
        ]:
            hit_bound = record["loss_hit"] + joint_z * record["hit_se"]
            ndcg_bound = record["loss_ndcg"] + joint_z * record["ndcg_se"]
            rows.append(
                dict(
                    period=period,
                    role=role,
                    **record,
                    two_period_hit_upper=hit_bound,
                    two_period_ndcg_upper=ndcg_bound,
                    two_period_saving_lower=record["saving"]
                    - joint_z * record["bytes_se"],
                    two_period_pass=bool(
                        hit_bound <= MARGINS[0] and ndcg_bound <= MARGINS[1]
                    ),
                )
            )
    write(HERE / "results/otto-context-vs-whole.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage", choices=["calibrate", "confirm", "compare-context", "audit-depth"]
    )
    parser.add_argument("dataset", choices=["otto", "adressa"])
    args = parser.parse_args()
    if args.stage == "compare-context":
        if args.dataset != "otto":
            parser.error("the disjoint calendar check uses OTTO")
        compare_context()
    elif args.stage == "audit-depth":
        audit_depth(args.dataset)
    else:
        (calibrate if args.stage == "calibrate" else confirm)(args.dataset)
