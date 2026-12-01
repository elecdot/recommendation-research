"""Cross the row score with the allowed lengths under identical marginal-byte allocation."""

import argparse
import json

import numpy as np
from data import HERE
from external import TEST as OTTO
from inference import REF, Paired, write
from news import TEST as NEWS
from selection import CAL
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["calibrate", "confirm"])
    parser.add_argument("dataset", choices=["otto", "adressa"])
    args = parser.parse_args()
    (calibrate if args.stage == "calibrate" else confirm)(args.dataset)
