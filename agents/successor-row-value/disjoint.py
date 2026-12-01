"""Disjoint earlier OTTO episode blocks compare equally tuned depth allocators."""

import argparse
import json
import subprocess

import numpy as np
from contextual import contextualize
from data import HERE
from inference import MARGINS, REF, Paired, write
from models import build, directory, queries
from scipy.stats import norm
from selection import locked
from study import bank_path, binary, prepare_bank
from trial import Policy, evaluate, parse

TRAIN_ORIGIN = "2022-08-10T22"
CAL = ["2022-08-11T22", "2022-08-12T22"]
TEST = ["2022-08-13T22", "2022-08-14T22", "2022-08-15T22"]


def summarize(fixed):
    # The original five-statement bounds apply to each two-nominee comparison.
    # Also show a single family covering both quality endpoints of all eight candidates.
    joint_z = norm.ppf(1 - 0.05 / (2 * len(fixed)))
    rows = []
    for estimator in ["source", "context"]:
        paired = Paired("otto", TEST, "disjoint-test-" + estimator)
        for role, name in fixed.items():
            if not role.startswith(estimator + "_"):
                continue
            record = paired.stats(name)
            hit = record["loss_hit"] + joint_z * record["hit_se"]
            ndcg = record["loss_ndcg"] + joint_z * record["ndcg_se"]
            rows.append(
                dict(
                    role=role,
                    **record,
                    all_nominee_hit_upper=hit,
                    all_nominee_ndcg_upper=ndcg,
                    all_nominee_pass=bool(hit <= MARGINS[0] and ndcg <= MARGINS[1]),
                )
            )
        for prefix in ["", "transfer_"]:
            key = estimator + "_" + prefix
            record = paired.stats(fixed[key + "value"], fixed[key + "simple"])
            rows.append(
                dict(
                    role=key + "value_vs_simple",
                    **record,
                    all_nominee_hit_upper="",
                    all_nominee_ndcg_upper="",
                    all_nominee_pass="",
                )
            )
    write(HERE / "results/disjoint-otto.csv", rows)


def stages(stage):
    if stage == "report":
        summarize(json.loads((HERE / "disjoint-choices.json").read_text()))
        return
    dates = CAL if stage == "calibrate" else TEST
    origin = TRAIN_ORIGIN if stage == "calibrate" else TEST[0]
    m = directory("otto", origin)
    if not (m / "model.json").exists():
        build("otto", origin)
    if stage == "calibrate":
        options = [parse(REF), Policy("canonical", "exact")]
        for method in ["plug", "pairmass"]:
            for variant in ["risk", "layer-risk"]:
                for risk in np.geomspace(0.0003, 0.05, 32):
                    options.append(
                        Policy(method, variant, 0, 1004, round(float(risk), 7))
                    )
        # Include the already locked official-week nominees as hard-transfer benchmarks.
        options.extend(
            parse(n)
            for _, n in json.loads((HERE / "context-otto.json").read_text()).values()
        )
        options.extend(parse(locked("otto")[k]) for k in ["simple", "value"])
        options = list({p.name: p for p in options}.values())
    else:
        fixed = json.loads((HERE / "disjoint-choices.json").read_text())
    for date in dates:
        q = queries(
            "otto", date, "train", 24, 18000 if stage == "calibrate" else 30000, origin
        )
        prepare_bank("otto", date)
        b = bank_path("otto", date)
        x = np.memmap(b / "features.bin", "<f4", "r").reshape(-1, 18)
        scores = np.lib.format.open_memmap(
            b / "scores.npy", mode="w+", dtype="<f4", shape=(len(x), 13)
        )
        scores[:] = 0
        scores[:, 2] = x[:, 0]
        scores[:, 5] = x[:, 0] * (np.maximum(x[:, 7], 0) + 2.5 * np.maximum(x[:, 8], 0))
        scores[:, -1] = x[:, 14]
        # Whole-row target-mass needs its own score; build after computing conditional prefixes.
        subprocess.run([binary("levels"), m, m, q, b, "shared"], check=True)
        level = np.memmap(b / "level-features.bin", "<f4", "r").reshape(-1, 8, 4)
        scores[:, 1] = x[:, 0] * level[np.arange(len(x)), x[:, 13].astype(int) - 1, 2]
        scores.flush()
        scores.tofile(b / "scores.bin")
        for estimator, folder in [
            ("source", b),
            ("context", contextualize("otto", date, 8)),
        ]:
            active = (
                options
                if stage == "calibrate"
                else list(
                    {
                        n: parse(n)
                        for n in [
                            REF,
                            *(
                                v
                                for k, v in fixed.items()
                                if k.startswith(estimator + "_")
                            ),
                        ]
                    }.values()
                )
            )
            evaluate(
                "otto",
                date,
                active,
                f"disjoint-{stage}-{estimator}",
                stage != "calibrate",
                bank_override=folder,
            )
    if stage == "calibrate":
        chosen = {}
        for est in ["source", "context"]:
            p = Paired("otto", CAL, "disjoint-calibrate-" + est)
            stats = [p.stats(n) for n in p.names]
            for family, method in [("simple", "pairmass"), ("value", "plug")]:
                eligible = [
                    r
                    for r in stats
                    if (parse(r["name"]).method in ("canonical", method))
                    and r["pass_both"]
                ]
                chosen[est + "_" + family] = min(
                    eligible, key=lambda r: (r["bytes"], -r["ndcg"])
                )["name"]
                if est == "source":
                    chosen[est + "_transfer_" + family] = locked("otto")[family]
                else:
                    chosen[est + "_transfer_" + family] = json.loads(
                        (HERE / "context-otto.json").read_text()
                    )["probability" if family == "simple" else "utility"][1]
        (HERE / "disjoint-choices.json").write_text(json.dumps(chosen, indent=2) + "\n")
    else:
        summarize(fixed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["calibrate", "test", "report"])
    stages(parser.parse_args().stage)
