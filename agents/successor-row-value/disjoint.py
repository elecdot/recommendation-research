"""Disjoint earlier OTTO episode blocks compare equally tuned depth allocators."""

import argparse
import json
import numpy as np

from data import HERE
from models import build, directory, queries
from study import bank_path, prepare_bank, binary
from trial import Policy, parse, evaluate
from selection import locked
from inference import REF, Paired, write
from contextual import contextualize
import subprocess

TRAIN_ORIGIN = "2022-08-10T22"
CAL = ["2022-08-11T22", "2022-08-12T22"]
TEST = ["2022-08-13T22", "2022-08-14T22", "2022-08-15T22"]


def stages(stage):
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
        rows = []
        for est in ["source", "context"]:
            p = Paired("otto", TEST, "disjoint-test-" + est)
            for k, n in fixed.items():
                if k.startswith(est + "_"):
                    rows.append(dict(role=k, **p.stats(n)))
            rows.append(
                dict(
                    role=est + "_value_vs_simple",
                    **p.stats(fixed[est + "_value"], fixed[est + "_simple"]),
                )
            )
        write(HERE / "results/disjoint-otto.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["calibrate", "test"])
    stages(parser.parse_args().stage)
