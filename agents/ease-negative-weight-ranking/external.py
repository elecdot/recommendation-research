"""Run the prospective Gowalla experiment in its own results directory."""

import argparse
import os
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage", choices=["prepare", "base", "walk", "gate-val", "gate-test", "outcome"]
    )
    stage = parser.parse_args().stage
    study = Path(__file__).resolve().parent
    root = Path(os.environ.get("EASE_RESULTS_DIR", study / "results")).resolve()
    os.environ["EASE_RESULTS_DIR"] = str(root / "gowalla")
    from external_study import nonzero, outcome, prepare, select_base, select_graph
    from gated_magnitudes import run

    if stage in ("gate-val", "gate-test"):
        phase = stage.split("-")[1]
        run("gowalla", phase)
        nonzero(phase)
    else:
        {"prepare": prepare, "base": select_base, "walk": select_graph, "outcome": outcome}[stage]()


if __name__ == "__main__":
    main()
