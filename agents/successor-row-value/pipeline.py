"""Reproduce the study from prepared logs with frozen settings, or regenerate development choices."""

import argparse
import subprocess
import sys

from alternatives import run as histories
from check_wire import audit as wire_check
from checks import run as checks
from context_pairs import run as context_pairs
from contextual import calibrate as context_cal
from contextual import confirm as context_test
from data import HERE, OLD, prepare
from disjoint import stages as disjoint
from external import CAL as OCAL
from external import FIT, T0, T1, choose_reference
from external import TEST as OTEST
from forecast import calculate as forecasts
from granularity import calibrate as granularity_cal
from granularity import compare_context
from granularity import confirm as granularity_test
from guard import arrays as guard_diagnostics
from guard import calibrate as guard_cal
from guard import confirm as guard_test
from history_overlay import run as overlay
from inference import summary, write
from learn import OLD_DATA, old_fit, scores, train
from matched_budget import run as matched_budget
from mechanism import mechanism
from models import build, old_origins, queries
from news import TEST as NTEST
from news import prepare_news
from news import run as news_stage
from portfolio import calibrate as portfolio_cal
from portfolio import report as portfolio_test
from recalibrate import extra_news
from recalibrate import run as recalibration
from report_results import report
from selection import CAL, final, freeze, refine
from snapshots import WINDOWS
from snapshots import build as old_build
from study import prepare_bank
from trial import baseline_grid, evaluate, grid, layer_grid
from wire import evaluate as wire


def old_data():
    for ds in OLD_DATA:
        subprocess.run([sys.executable, OLD / "prepare.py", ds], check=True)
        for date in old_origins(ds):
            old_build(ds, date)
            build(ds, date)
            queries(ds, date, "train", WINDOWS[ds][2], 8000)
            prepare_bank(ds, date)
    old = train(old_fit())
    for ds in OLD_DATA:
        for date in old_origins(ds)[-3:]:
            scores(ds, date, old, old)
            evaluate(ds, date, grid(), "sweep")
        summary(ds, old_origins(ds)[-3:], "sweep")
        write(
            HERE / "results" / f"{ds}-mechanism.csv",
            mechanism(ds, old_origins(ds)[-3:], "sweep"),
        )


def historical(ds, reselect=False):
    old = train(old_fit())
    if ds == "otto":
        prepare("train")
        build(ds, T0)
        build(ds, T1)
        if reselect:
            choose_reference()
        for date in [*FIT, *OCAL]:
            queries(ds, date, "train", 24, 16000, T0)
            prepare_bank(ds, date)
        fit = FIT
        cal = OCAL
    else:
        prepare_news("train")
        if reselect:
            news_stage("reference")
        news_stage("development")
        fit = ["2017-01-04T12", "2017-01-04T18"]
        cal = ["2017-01-05T00", "2017-01-05T12"]
    local = train([(ds, d) for d in fit])
    for date in cal:
        scores(ds, date, old, local)


def development(ds):
    for date in CAL[ds]:
        for tag, opts in [
            ("sweep", grid()),
            ("layers", layer_grid()),
            ("baselines", baseline_grid()),
        ]:
            evaluate(ds, date, opts, tag)
    refine(ds)
    freeze(ds)


def calibration_replay(ds):
    final(ds, CAL[ds], "verify-cal")


def confirmation(ds):
    old = train(old_fit())
    if ds == "otto":
        prepare("test")
        dates = OTEST
        fit = FIT
        for date in dates:
            queries(ds, date, "test", 24, 30000, T1)
            prepare_bank(ds, date)
    else:
        news_stage("confirm")
        dates = NTEST
        fit = ["2017-01-04T12", "2017-01-04T18"]
    local = train([(ds, d) for d in fit])
    for date in dates:
        scores(ds, date, old, local)
    final(ds, dates)
    report(ds, dates)
    write(HERE / "results" / f"{ds}-mechanism.csv", mechanism(ds, dates, "test"))
    forecasts(ds, dates)
    wire_check(ds)


def supplement(ds, reselect=False):
    calibration_replay(ds)
    if ds == "adressa":
        extra_news()
    if reselect:
        guard_cal(ds)
        portfolio_cal(ds)
        context_cal(ds)
        granularity_cal(ds)
    else:
        guard_diagnostics(ds, CAL[ds], "verify-cal")
    guard_test(ds)
    portfolio_test(ds)
    recalibration(ds)
    wire(ds)
    histories(ds)
    overlay(ds)
    context_test(ds)
    context_pairs(ds)
    matched_budget(ds)
    granularity_test(ds)
    if ds == "otto":
        if reselect:
            disjoint("calibrate")
        disjoint("test")
        compare_context()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "stage",
        choices=[
            "discovery",
            "history",
            "select",
            "cal-replay",
            "confirm",
            "supplement",
            "checks",
        ],
    )
    p.add_argument("dataset", nargs="?", choices=["otto", "adressa"])
    p.add_argument("--reselect", action="store_true")
    args = p.parse_args()
    if args.stage not in {"checks", "discovery"} and args.dataset is None:
        p.error("the selected stage needs a dataset (otto or adressa)")
    if args.stage == "discovery":
        old_data()
    elif args.stage == "checks":
        checks()
    elif args.stage == "history":
        historical(args.dataset, args.reselect)
    elif args.stage == "select":
        development(args.dataset)
    elif args.stage == "cal-replay":
        calibration_replay(args.dataset)
    elif args.stage == "confirm":
        confirmation(args.dataset)
    else:
        supplement(args.dataset, args.reselect)
