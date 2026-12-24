"""Run the archived comparison. Reserved sources are named explicitly."""

import argparse
import json

import numpy as np

import cards
from evaluate import assess_event, combine, results
from learn import train


def tidy(value):
    if isinstance(value, dict):
        return {k: tidy(v) for k, v in value.items()}
    if isinstance(value, list):
        return [tidy(v) for v in value]
    if isinstance(value, float | np.floating):
        return round(float(value), 10) if abs(value) > 1e-11 else 0.0
    return value


def fit_models():
    events = cards.load_development()
    return {
        "raw": train(events, False).tolist(),
        "projected": train(events, True).tolist(),
    }


def development(fits):
    events = cards.load_development()
    rows = [assess_event(e, fits) for e in events]
    return results(rows, [0] * len(rows))


def reserved(source, fits, *, nonquota=False):
    args = {} if not nonquota else {"waves": cards.NON_QUOTA_WAVES}
    audit = {}
    events = cards.load_reserved(source, protocol_frozen=True, audit=audit, **args)
    labels = cards.cluster_labels(source, **args)
    rows = [assess_event(e, fits) for e in events]
    result = results(rows, labels)
    audit["participant_events_seen"] = sum(len(e) for e in events)
    audit["fewer_than_two"] = sum(len(row) < 2 for e in events for row in e.values())
    result["audit"] = audit
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["development", "reserved", "sensitivity"])
    parser.add_argument("--protocol-frozen", action="store_true")
    args = parser.parse_args()
    fits = fit_models()
    if args.phase == "development":
        out = development(fits)
    elif not args.protocol_frozen:
        parser.error("Review and freeze the protocol before scoring reserved cards")
    elif args.phase == "reserved":
        out = {k: reserved(k, fits) for k in ("mixmosa", "columbia", "northwestern")}
        out["combined"] = combine(out)
    else:
        out = reserved("columbia", fits, nonquota=True)
    out["coefficients"] = fits
    print(json.dumps(tidy(out), indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
