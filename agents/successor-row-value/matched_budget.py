"""Reinvest with each anchor's smaller originally realized payload as a common hard limit."""

import argparse
import numpy as np
from data import HERE
from external import TEST as OTTO
from news import TEST as NEWS
from inference import Paired, write
from selection import locked
from trial import Trial, parse, evaluate


def run(ds):
    roles = locked(ds)
    names = [roles[k] for k in ["secondary_simple", "secondary_value"]]
    dates = OTTO if ds == "otto" else NEWS
    for d in dates:
        t = Trial(ds, d, "test")
        caps = np.minimum(t.bytes[t.index[names[0]]], t.bytes[t.index[names[1]]])
        evaluate(
            ds,
            d,
            [parse(n) for n in dict.fromkeys(names)],
            "paircap",
            True,
            matched_caps=caps,
        )
    p = Paired(ds, dates, "paircap")
    r = p.stats(names[1], names[0])
    write(HERE / "results" / f"{ds}-paired-cap.csv", [{"dataset": ds, **r}])
    print(ds, r["saving"], r["loss_hit"], r["loss_ndcg"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    run(p.parse_args().ds)
