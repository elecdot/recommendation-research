"""Separate ascertainable source reach from conditional signed ranking utility."""

import argparse
import json
import numpy as np
from data import HERE
from inference import write
from learn import arrays_at
from models import old_origins
from study import bank_path
from external import TEST as OTTO
from news import TEST as NEWS


def calculate(ds, dates):
    rows = []
    capture = []
    for date in dates:
        b = bank_path(ds, date)
        info = json.loads((b / "info.json").read_text())
        w = info["issued"] / info["sample"]
        x, ids, y = arrays_at(ds, date)
        for kind, mask in [
            ("all", np.ones(len(y), bool)),
            ("incumbent", ids[:, 2] == 1),
            ("unshipped", ids[:, 2] == 0),
        ]:
            issued = ids[mask, 3].astype(float)
            reach = x[mask, 0] * issued
            actual = y[mask, 0]
            H = x[mask, 7]
            D = x[mask, 8]
            den = float(info["sample"])
            rows.append(
                dict(
                    dataset=ds,
                    origin=date,
                    rows=kind,
                    issued=info["issued"],
                    sample=info["sample"],
                    candidate_keys=int(mask.sum()),
                    sample_activations=int(actual.sum()),
                    predicted_reach=reach.sum() / den,
                    observed_reach=actual.sum() / den,
                    plug_hit=(reach * H).sum() / den,
                    observed_reach_plug_hit=(actual * H).sum() / den,
                    observed_hit=(y[mask, 1] - y[mask, 2]).sum() / den,
                    plug_ndcg=(reach * D).sum() / den,
                    observed_reach_plug_ndcg=(actual * D).sum() / den,
                    observed_ndcg=y[mask, 3].sum() / den,
                )
            )
        for name, score in [
            ("cloud_order", x[:, 6]),
            ("global_popularity", x[:, 5]),
            ("conditional_reach", x[:, 0]),
        ]:
            order = np.lexsort((ids[:, 1], -score, ids[:, 0]))
            anchor = ids[order, 0]
            start = np.r_[0, np.nonzero(anchor[1:] != anchor[:-1])[0] + 1]
            n = np.diff(np.r_[start, len(order)])
            pos = np.arange(len(order)) - np.repeat(start, n)
            for part in [0.1, 0.25, 0.5]:
                selected = order[pos < np.repeat(np.ceil(n * part), n)]
                capture.append(
                    dict(
                        dataset=ds,
                        origin=date,
                        rule=name,
                        fraction=part,
                        sampling_weight=w,
                        captured_activations=int(y[selected, 0].sum()),
                        all_activations=int(y[:, 0].sum()),
                        expected_row_slots=int(ids[selected, 3].sum(dtype=np.int64)),
                        all_row_slots=int(ids[:, 3].sum(dtype=np.int64)),
                    )
                )
    write(HERE / "results" / f"{ds}-calibration-mechanism.csv", rows)
    write(HERE / "results" / f"{ds}-reach.csv", capture)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    a = p.parse_args()
    calculate(
        a.ds,
        OTTO
        if a.ds == "otto"
        else NEWS
        if a.ds == "adressa"
        else old_origins(a.ds)[-3:],
    )
