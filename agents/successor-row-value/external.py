"""Run the OTTO training/calibration stages. The sealed publisher test file is a separate subcommand."""

import argparse
import json
import subprocess
import sys
from data import ART, HERE, OLD, prepare
from models import directory, queries
from study import binary, prepare_bank

sys.path.insert(0, str(OLD))
from run import Layout

T0 = "2022-08-23T22"
T1 = "2022-08-28T22"
FIT = ("2022-08-24T22", "2022-08-25T22")
CAL = ("2022-08-26T22", "2022-08-27T22")
TEST = (
    "2022-08-28T22",
    "2022-08-29T22",
    "2022-08-30T22",
    "2022-08-31T22",
    "2022-09-01T22",
    "2022-09-02T22",
    "2022-09-03T22",
)


def choose_reference(ds="otto", origin=T0):
    q = queries(ds, origin, "train", 24 if ds == "otto" else 6, 18000, origin)
    out = ART / ("ref-selection" if ds == "otto" else "news-ref-selection")
    out.mkdir(exist_ok=True)
    history = (
        [(False, False), (True, False)]
        if ds == "otto"
        else [(False, False), (True, False), (False, True)]
    )
    cs = [
        Layout(
            k,
            1024,
            p,
            d,
            d,
            repeat=r,
            exclude=exclude,
            history_open=r,
            shared=relation,
            pruning=pruning,
        )
        for k in ["local", "dictionary"]
        for p in [25, 50]
        for d in [4, 8]
        for r, exclude in history
        for relation in [False, True]
        for pruning in [0, 2]
    ]
    (out / "configs.tsv").write_text("\n".join(c.native() for c in cs) + "\n")
    rows = []
    for server in ["direct", "shared"]:
        result = out / (server + ".tsv")
        subprocess.run(
            [
                binary("reference"),
                directory(ds, origin),
                q,
                out / "configs.tsv",
                server,
                result,
            ],
            check=True,
        )
        for c, line in zip(cs, result.read_text().splitlines(), strict=True):
            name, count, h, d, w, n = line.split()
            assert name == c.name
            rows.append(
                (
                    float(h) / float(count),
                    float(d) / float(count),
                    -float(w) / float(n),
                    server,
                    c.native(),
                )
            )
    # Give NDCG a guard when several layouts attain similar fresh hit rates.
    peak = max(v[1] for v in rows)
    best = max(v for v in rows if v[1] >= peak - 0.003)
    target = HERE / (
        "external-reference.json" if ds == "otto" else "news-reference.json"
    )
    target.write_text(
        json.dumps(
            dict(
                server=best[3],
                config=best[4],
                selection=origin,
                fresh_hit=best[0],
                fresh_ndcg=best[1],
                mean_bytes=-best[2],
                candidates=len(rows),
            ),
            indent=2,
        )
        + "\n"
    )
    print(best, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["reference", "fit", "calibrate", "confirm"])
    a = p.parse_args()
    if a.stage == "reference":
        choose_reference()
    else:
        if a.stage == "confirm" and not (HERE / "frozen-otto.json").is_file():
            raise ValueError("freeze OTTO policies before confirmation")
        dates = FIT if a.stage == "fit" else (CAL if a.stage == "calibrate" else TEST)
        part = "test" if a.stage == "confirm" else "train"
        if part == "test" and not (ART / "otto-test/data.json").exists():
            prepare(part)
        for date in dates:
            queries(
                "otto",
                date,
                part,
                24,
                30000 if part == "test" else 16000,
                T1 if part == "test" else T0,
            )
            prepare_bank("otto", date)
