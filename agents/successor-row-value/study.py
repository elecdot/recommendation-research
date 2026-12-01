"""Build refresh-time designs and run fixed-inventory interventions."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from data import ART, HERE, OLD, PREVIOUS, digest
from models import directory, old_origins

sys.path.insert(0, str(OLD))
from frozen import read_choices


def binary(name):
    target = ART / name
    sources = [
        HERE / (name + ".cpp"),
        *HERE.glob("*.hpp"),
        OLD / "cloud.hpp",
        OLD / "packet.hpp",
        OLD / "factor.hpp",
    ]
    if (
        not target.exists()
        or max(s.stat().st_mtime for s in sources) > target.stat().st_mtime
    ):
        with tempfile.TemporaryDirectory(dir=ART) as tmp:
            tmp = Path(tmp) / name
            subprocess.run(
                [
                    "g++",
                    "-std=c++20",
                    "-O3",
                    "-Wall",
                    "-Wextra",
                    str(sources[0]),
                    "-o",
                    str(tmp),
                ],
                check=True,
            )
            os.replace(tmp, target)
    return target


def ref_spec(ds):
    if ds in ("otto", "adressa"):
        name = "external-reference.json" if ds == "otto" else "news-reference.json"
        return json.loads((HERE / name).read_text())
    server, c = read_choices(ds)[1024, "browsed", "routed"]
    return {"server": server, "config": c.native()}


def bank_path(ds, date):
    return ART / "banks" / f"{ds}-{date}"


def prepare_bank(ds, date, spec=None, suffix=""):
    q = ART / "queries" / f"{ds}-{date}.bin"
    qinfo = json.loads(q.with_suffix(".json").read_text())
    mo = qinfo["model_origin"]
    aux = directory(ds, mo)
    model = aux if ds in ("otto", "adressa") else PREVIOUS / "snapshots" / f"{ds}-{mo}"
    b = bank_path(ds, date)
    if suffix:
        b = b.parent / (b.name + suffix)
    b.mkdir(parents=True, exist_ok=True)
    spec = spec or ref_spec(ds)
    (b / "ref.tsv").write_text(spec["config"] + "\n")
    subprocess.run(
        [binary("bank"), model, aux, q, b / "ref.tsv", spec["server"], b], check=True
    )
    (b / "info.json").write_text(
        json.dumps(
            {
                **qinfo,
                **spec,
                "model": json.loads((aux / "model.json").read_text()),
                "phase1_reference": "1b5f87e",
                "bank_sha256": digest(b / "bank.bin"),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("dates", nargs="*")
    a = p.parse_args()
    for d in a.dates or old_origins(a.dataset):
        prepare_bank(a.dataset, d)
