"""Verify chronology, wire accounting, exact slates and prefix-only selection."""

import subprocess
import tempfile
from pathlib import Path
import numpy as np
from data import ART, PREVIOUS, episodes
from study import binary, ref_spec
from models import directory


def run():
    stream = [
        dict(type="clicks", ts=t, aid=a)
        for t, a in [
            (1, 4),
            (2, 5),
            (2, 6),
            (3, 7),
            (2000000, 1),
            (2000000, 1),
            (2000001, 2),
        ]
    ]
    assert list(episodes(stream)) == [([1], [4]), ([2000000, 2000001], [1, 2])]
    subprocess.run([binary("codec_test")], check=True)
    ds, date = "globo", "2017-10-07T12"
    spec = ref_spec(ds)
    q = (
        np.fromfile(ART / "queries" / f"{ds}-{date}.bin", "<u8")
        .reshape(-1, 15)[:24]
        .copy()
    )
    with tempfile.TemporaryDirectory(dir=ART) as temporary:
        t = Path(temporary)
        config = t / "ref"
        config.write_text(spec["config"] + "\n")

        def generate(tag, query):
            path = t / (tag + ".bin")
            query.tofile(path)
            dest = t / tag
            subprocess.run(
                [
                    binary("bank"),
                    PREVIOUS / "snapshots" / f"{ds}-{date}",
                    directory(ds, date),
                    path,
                    config,
                    spec["server"],
                    dest,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            return dest

        a = generate("original", q)
        altered = q.copy()
        altered[:, 2] = 1
        altered[:, 4:9] = 0
        b = generate("censored", np.concatenate((altered, altered[:5])))
        assert (a / "bank.bin").read_bytes() == (b / "bank.bin").read_bytes()
        assert (a / "features.bin").read_bytes() == (b / "features.bin").read_bytes()
        print(
            "Changing future targets, lengths and anchor multiplicities left the encoder bank and predictors byte-identical."
        )


if __name__ == "__main__":
    run()
