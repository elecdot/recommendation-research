"""Wire-only auditing and sensitivity to generic lossless transport compression."""

import argparse
import struct
import subprocess
import zlib
import numpy as np
from data import ART, HERE
from inference import write
from external import TEST as OTTO
from news import TEST as NEWS
from selection import locked
from study import binary, bank_path
from trial import Trial


def evaluate(ds):
    roles = locked(ds)
    summary = []
    oracle = []
    for date in OTTO if ds == "otto" else NEWS:
        t = Trial(ds, date, "test")
        b = bank_path(ds, date)
        subprocess.run(
            [binary("oracle"), b, ART / "queries" / f"{ds}-{date}.bin"], check=True
        )
        h = np.fromfile(b / "oracle.bin", "<u4").reshape(len(t.q), 6)
        for group, mask in [
            ("all", np.ones(len(t.q), bool)),
            ("seen_anchor_10plus", h[:, 4] >= 10),
            ("has_fresh", t.q[:, 2] >= 3),
        ]:
            if mask.any():
                oracle.append(
                    dict(
                        dataset=ds,
                        origin=date,
                        group=group,
                        count=int(mask.sum()),
                        weight=t.weight,
                        activated=h[mask, 0].mean(),
                        needed=h[mask, 1].mean(),
                        shared=h[mask, 2].mean(),
                        mean_needed_rows=h[mask, 3].mean(),
                        no_needed=(h[mask, 3] == 0).mean(),
                    )
                )
        # Randomly sample refreshes. Compress once per unique anchor/policy pair and restore every sampled compressed stream.
        pick = np.random.default_rng(1621).choice(
            len(t.q), min(2000, len(t.q)), replace=False
        )
        mult = np.bincount(t.groups[pick], minlength=len(t.a))
        keys = [
            "reference",
            "exact",
            "history",
            "simple",
            "value",
            "secondary_simple",
            "secondary_value",
            "half_simple",
            "half_value",
            "zero_simple",
            "zero_value",
        ]
        by = {t.index[roles[key]]: [] for key in keys}
        for key in keys:
            by[t.index[roles[key]]].append(key)
        totals = {key: np.zeros(5) for key in keys}
        with (t.dir / "packets.bin").open("rb") as f:
            for j, w in enumerate(mult):
                for k in range(len(t.names)):
                    length = struct.unpack("<I", f.read(4))[0]
                    if not w or k not in by:
                        f.seek(length, 1)
                        continue
                    data = f.read(length)
                    pack = zlib.compress(data, 6)
                    assert (
                        len(data) == length == int(t.bytes[k, j])
                        and zlib.decompress(pack) == data
                    )
                    vals = np.array(
                        [
                            length,
                            min(length, len(pack)) + 1,
                            len(pack) < length,
                            length + 20,
                            1,
                        ]
                    )
                    for key in by[k]:
                        totals[key] += w * vals
            assert not f.read(1)
        for key, a in totals.items():
            total = a[-1]
            summary.append(
                dict(
                    dataset=ds,
                    origin=date,
                    role=key,
                    sample=int(total),
                    issued=t.man["issued"],
                    wire=a[0] / total,
                    adaptive_zlib=a[1] / total,
                    deflated_fraction=a[2] / total,
                )
            )
    write(HERE / "results" / f"{ds}-compression.csv", summary)
    write(HERE / "results" / f"{ds}-hindsight.csv", oracle)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    evaluate(p.parse_args().ds)
