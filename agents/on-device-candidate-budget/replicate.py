"""Rebuild one real snapshot per dataset and compare independent replays byte for byte."""

import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from analyze import Run, file_hash, write_csv
from frozen import PRIMARY, read_choices
from run import ART, replay
from snapshots import WINDOWS, build, folder


def main():
    rows = []
    for ds in WINDOWS:
        date = WINDOWS[ds][4][0]
        original = folder(ds, date)
        choices = read_choices(ds)
        selected = {}
        for regime in ["packet", "browsed"]:
            for role in ["routed", "static", "local_factors"]:
                server, c = choices[PRIMARY, regime, role]
                selected.setdefault(server, {})[c.name] = c
        with tempfile.TemporaryDirectory(dir=ART) as tmp:
            rebuilt = Path(tmp) / "model"
            build(ds, date, destination=rebuilt)
            files = list(original.glob("*.bin"))
            fingerprints = {f.name: file_hash(f) for f in files}
            assert all(
                file_hash(rebuilt / name) == h for name, h in fingerprints.items()
            )
            with (
                np.load(original / "queries.npz") as a,
                np.load(rebuilt / "queries.npz") as b,
            ):
                assert set(a.files) == set(b.files)
                assert all(np.array_equal(a[k], b[k]) for k in a.files)
            for server, policies in selected.items():
                replay(
                    ds,
                    date,
                    list(policies.values()),
                    "replicate-" + server,
                    0,
                    server,
                    snapshot_dir=rebuilt,
                )
                ref = Run(ds, date, "main", server)
                copy = Run(ds, date, "replicate", server)
                assert ref.info["query_sha256"] == copy.info["query_sha256"]
                for name in policies:
                    x, y = ref.view(name), copy.view(name)
                    assert np.array_equal(x, y)
                    rows.append(
                        dict(
                            dataset=ds,
                            origin=date,
                            server=server,
                            layout=name,
                            session_count=len(copy.q),
                            eligible_predictions=int(copy.valid.sum()),
                            compared_output_bytes=y.nbytes,
                            original_and_rebuilt_sha256=hashlib.sha256(
                                y.tobytes()
                            ).hexdigest(),
                            model_files=len(files),
                            model_fingerprint=hashlib.sha256(
                                json.dumps(fingerprints, sort_keys=True).encode()
                            ).hexdigest(),
                        )
                    )
    write_csv("replication.csv", rows)
    print(f"Reproduced {len(rows)} layout-block records from rebuilt snapshots.")


if __name__ == "__main__":
    main()
