"""Record exact input and output fingerprints for the supplementary experiments."""

import hashlib
import json

from analyze import RESULTS, file_hash, write_csv
from category_data import PROPERTY_HASHES
from run import ART
from snapshots import WINDOWS


def main():
    rows = []
    for run in sorted((ART / "runs").glob("*/*/run.json")):
        tag = run.parent.parent.name
        if not tag.startswith(("repriced", "hourly", "six-hour","precision-ref")):
            continue
        meta = json.loads(run.read_text())
        data = meta["snapshot"]
        rows.append(
            dict(
                analysis=tag,
                dataset=meta["dataset"],
                origin=meta["origin"],
                sessions=meta["sessions"],
                training_half_life_days=data["decay_half_days"],
                train_events=data["train_events"],
                max_train_ms=data["max_train_ms"],
                git_commit=meta["git_commit"],
                queries_sha256=meta["query_sha256"],
                config_sha256=file_hash(run.parent / "configs.tsv"),
                outcomes_sha256=file_hash(run.parent / "outcome.bin"),
                summaries_sha256=file_hash(run.parent / "summary.csv"),
            )
        )
    write_csv("supplement-runs.csv", rows)
    tables = {}
    for ds in WINDOWS:
        p = ART / ds
        tables[ds] = {
            "preparation": json.loads((p / "prepared.json").read_text()),
            "arrays": {f.name: file_hash(f) for f in sorted(p.glob("*.npy"))},
        }
    def manifests(directory):
        records=[]
        for f in sorted((ART/directory).glob("*/manifest.json")):
            record=json.loads(f.read_text())
            if record["stage"]=="confirm":
                records.append(record)
        return records
    cats=manifests("categories")
    packed=manifests("precision")
    source_sets = {}
    for m in cats+packed:
        sources = m.pop("source_sha256")
        key=hashlib.sha256(json.dumps(sources,sort_keys=True).encode()).hexdigest()[:12]
        if key in source_sets:
            assert sources == source_sets[key]
        source_sets[key] = sources
        m["source_set"] = key
    out = {
        "datasets": tables,
        "retail_property_archive_sha256": PROPERTY_HASHES,
        "source_sets": source_sets,
        "category_runs": cats,
        "precision_runs": packed,
        "four_level_controls": {str(p.parent.name):{"config":file_hash(p.parent/"four-level.tsv"),
                                 "outcome":file_hash(p)} for p in sorted((ART/"precision").glob("*/four-level.bin"))},
    }
    (RESULTS / "data-provenance.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
