"""Fingerprint the raw inputs, frozen decisions, packet streams and paired analyses."""

import argparse
import json
import platform
import subprocess
from functools import cache
from pathlib import Path

import numpy as np
import scipy
from data import ART, HERE, OLD, digest
from disjoint import TEST as EARLY_OTTO
from external import TEST as OTTO
from news import TEST as NEWS

FREEZE = "13b6f4a"
CONTEXT_FREEZE = "f009f8e"
RAW = {
    "on-device-candidate-budget": [
        "yoochoose-clicks.zip",
        "retailrocket.zip",
        "globo.zip",
    ],
    "successor-row-value": ["otto-train.zip", "otto-test.zip", "adressa.tar.gz"],
}
PRIMARY_OUTPUTS = [
    "policies",
    "paired",
    "origins",
    "strata",
    "frontier",
    "mechanism",
    "reach",
    "calibration-mechanism",
]
PRIMARY_CONFIGS = [
    "frozen-otto.json",
    "frozen-adressa.json",
    "external-reference.json",
    "news-reference.json",
]


def revision(repo, ref="HEAD"):
    return subprocess.check_output(
        ["git", "rev-parse", ref], cwd=repo, text=True
    ).strip()


def files(path, names):
    return {name: digest(path / name) for name in names}


@cache
def historical_model(path):
    # Seven official OTTO blocks share the same graph. Prefix histories belong to the separate context trial.
    return {
        p.name: digest(p)
        for p in sorted(path.glob("*.bin"))
        if p.name != "prefix-history.bin"
    }


def primary(artifact_root):
    result = {}
    for dataset, dates in [("otto", OTTO), ("adressa", NEWS)]:
        for date in dates:
            key = dataset + "-" + date
            bank = artifact_root / "banks" / key
            trial = artifact_root / "trials/test" / key
            query = artifact_root / "queries" / (key + ".bin")
            info = json.loads((bank / "info.json").read_text())
            manifest = json.loads((trial / "manifest.json").read_text())
            query_hash = digest(query)
            assert (
                manifest["physical_replay"] and manifest["query_sha256"] == query_hash
            )
            result[key] = {
                "model_origin": info["model_origin"],
                "model": info["model"],
                "issued": info["issued"],
                "sample": info["sample"],
                "fresh_predictions": info["fresh_predictions"],
                "query": query_hash,
                "policy_count": manifest["policies"],
                "server": info["server"],
                "reference": info["config"],
                "bank": files(
                    bank,
                    [
                        "bank.bin",
                        "features.bin",
                        "labels.bin",
                        "scores.bin",
                        "events.bin",
                        "groups.bin",
                        "level-features.bin",
                        "level-ranks.bin",
                    ],
                ),
                "trial": files(
                    trial,
                    [
                        "policies.tsv",
                        "ranks.bin",
                        "bytes.bin",
                        "packets.bin",
                        "kept.bin",
                    ],
                ),
                "model_sha256": historical_model(
                    artifact_root / "models" / (dataset + "-" + info["model_origin"])
                ),
            }
            assert result[key]["bank"]["scores.bin"] == manifest["input_scores_sha256"]
            assert result[key]["bank"]["bank.bin"] == manifest["bank_sha256"]
    return result


def prepared(root):
    return {
        name: {
            "counts": json.loads((root / name / "data.json").read_text()),
            "files": files(
                root / name, ["offsets.npy", "time.npy", "item.npy", "user.npy"]
            ),
        }
        for name in ["otto-train", "otto-test", "adressa-train", "adressa-all"]
    }


def supplementary_trial(folder):
    data = json.loads((folder / "manifest.json").read_text())
    record = {
        "model_origin": data["model_origin"],
        "issued": data["issued"],
        "sample": data["sample"],
        "fresh_predictions": data["fresh_predictions"],
        "query": data["query_sha256"],
        "bank": data["bank_sha256"],
        "scores": data["input_scores_sha256"],
        "outputs": files(folder, ["policies.tsv", "ranks.bin", "bytes.bin"]),
        "physical": data["physical_replay"],
    }
    if data["physical_replay"]:
        record["packet_stream"] = digest(folder / "packets.bin")
    return record


def selection_evidence(repo):
    study = repo / "agents/successor-row-value"
    root = repo / "artifacts/successor-row-value"
    names = [
        ds + "-" + g + ".csv"
        for ds in ["otto", "adressa"]
        for g in ["sweep", "layers", "baselines", "refine"]
    ]
    names += [ds + "-sweep.csv" for ds in ["yoochoose", "retailrocket", "globo"]]
    return {
        "reference_contests": {
            key: files(root / key, ["configs.tsv", "direct.tsv", "shared.tsv"])
            for key in ["ref-selection", "news-ref-selection"]
        },
        "development_grids": files(root / "summaries", names),
        "frozen_choices": files(study, PRIMARY_CONFIGS),
        "nominated_calibration": files(
            study / "results", ["otto-calibration.csv", "adressa-calibration.csv"]
        ),
    }


def compare_release(root, info):
    outputs = root / "agents/successor-row-value/results"
    regenerated = json.loads((outputs / "provenance.json").read_text())
    for field in [
        "raw_archives",
        "data",
        "phase_i_inputs",
        "study_code",
        "frozen_files",
        "primary",
        "primary_analysis",
    ]:
        assert info[field] == regenerated[field], field
    expected = {
        name: values
        for name, values in info["supplementary_runs_present"].items()
        if values["physical"]
    }
    actual = {
        name: values
        for name, values in regenerated["supplementary_runs_present"].items()
        if values["physical"]
    }
    assert expected.keys() == actual.keys(), expected.keys() ^ actual.keys()
    for name, value in expected.items():
        assert value == actual[name], name
    # The two primary calibration summaries belong to the optional development search.
    frozen_selection = {"otto-calibration.csv", "adressa-calibration.csv"}
    names = sorted(
        p.name
        for p in (HERE / "results").iterdir()
        if p.suffix in {".csv", ".pdf", ".png"} and p.name not in frozen_selection
    )
    for name in names:
        assert digest(HERE / "results" / name) == digest(outputs / name), name
    return {
        "revision": revision(root),
        "reproduction_recipe": regenerated["run"],
        "matching_physical_supplementary_runs": len(expected),
        "matching_result_tables_and_figures": names,
    }


def run(
    clean=None,
    clean_packet_revision=None,
    check_selection=False,
    check_disjoint=False,
    release=None,
):
    outputs = HERE / "results"
    core = primary(ART)
    inputs = prepared(ART)
    final_names = [
        ds + "-" + n + ".csv" for ds in ["otto", "adressa"] for n in PRIMARY_OUTPUTS
    ]
    raw = {name: files(ART.parent / name / "raw", names) for name, names in RAW.items()}
    supplement = {}
    for manifest in sorted((ART / "trials").glob("*/*/manifest.json")):
        folder = manifest.parent
        tag = folder.parent.name
        if tag not in ("test", "sweep", "layers", "baselines", "refine"):
            supplement[tag + "/" + folder.name] = supplementary_trial(folder)
    code = sorted(
        p for p in HERE.iterdir() if p.suffix in {".py", ".hpp", ".cpp", ".sh"}
    )
    previous = [
        "cloud.hpp",
        "packet.hpp",
        "factor.hpp",
        "frozen.py",
        "run.py",
        "snapshots.py",
        "prepare.py",
        "choices.csv",
    ]
    info = {
        "primary_freeze": revision(HERE, FREEZE),
        "disjoint_freeze": revision(HERE, CONTEXT_FREEZE),
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "compiler": subprocess.check_output(
                ["g++", "-dumpfullversion"], text=True
            ).strip(),
        },
        "run": "bash agents/successor-row-value/reproduce.sh all",
        "study_code": {p.name: digest(p) for p in code},
        "phase_i_inputs": files(OLD, previous),
        "raw_archives": raw,
        "data": inputs,
        "frozen_files": {p.name: digest(p) for p in sorted(HERE.glob("*.json"))},
        "primary": core,
        "primary_analysis": files(outputs, final_names),
        "supplementary_runs_present": supplement,
    }
    outputs.mkdir(exist_ok=True)
    (outputs / "provenance.json").write_text(json.dumps(info, indent=2) + "\n")
    if not clean:
        return
    clean = Path(clean).resolve()
    second_art = clean / "artifacts/successor-row-value"
    second_study = clean / "agents/successor-row-value"
    for key, value in primary(second_art).items():
        for field in value:
            assert core[key][field] == value[field], (key, field)
    assert inputs == prepared(second_art)
    assert raw == {
        name: files(clean / "artifacts" / name / "raw", names)
        for name, names in RAW.items()
    }
    assert files(HERE, PRIMARY_CONFIGS) == files(second_study, PRIMARY_CONFIGS)
    assert info["primary_analysis"] == files(second_study / "results", final_names)
    audit = {
        "clean_analysis_revision": revision(clean),
        "verified_external_blocks": len(core),
        "policy_block_comparisons": sum(v["policy_count"] for v in core.values()),
        "sample_refreshes": sum(v["sample"] for v in core.values()),
        "sample_fresh_targets": sum(v["fresh_predictions"] for v in core.values()),
        "verified": [
            "six input archives and four prepared external array sets",
            "chronological snapshot graphs and historical count arrays",
            "queries, reconstructed candidate row banks, features and signed labels",
            "refresh-time scores, standalone packet streams, event ranks, byte counts, retained rows and frozen choices",
        ],
        "matching_analysis_tables": final_names,
    }
    if clean_packet_revision:
        audit["clean_primary_packet_revision"] = revision(clean, clean_packet_revision)
    if check_selection:
        selected = selection_evidence(HERE.parents[1])
        assert selected == selection_evidence(clean)
        audit["independently_regenerated_selection"] = selected
    if check_disjoint:
        early = {}
        for date in EARLY_OTTO:
            for method in ["source", "context"]:
                key = f"disjoint-test-{method}/otto-{date}"
                independent = supplementary_trial(second_art / "trials" / key)
                assert independent == supplement[key], key
                early[key] = independent["packet_stream"]
        audit["disjoint_confirmed_packet_streams"] = early
    if release:
        audit["full_runner_comparison"] = compare_release(Path(release).resolve(), info)
    (outputs / "clean-audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    print(
        f"Verified {len(core)} blocks, {audit['policy_block_comparisons']} policy–block comparisons, "
        f"{len(final_names)} analysis tables. Selection={check_selection}, disjoint={check_disjoint}."
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--clean", type=Path)
    p.add_argument(
        "--clean-packet-revision",
        help="Revision actually used when generating the other checkout's primary packets",
    )
    p.add_argument(
        "--check-selection",
        action="store_true",
        help="Also compare regenerated reference contests and selection grids",
    )
    p.add_argument(
        "--check-disjoint",
        action="store_true",
        help="Also compare earlier-period test packet streams and ranks",
    )
    p.add_argument(
        "--release",
        type=Path,
        help="With --clean, also compare a full default run from this checkout",
    )
    args = p.parse_args()
    if args.release and not args.clean:
        p.error("--release requires --clean")
    run(
        args.clean,
        args.clean_packet_revision,
        args.check_selection,
        args.check_disjoint,
        args.release,
    )
