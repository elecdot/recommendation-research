"""Price source-row selection policies and retain paired per-event outcomes."""

import argparse
from dataclasses import dataclass
import json
import subprocess
import numpy as np
from data import ART, digest
from learn import SCORES
from models import old_origins
from study import bank_path, binary


@dataclass(frozen=True)
class Policy:
    method: str
    mode: str
    scope: int = 0
    cap: int = 1004
    rule: float = 0.0
    per_byte: int = 1

    @property
    def name(self):
        return f"{self.method}:{self.mode}:{self.scope}:{self.cap}:{self.rule:g}:{self.per_byte}"

    def line(self):
        index = (
            int(self.rule)
            if self.mode == "small"
            else (SCORES.index(self.method) if self.method in SCORES else 0)
        )
        if self.method == "pairmass":
            index = SCORES.index("pop")
        return f"{self.name} {self.mode} {index} {self.scope} {self.cap} {self.rule} {self.per_byte}"


def parse(name):
    method, mode, scope, cap, rule, per = name.split(":")
    return Policy(method, mode, int(scope), int(cap), float(rule), int(per))


def grid():
    rows = [
        Policy("legacy", "reference"),
        Policy("canonical", "exact"),
        Policy("history", "empty"),
    ]
    rows.extend(Policy("old-grid", "small", rule=i) for i in range(8))
    for name in [
        "rank",
        "pop",
        "reach",
        "turnover",
        "impact",
        "plug",
        "source",
        "learn",
        "transfer",
        "residual",
        "placebo",
        "safe",
    ]:
        for scope in (0, 1):
            for per in [0, 1] if name in ("reach", "plug", "residual") else [1]:
                for cap in (96, 160, 256, 384, 512, 640, 768, 896, 1004):
                    rows.append(Policy(name, "cap", scope, cap, per_byte=per))
                for mass in (0.5, 0.75, 0.9, 0.95, 0.98, 0.995, 1.0):
                    rows.append(Policy(name, "mass", scope, rule=mass, per_byte=per))
                if name in (
                    "reach",
                    "turnover",
                    "plug",
                    "residual",
                    "learn",
                    "safe",
                    "source",
                ):
                    for risk in (0.0005, 0.002, 0.005, 0.015, 0.04, 0.12, 0.35):
                        rows.append(
                            Policy(name, "risk", scope, rule=risk, per_byte=per)
                        )
    return rows


def layer_grid():
    rows = [Policy("legacy", "reference"), Policy("canonical", "exact")]
    for method in ["reach", "pairmass", "turnover", "plug", "safe"]:
        for scope in (0, 1):
            for cap in [160, 256, 384, 512, 640, 768, 896, 1004]:
                rows.append(Policy(method, "layer-cap", scope, cap))
            for mass in [0.5, 0.8, 0.9, 0.95, 0.98, 0.995, 1.0]:
                rows.append(Policy(method, "layer-mass", scope, rule=mass))
            for risk in [0.0005, 0.002, 0.005, 0.015, 0.04, 0.12, 0.35]:
                rows.append(Policy(method, "layer-risk", scope, rule=risk))
    return rows


def baseline_grid():
    rows = [Policy("legacy", "reference"), Policy("canonical", "exact")]
    for cap in [80, 140, 220, 340, 500, 740, 1004]:
        for prefix in range(9):
            for pruning in [0, 1, 2]:
                rows.append(Policy("prior-prune", "legacyalt", prefix, cap, pruning))
    for method in ["reach", "turnover", "plug"]:
        for threshold in [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.5]:
            rows.append(Policy(method, "gate", rule=threshold))
    return rows


def evaluate(
    ds, date, policies, tag, verify=False, bank_override=None, matched_caps=None
):
    b = bank_path(ds, date) if bank_override is None else bank_override
    out = ART / "trials" / tag / f"{ds}-{date}"
    out.mkdir(parents=True, exist_ok=True)
    if matched_caps is not None:
        if not verify:
            raise ValueError("paired cap comparison requires physical replay")
        np.asarray(matched_caps, dtype="<u2").tofile(out / "paired-cap.bin")
    (out / "policies.tsv").write_text("\n".join(p.line() for p in policies) + "\n")
    q = ART / "queries" / f"{ds}-{date}.bin"
    if (
        any(p.mode.startswith("layer-") for p in policies)
        and not (b / "level-ranks.bin").exists()
    ):
        from models import directory
        from data import PREVIOUS

        info = json.loads((b / "info.json").read_text())
        origin = info["model_origin"]
        aux = directory(ds, origin)
        model = (
            aux
            if ds in ("otto", "adressa")
            else PREVIOUS / "snapshots" / f"{ds}-{origin}"
        )
        subprocess.run([binary("levels"), model, aux, q, b, info["server"]], check=True)
    extra = []
    if any(p.mode == "legacyalt" for p in policies):
        from models import directory
        from data import PREVIOUS

        info = json.loads((b / "info.json").read_text())
        origin = info["model_origin"]
        model = (
            directory(ds, origin)
            if ds in ("otto", "adressa")
            else PREVIOUS / "snapshots" / f"{ds}-{origin}"
        )
        extra = [model, b / "ref.tsv", info["server"]]
    subprocess.run(
        [
            binary("pack"),
            b,
            q,
            b / "scores.bin",
            str(len(SCORES)),
            out / "policies.tsv",
            out,
            "2" if matched_caps is not None else str(int(verify)),
            *extra,
        ],
        check=True,
    )
    info = json.loads((b / "info.json").read_text())
    info.update(
        tag=tag,
        policies=len(policies),
        physical_replay=verify,
        input_scores_sha256=digest(b / "scores.bin"),
        out_sha256={
            n: digest(out / n)
            for n in ["ranks.bin", "bytes.bin", "kept.bin", "policies.tsv"]
        },
    )
    (out / "manifest.json").write_text(json.dumps(info, indent=2) + "\n")
    print(ds, date, tag, len(policies), info["sample"], flush=True)


class Trial:
    def __init__(self, ds, date, tag):
        self.dir = ART / "trials" / tag / f"{ds}-{date}"
        self.man = json.loads((self.dir / "manifest.json").read_text())
        self.names = [
            r.split()[0] for r in (self.dir / "policies.tsv").read_text().splitlines()
        ]
        self.index = {n: i for i, n in enumerate(self.names)}
        self.q = np.memmap(
            ART / "queries" / f"{ds}-{date}.bin", dtype="<u8", mode="r"
        ).reshape(-1, 15)
        b = bank_path(ds, date)
        self.a = np.memmap(b / "anchors.bin", dtype="<u4", mode="r").reshape(-1, 4)
        self.groups = np.memmap(b / "groups.bin", dtype="<u4", mode="r")
        self.events = np.memmap(b / "events.bin", dtype="<u4", mode="r").reshape(
            len(self.q), 5, 4
        )
        self.ranks = np.memmap(self.dir / "ranks.bin", dtype="u1", mode="r").reshape(
            len(self.names), len(self.q), 5
        )
        self.bytes = np.memmap(self.dir / "bytes.bin", dtype="<u2", mode="r").reshape(
            len(self.names), len(self.a)
        )
        self.mask = (np.arange(1, 6) < self.q[:, 2, None]) & (np.arange(5) > 0)
        self.weight = self.man["issued"] / len(self.q)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    p.add_argument("dates", nargs="*")
    p.add_argument("--layers", action="store_true")
    p.add_argument("--baselines", action="store_true")
    args = p.parse_args()
    for date in args.dates or old_origins(args.ds)[-3:]:
        policies, tag = (
            (baseline_grid(), "baselines")
            if args.baselines
            else ((layer_grid(), "layers") if args.layers else (grid(), "sweep"))
        )
        evaluate(args.ds, date, policies, tag)
