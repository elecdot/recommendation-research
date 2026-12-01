"""Compile the packet replay and run a specified grid on fixed chronological blocks."""
import argparse
import csv
from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from prepare import ART
from snapshots import WINDOWS, folder

HERE = Path(__file__).resolve().parent
KINDS = ["ids", "local", "branch", "embedding", "dictionary", "conditional_embedding", "flat_expanded", "age_lists"]


@dataclass(frozen=True)
class Layout:
    kind: str
    budget: int
    base: int = 0
    depth: int = 0
    promote: int = 0
    repeat: bool = False
    shuffle: bool = False
    shared: bool = False
    cloud: bool = False
    history_open: bool = False
    exclude: bool = False
    pruning: int = 0
    control: int = 0

    @property
    def name(self):
        label = "cloud" if self.cloud else self.kind
        switches = "".join(s for enabled, s in [(self.repeat, "r"), (self.shuffle, "x"), (self.shared, "s"),
                                                 (self.history_open, "h"), (self.exclude, "e")] if enabled)
        suffix = f"p{self.pruning}" if self.pruning else ""
        intervention = f"z{self.control}" if self.control else ""
        return f"{label}-{self.budget}-{self.base}-{self.depth}-{self.promote}{switches}{suffix}{intervention}"

    def native(self):
        fields = [KINDS.index(self.kind), self.budget, self.base, self.depth, self.promote,
                  self.repeat, self.shuffle, self.shared, self.cloud, self.history_open, self.exclude, self.pruning, self.control]
        return self.name + " " + " ".join(str(int(x)) for x in fields)


def grid():
    rows = []
    for b in [256, 512, 1024, 2048]:
        rows.extend([Layout("ids", b), Layout("ids", b, repeat=True)])
        for family in ["local", "branch", "dictionary"]:
            for fraction in [25, 50, 75]:
                for depth in [3, 8]:
                    for repeat in [False, True]:
                        rows.append(Layout(family, b, fraction, depth, depth, repeat))
        for depth in [4, 8, 16]:
            for fraction in [0, 50]:
                for repeat in [False, True]:
                    rows.append(Layout("embedding", b, fraction, depth, 5, repeat))
    rows.append(Layout("ids", 256, cloud=True))
    return rows


def compile_replay():
    path = ART / "replay"
    sources = [HERE / name for name in ("replay.cpp","cloud.hpp","packet.hpp","factor.hpp","category.hpp","precision.hpp")]
    if not path.exists() or max(p.stat().st_mtime for p in sources) > path.stat().st_mtime:
        # Atomic replacement also permits independent runs to begin together.
        with tempfile.TemporaryDirectory(dir=ART) as tmp:
            binary = Path(tmp) / "replay"
            subprocess.run(["g++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-pedantic",
                            str(sources[0]), "-o", str(binary)], check=True)
            binary.replace(path)
    return path


def replay(dataset, origin, configs, label, limit, server, asset=0, prefix=1,
           snapshot_dir=None, queries_path=None):
    src = folder(dataset, origin) if snapshot_dir is None else snapshot_dir
    output = ART / "runs" / label / f"{dataset}-{origin}"
    output.mkdir(parents=True, exist_ok=True)
    with np.load(src / "queries.npz" if queries_path is None else queries_path) as q:
        pick = np.flatnonzero(q["length"] > prefix)
        if limit and len(pick) > limit:
            pick = np.sort(np.random.default_rng(20261201).choice(pick, limit, replace=False))
        query = np.column_stack([q[key][pick] for key in ["session", "user", "length", "item", "time"]])
    query.astype("<u8").tofile(output / "queries.bin")
    (output / "configs.tsv").write_text("\n".join(c.native() for c in configs)+"\n")
    exe = compile_replay()
    native = output / "outcome.bin"
    subprocess.run([str(exe), str(src), str(output / "queries.bin"), str(output / "configs.tsv"),
                    str(native), server, str(asset),str(prefix)], check=True)
    y = np.memmap(native, np.uint8, mode="r", shape=(len(configs), len(query), 5, 4))
    times = np.arange(1, 6)
    valid = (times[None, :] < query[:, 2, None]) & (times>=prefix)
    groups = {"all": valid, "fresh": valid & (times>prefix), "immediate": valid & (times==prefix)}
    stats = list(csv.DictReader(Path(str(native)+".tsv").open(), delimiter="\t"))
    records = []
    for i, c in enumerate(configs):
        assert c.name == stats[i]["name"]
        record = {**asdict(c), "name": c.name, "dataset": dataset, "origin": origin,
                  **{k:int(v) for k,v in stats[i].items() if k != "name"}}
        for group, mask in groups.items():
            ranks, covered, active, link = y[i][mask].T
            hits = ranks > 0
            record.update({group+"_n":len(ranks), group+"_hit":int(hits.sum()),
                           group+"_dcg":float((1/np.log2(1+ranks[hits].astype(float))).sum()),
                           group+"_covered":int(covered.sum()), group+"_active":int(active.sum()),
                           group+"_relation":int(link.sum())})
        records.append(record)
    with (output / "summary.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    manifest = dict(dataset=dataset, origin=origin, configurations=len(configs), sessions=len(query),
                    seed=20261201, limit=limit, server=server, asset_bytes=asset, prefix=prefix,outcome_fields=4,
                    query_sha256=hashlib.sha256(query.astype("<u8").tobytes()).hexdigest())
    manifest["git_commit"]=subprocess.check_output(["git","rev-parse","HEAD"],cwd=HERE,text=True).strip()
    manifest["source_sha256"]={n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in
                               ["prepare.py","snapshots.py","replay.cpp","cloud.hpp","packet.hpp","factor.hpp","category.hpp","run.py"]}
    manifest["snapshot"]=json.loads((src/"model.json").read_text())
    manifest["archive_sha256"]=json.loads((ART/dataset/"prepared.json").read_text())["archive_sha256"]
    (output / "run.json").write_text(json.dumps(manifest, indent=2)+"\n")
    print(json.dumps(manifest), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=WINDOWS)
    p.add_argument("split", choices=["dev","confirm"])
    p.add_argument("--tag", required=True)
    p.add_argument("--configs", type=Path, help="JSON object of layouts keyed by dataset")
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--server", choices=["shared","direct","future","knn"], default="shared")
    p.add_argument("--asset", type=int, default=0)
    p.add_argument("--prefix", type=int, choices=[1,2], default=1)
    args = p.parse_args()
    if args.configs:
        cfg = [Layout(**row) for row in json.loads(args.configs.read_text())[args.dataset]]
    else:
        cfg = grid()
    if len({c.name for c in cfg}) != len(cfg):
        raise ValueError("duplicate layout")
    for date in WINDOWS[args.dataset][3 if args.split == "dev" else 4]:
        replay(args.dataset, date, cfg, args.tag, args.limit, args.server, args.asset,args.prefix)
