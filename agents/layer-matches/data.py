"""Prepare the pinned implicit-feedback splits and a separate validation graph."""

import argparse
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from scipy import sparse


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ART = Path(os.environ.get("LAYER_MATCHES_ARTIFACTS", ROOT / "artifacts/layer-matches/study"))
FROZEN = Path(os.environ.get("LAYER_MATCHES_FREEZE_DIR", HERE / "frozen"))
UPSTREAM = ROOT / "third_party/LightGCN-PyTorch"
REV = (ROOT / "environments/lightgcn/upstream.rev").read_text().strip()
CORPORA = ("lastfm", "gowalla", "yelp2018", "amazon-book")
SEEDS = (2020, 2027, 2034)


def model_dir(name, depth, seed, dim=64):
    return ART / name / f"L{depth}-d{dim}-s{seed}"


def check_frozen(path):
    if FROZEN.resolve()==(HERE/"frozen").resolve():
        rel=path.relative_to(ROOT).as_posix()
        ready=subprocess.check_output(["git","-C",ROOT,"show",f"HEAD:{rel}"])
        if path.read_bytes()!=ready:raise ValueError(f"Uncommitted nomination: {rel}")
    else:
        seal=json.loads((ART/"replication-seal.json").read_text())
        if sha256(path.read_bytes()).hexdigest()!=seal["files"].get(path.name):
            raise ValueError(f"Nomination changed after independent registration: {path.name}")


def manifest_text(record):
    """Keep one independently inspectable candidate or method per line."""
    def compact(value):
        return json.dumps(value,sort_keys=True,ensure_ascii=False,separators=(", ",": "))
    fields=[]
    for key,value in sorted(record.items()):
        if key=="all_candidates":
            content="[\n"+",\n".join("    "+compact(row) for row in value)+"\n  ]"
        elif key in ("methods","choices","primary","inputs") and isinstance(value,dict):
            content="{\n"+",\n".join("    "+compact(k)+": "+compact(v) for k,v in sorted(value.items()))+"\n  }"
        else:
            content=compact(value)
        fields.append("  "+compact(key)+": "+content)
    return "{\n"+",\n".join(fields)+"\n}\n"


def raw(name, file):
    return subprocess.check_output(["git", "-C", UPSTREAM, "show", f"{REV}:data/{name}/{file}"])


def coordinates(blob, lastfm):
    if lastfm:
        return (np.loadtxt(io.BytesIO(blob), usecols=(0, 1), dtype=np.int32) - 1).T
    users, items = [], []
    for line in blob.splitlines():
        fields = list(map(int, line.split()))
        users.extend([fields[0]] * (len(fields) - 1))
        items.extend(fields[1:])
    return np.asarray(users, dtype=np.int32), np.asarray(items, dtype=np.int32)


def binary_matrix(users, items, shape):
    matrix = sparse.csr_matrix((np.ones(len(items), dtype=np.float32), (users, items)), shape=shape)
    matrix.data.fill(1)
    matrix.sort_indices()
    return matrix


def prepare(name):
    out = ART / name
    out.mkdir(parents=True, exist_ok=True)
    files = ("data1.txt", "test1.txt") if name == "lastfm" else ("train.txt", "test.txt")
    train_blob, test_blob = [raw(name, file) for file in files]
    (u, i), (v, j) = [coordinates(blob, name == "lastfm") for blob in (train_blob, test_blob)]
    shape = (max(u.max(), v.max()).item() + 1, max(i.max(), j.max()).item() + 1)
    if name == "lastfm":
        shape = (1892, 4489)
    released = binary_matrix(u, i, shape)
    test = binary_matrix(v, j, shape)
    assert released.multiply(test).nnz == 0
    rng = np.random.default_rng(42017)
    held = np.zeros(released.nnz, dtype=bool)
    for start, stop in zip(released.indptr[:-1], released.indptr[1:]):
        degree = int(stop - start)
        if degree >= 2:
            count = min(degree - 1, max(1, round(degree * 0.12)))
            held[start + rng.choice(degree, count, replace=False)] = True
    rows, cols = released.nonzero()
    fit = binary_matrix(rows[~held], cols[~held], shape)
    val = binary_matrix(rows[held], cols[held], shape)
    assert fit.nnz + val.nnz == released.nnz and fit.multiply(val).nnz == 0
    # Disjoint user roles for stopping, calibration, model choice, and confirmation.
    order = np.random.default_rng(18013).permutation(shape[0])
    roles = np.empty(shape[0], dtype=np.int8)
    roles[order] = np.arange(shape[0]) % 10
    for label, matrix in (("fit", fit), ("val", val), ("test", test)):
        sparse.save_npz(out / f"{label}.npz", matrix)
    np.save(out / "roles.npy", roles)
    info = dict(dataset=name, shape=list(shape), fit=fit.nnz, val=val.nnz, test=test.nnz,
                revision=REV, files={file: sha256(blob).hexdigest() for file, blob in
                                     zip(files, (train_blob, test_blob))})
    (out / "data.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info), flush=True)


def normalized(fit):
    users = np.maximum(np.asarray(fit.sum(axis=1)).ravel(), 1) ** -0.5
    items = np.maximum(np.asarray(fit.sum(axis=0)).ravel(), 1) ** -0.5
    return fit.multiply(users[:, None]).multiply(items).tocsr()


def role_users(name, part, labels, cap):
    groups = {"stop": (0,), "cal": (1, 2), "select": (3, 4), "test": (5, 6, 7, 8, 9)}
    roles = np.load(ART / name / "roles.npy")
    counts=labels.getnnz(axis=1)
    totals=ART/name/("test-counts.npy" if part=="test" else "val-counts.npy")
    if part!="stop" and totals.exists(): counts=np.load(totals)
    ids = np.flatnonzero(np.isin(roles, groups[part]) & (counts > 0))
    np.random.default_rng(713).shuffle(ids)
    return ids[:cap].astype(np.int32)


def labels_at(matrix, users, candidates):
    result = np.empty(candidates.shape, dtype=bool)
    for row, user in enumerate(users):
        start, end = matrix.indptr[user:user + 2]
        result[row] = np.isin(candidates[row], matrix.indices[start:end], assume_unique=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="+", choices=CORPORA)
    for dataset in parser.parse_args().datasets:
        prepare(dataset)
