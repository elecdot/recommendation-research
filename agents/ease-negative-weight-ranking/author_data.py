"""Use the AbsEASE authors' BeerAdvocate and Yelp user assignments and input ratios."""

import argparse
import csv
import json
from collections import defaultdict
from hashlib import file_digest

import numpy as np
from data import ART, yelp
from scipy import sparse

ARCHIVES = {
    "beer": "37c9b7fb9e9690856ae5d3d2d134518e1bf0197b98ebc0f1a8f9205cf5de8894",
    "yelp": "071dd2dcc49a0502484e84108c072d76b2c16969f9bc7101c1d9cda0e515ef86",
}


def prepare(name):
    path = ART / f"{name}-author.csv"
    with path.open("rb") as f:
        assert file_digest(f, "sha256").hexdigest() == ARCHIVES[name]
    # Dict insertion order preserves the source order within each user's profile.
    profiles = {k: defaultdict(dict) for k in ("train", "val", "test")}
    items = set()
    duplicates = 0
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            item, value = int(row["item_id"]), int(float(row["rating"]))
            time = int(float(row["timestamp"])) if name == "beer" else 0
            profile = profiles[row["split"]][row["user_session_id"]]
            if item in profile:
                duplicates += 1
            if item not in profile or time >= profile[item][0]:
                profile[item] = (time, value)
            items.add(item)
    assert not (
        profiles["train"].keys() & profiles["val"].keys()
        or profiles["train"].keys() & profiles["test"].keys()
        or profiles["val"].keys() & profiles["test"].keys()
    )
    ids = np.asarray(sorted(items))
    columns = np.random.default_rng(130319).permutation(len(ids))
    lookup = {item: i for i, item in enumerate(ids[columns])}
    folder = ART / name
    folder.mkdir(parents=True, exist_ok=True)
    np.save(folder / "item-ids.npy", ids[columns])
    stats = {
        "source": name,
        "items": len(ids),
        "sha256": ARCHIVES[name],
        "repeated_user_item_rows": duplicates,
        "fit_users": len(profiles["train"]),
    }
    raw_train = profiles["train"]
    train_ids = list(raw_train)
    if name == "yelp":
        train_ids.sort(key=lambda k: int(k.split("_")[0]))
    indptr, indices = [0], []
    for user in train_ids:
        for item, (_, value) in raw_train[user].items():
            assert value == 1
            indices.append(lookup[item])
        indptr.append(len(indices))
    train = sparse.csr_matrix(
        (np.ones(len(indices), np.float32), indices, indptr), shape=(len(train_ids), len(ids))
    )
    train.sort_indices()
    if name == "yelp":
        raw, _, fit, val, test = yelp()
        assert (raw[fit][:, columns] != train).nnz == 0
        for tag, group in [("val", val), ("test", test)]:
            assert {f"{u}_1" for u in group} == profiles[tag].keys()
    sparse.save_npz(folder / "fit-full.npz", train)
    stats["full"] = {
        "profiles": train.shape[0],
        "events": train.nnz,
        "warm_items": int(np.count_nonzero(train.getnnz(axis=0))),
    }
    rng = np.random.RandomState(12345)
    for fold in ("val", "test"):
        rows = profiles[fold]
        users = list(rows)
        if name == "yelp":
            user_ids = np.asarray([int(k.split("_")[0]) for k in users])
        else:
            user_ids = np.asarray(users)
        np.save(folder / f"{fold}-ids.npy", user_ids)
        coordinates = defaultdict(lambda: ([], []))
        for u, user in enumerate(users):
            for sign, inputs, outputs in [(1, "history", "target"), (-1, "known-dislike", "dislike")]:
                sequence = np.asarray([lookup[i] for i, (_, s) in rows[user].items() if s == sign])
                mask = np.zeros(len(sequence), dtype=bool)
                mask[rng.choice(len(sequence), round(0.8 * len(sequence)), False)] = True
                for kind, part in ((inputs, sequence[~mask]), (outputs, sequence[mask])):
                    rr, cc = coordinates[kind]
                    rr.extend([u] * len(part))
                    cc.extend(part.tolist())
        stats[f"{fold}_users"] = len(users)
        for kind, (r, c) in coordinates.items():
            mat = sparse.csr_matrix((np.ones(len(r), np.float32), (r, c)), shape=(len(users), len(ids)))
            sparse.save_npz(folder / f"{fold}-{kind}.npz", mat)
            stats[f"{fold}_{kind}"] = mat.nnz
    (folder / "split.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", nargs="+", choices=ARCHIVES)
    for name in p.parse_args().dataset:
        prepare(name)
