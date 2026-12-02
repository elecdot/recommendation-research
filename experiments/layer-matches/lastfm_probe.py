"""Compare two cross-layer matches on a frozen, local LastFM checkpoint."""

import argparse
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
import torch


UPSTREAM = Path(__file__).resolve().parents[2] / "third_party" / "LightGCN-PyTorch"
K = 10


def interactions(path, shape):
    pairs = np.loadtxt(path, usecols=(0, 1), dtype=int) - 1
    return csr_matrix((np.ones(len(pairs)), pairs.T), shape=shape)


def encode(values):
    scales = np.mean(np.abs(values), axis=1).astype(np.float32)
    return np.packbits(values >= 0, axis=1), scales


def signs(packed):
    return 2 * np.unpackbits(packed, axis=1).astype(np.float64) - 1


def binary_dot(left, right):
    left_bits, left_scale = left
    right_bits, right_scale = right
    return (signs(left_bits) @ signs(right_bits).T) * left_scale[:, None] * right_scale


def decode(plane):
    bits, scale = plane
    return signs(bits) * scale[:, None]


def encode_sum(layers):
    fused = (layers[0] + layers[1]) / 2
    first = encode(fused)
    return first, encode(fused - decode(first))


def readouts(user, item, dot):
    diagonal = dot(user[0], item[0]) + dot(user[1], item[1])
    history_items = dot(user[1], item[0])
    candidate_users = dot(user[0], item[1])
    return {
        "diagonal": diagonal,
        "add_10": diagonal + history_items,
        "add_01": diagonal + candidate_users,
        "all_four": diagonal + history_items + candidate_users,
    }


def top_items(scores, seen):
    # Input columns are in ascending artist ID order, retained on score ties.
    return np.argsort(-np.where(seen, -np.inf, scores), axis=1, kind="stable")[:, :K]


def evaluate(top, truth):
    hits = np.take_along_axis(truth, top, axis=1)
    found = np.zeros_like(truth)
    np.put_along_axis(found, top, hits, axis=1)
    positives = truth.sum(axis=1)
    discounts = 1 / np.log2(np.arange(2, K + 2))
    ideal = np.cumsum(discounts)[np.minimum(positives, K) - 1]
    return found, np.mean(hits.sum(axis=1) / positives), np.mean((hits @ discounts) / ideal)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("--data-dir", type=Path, default=UPSTREAM / "data/lastfm")
    args = parser.parse_args()
    weights = torch.load(args.checkpoint, map_location="cpu", weights_only=True)
    user0 = weights["embedding_user.weight"].numpy().astype(np.float64)
    item0 = weights["embedding_item.weight"].numpy().astype(np.float64)
    assert user0.shape[1] == item0.shape[1] == 64
    shape = (len(user0), len(item0))
    train = interactions(args.data_dir / "data1.txt", shape)
    test = interactions(args.data_dir / "test1.txt", shape)
    user_degree = np.asarray(train.sum(axis=1)).ravel().clip(min=1)
    item_degree = np.asarray(train.sum(axis=0)).ravel().clip(min=1)
    adjacency = train.multiply(user_degree[:, None] ** -0.5).multiply(item_degree**-0.5).tocsr()
    users = np.flatnonzero((test.getnnz(axis=1) > 0) & (np.arange(shape[0]) % 5 == 0))
    seen = train[users].toarray() > 0
    truth = test[users].toarray() > 0
    assert not np.any(seen & truth)
    user_layers = (user0[users], adjacency[users] @ item0)
    item_layers = (item0, adjacency.T @ user0)
    fused = (user_layers[0] + user_layers[1]) @ (item_layers[0] + item_layers[1]).T
    teacher_top = np.zeros_like(truth)
    np.put_along_axis(teacher_top, top_items(fused, seen), True, axis=1)
    print(f"users={len(users)}, catalog={shape[1]}, held_out_pairs={truth.sum()}")
    print("representation,readout,recall_at_10,ndcg_at_10,hits,gained_vs_diagonal,lost_vs_diagonal,teacher_overlap")
    for representation in ("float", "binary"):
        if representation == "float":
            scores = readouts(user_layers, item_layers, lambda u, i: u @ i.T)
            np.testing.assert_allclose(scores["all_four"], fused, rtol=1e-9, atol=1e-10)
        else:
            user_codes = [encode(u) for u in user_layers]
            item_codes = [encode(i) for i in item_layers]
            scores = readouts(user_codes, item_codes, binary_dot)
            fused_user = encode_sum(user_layers)
            fused_item = encode_sum(item_layers)
            scores["fused_two_codes"] = sum(binary_dot(u, i) for u in fused_user for i in fused_item)
            # Change only the extra history-item match, keeping the binary diagonal fixed.
            scores["add_10_float_user"] = scores["diagonal"] + user_layers[1] @ decode(item_codes[0]).T
            scores["add_10_float_item"] = scores["diagonal"] + decode(user_codes[1]) @ item_layers[0].T
            scores["add_10_float_both"] = scores["diagonal"] + user_layers[1] @ item_layers[0].T
        diagonal, _, _ = evaluate(top_items(scores["diagonal"], seen), truth)
        for name, values in scores.items():
            top = top_items(values, seen)
            found, recall, ndcg = evaluate(top, truth)
            gained = np.count_nonzero(found & ~diagonal)
            lost = np.count_nonzero(diagonal & ~found)
            overlap = np.take_along_axis(teacher_top, top, axis=1).mean()
            print(f"{representation},{name},{recall:.6f},{ndcg:.6f},{found.sum()},{gained},{lost},{overlap:.6f}")


if __name__ == "__main__":
    main()
