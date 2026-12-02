"""Check the scoring identities, sparse gradient, packed payloads and tie policy."""

import numpy as np
from scipy import sparse
import torch

from codec import BY_RATE, HEADER, Table, packet, score_packet
from data import labels_at
from retrieval import top_ids
from train import Triples, layers, numpy_layers, torch_graph


def main():
    rng = np.random.default_rng(91)
    fit = sparse.csr_matrix([[1, 0, 1, 0], [0, 1, 0, 1], [1, 1, 0, 0]], dtype=np.float32)
    graph = torch_graph(fit, "cpu")
    base = torch.tensor(rng.normal(size=(7, 64)).astype(np.float32), requires_grad=True)
    field = torch.tensor(rng.normal(size=base.shape).astype(np.float32))
    states = layers(base, graph, 3)
    loss = ((sum(states) / 4) * field).sum()
    loss.backward()
    dense, value = graph.to_dense(), base.detach().clone().requires_grad_()
    ref = (value + dense @ value + dense @ dense @ value + dense @ dense @ dense @ value) / 4
    (ref * field).sum().backward()
    np.testing.assert_allclose(base.grad, value.grad, atol=1e-6)
    user, item = numpy_layers(fit, base.detach().numpy(), 3)
    np.testing.assert_allclose(np.concatenate((np.mean(user, axis=0), np.mean(item, axis=0))), ref.detach(), atol=1e-6)
    u, p, n = Triples(fit, 7).draw(1000)
    assert np.all(np.asarray(fit[u, p]) == 1) and np.all(np.asarray(fit[u, n]) == 0)

    u0, u1, i0, i1 = rng.normal(size=(4, 31, 64)).astype(np.float32)
    a, b, c = -0.6, 1.2, 0.8
    general = (u0 + a * u1) @ i0.T + (b * u0 + c * u1) @ i1.T
    rank_one = (u0 + a * u1) @ (i0 + b * i1).T
    np.testing.assert_allclose(general - rank_one, (c - a*b) * (u1 @ i1.T), atol=2e-5)

    ids = np.array([9, 2, 0, 16, 4])
    for rate, kinds in BY_RATE.items():
        for kind in kinds:
            values = i0.copy()
            values[0] = 0
            tables = [Table.build(arr, kind) for arr in (values, i1)]
            for count in (1, 2):
                query = [u0[4], u1[5]][:count]
                blob = packet(ids, query, tables[:count])
                actual_ids, scores = score_packet(blob)
                assert len(blob) == HEADER.size + 256 + len(ids) * (4 + count * rate)
                np.testing.assert_array_equal(actual_ids, ids)
                expected = sum(tab.vectors()[ids].astype(float) @ q.astype(
                    np.float32 if count == 1 else np.float16).astype(float) for tab, q in zip(tables, query))
                np.testing.assert_allclose(scores, expected, atol=1e-10)
                assert np.isfinite(scores).all()
    scores = np.array([[1, 1, 3, 1], [4, 4, 2, 5]], dtype=float)
    np.testing.assert_array_equal(top_ids(scores, 2), [[2, 0], [3, 0]])
    np.testing.assert_array_equal(labels_at(fit, [0, 1], np.array([[2, 1], [2, 3]])), [[True, False], [False, True]])
    print("Sparse gradients, BPR sampling, rank decomposition, wire scoring and tie handling verified.")


if __name__ == "__main__":
    main()
