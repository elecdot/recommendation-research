"""Check the scoring identities, sparse gradient, packed payloads and tie policy."""

import numpy as np
from scipy import sparse
import torch

from codec import BY_RATE, HEADER, Table, packet, score_packet
from data import labels_at
from retrieval import top_ids
from train import Triples, layers, numpy_layers, torch_graph
from deployment import low_rank_code, product_code, score_block
from extended import compile_score
from qat import quantized
from ranking import DISCOUNTS, calibration_scores
from routing import orthogonal_residual, tagged
from codec import byte_view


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
            np.testing.assert_allclose(tables[0].vectors(), quantized(torch.tensor(values),kind).numpy(),
                                       rtol=1e-5,atol=2e-6)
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
    left, right = (rng.normal(size=(n,80)).astype(np.float32) for n in (91,117))
    uc, ic, loss = compile_score(left,right)
    err = np.linalg.norm(left@right.T-uc@ic.T)**2 / np.linalg.norm(left@right.T)**2
    np.testing.assert_allclose(err,loss,rtol=2e-5)
    q1,q2,v1,v2 = orthogonal_residual(left,right)
    np.testing.assert_allclose(q1@v1.T+q2@v2.T,left.astype(float)@right.astype(float).T,atol=1e-9)
    np.testing.assert_allclose(q1.T@q2,0,atol=1e-9)
    qs = byte_view(np.stack((u0,u1),axis=1),"<f2")
    t0, t1, ts = [Table.build(x,"rb1") for x in (i0,i0-Table.build(i0,"rb1").vectors(),i1)]
    mask = np.arange(len(i0))%2==1
    routed = tagged(qs,t0,t1,ts,mask)
    ii,s = score_block(routed.block(0,ids))
    qr,qd = [x[0].astype(np.float16).astype(float) for x in (u0,u1)]
    expect=t0.vectors()[ids]@qr + np.where(mask[ids], ts.vectors()[ids]@qd, t1.vectors()[ids]@qr)
    np.testing.assert_allclose(s,expect,atol=1e-5)
    for rate in (24,48):
        obj=low_rank_code(uc,ic,rate)
        assert len(obj.block(0,ids))==16+obj.queries.shape[1]+len(ids)*(4+rate)
        for groups in (16,32):
            obj=product_code(uc,ic,rate,groups)
            many=np.arange(256)%len(ic)
            assert len(obj.block(0,many))==16+256+256*(4+rate)
            indices,values=score_block(obj.block(0,ids))
            assert np.array_equal(indices,ids) and np.isfinite(values).all()
    class Fixture:
        pass
    f=Fixture()
    f.ids=np.tile(np.arange(31),(9,1))
    f.truth=rng.random(f.ids.shape)<0.15
    f.groups=(np.arange(9)%3).astype(np.int32)
    f.inv_ideal=1/np.cumsum(DISCOUNTS)[np.clip(f.truth.sum(axis=1),1,10)-1]
    features=rng.normal(size=(4,9,31)).astype(np.float32)
    coeff=rng.normal(size=(7,4)).astype(np.float32)
    fast=calibration_scores(f,features,coeff)
    for w,result in zip(coeff,fast):
        rank=np.argsort(-np.einsum("p,pum->um",w,features),axis=1,kind="stable")[:,:10]
        metric=(np.take_along_axis(f.truth,rank,axis=1)@DISCOUNTS)*f.inv_ideal
        np.testing.assert_allclose(result,[metric.mean(),*(metric[f.groups==g].mean() for g in range(3))])
    print("Gradient, sampling, compiled factors, matched payloads, QAT levels and native ranking verified.")


if __name__ == "__main__":
    main()
