"""Stress-test G certificates without fitting the recommendation rule."""
import argparse
import json

import numpy as np

import retail
from evaluate import (capture, projected, shadow, shortlist, verify, write_rows)
from orders import Pair, Triples, task, triple_features
from projection import EXTRA, Projection


SCHEMES = ["pooled", "month", "head", "shuffled"] + EXTRA


def counts_only(g, q, t):
    a, b = q.pair.T
    p = (g[a] / g[a, a, None] + g[b] / g[b, b, None]) / 2
    score = (t + 10*p) / (10+g[a, b, None])
    score[np.arange(len(q))[:, None], q.pair] = -np.inf
    return score


def batch(q, h, pm, oracle, decoders, beta, include_basic=False):
    t, tw = oracle.scores(q.pair)
    g = h.g
    idx = np.arange(len(q))[:, None], q.pair
    direct = counts_only(g, q, t)
    feat = pm.features(q.pair)
    pure = feat["p"].copy()
    pure[idx] = -np.inf
    tally = {}
    f_rank = shortlist(direct)
    p_rank = shortlist(pure)
    capture(tally, "fixed", q, f_rank, p_rank)
    inputs = np.stack(np.broadcast_arrays(*feat.values()), axis=-1)
    result = inputs @ np.array([[beta[name].get(k, 0.) for k in feat]
                               for name in ["pair", "three"]]).T
    baseline, body = np.moveaxis(result, -1, 0)
    baseline[idx] = body[idx] = -np.inf
    reference = body.copy()
    for name, v in triple_features(g, q.pair, t, tw).items():
        reference += beta["three"].get(name, 0.) * v
    b_rank = shortlist(baseline)
    t_rank = shortlist(reference)
    capture(tally, "p", q, p_rank, b_rank)
    capture(tally, "pair", q, b_rank, b_rank)
    capture(tally, "three", q, t_rank, b_rank)
    if include_basic:
        for key in ("pop", "cos", "ease3", "ease30", "ease300"):
            score = np.broadcast_to(feat[key], t.shape).copy()
            score[idx] = -np.inf
            capture(tally, key, q, shortlist(score), b_rank)
    for decoder in decoders:
        bounds = decoder.bounds(q.pair)
        verify(q, bounds, t, tw)
        low, high = [counts_only(g, q, m) for m in bounds[:2]]
        projected(tally, "f_"+decoder.scheme, q, low, high, direct, f_rank, p_rank)
        low, high = shadow(q, g, beta["three"], body, bounds)
        projected(tally, "t_"+decoder.scheme, q, low, high, reference, t_rank, b_rank)
    tally["info"] = np.column_stack((q.weight, q.order, q.customer, q.targets.sum(axis=1),
                                      g[q.pair[:, 0], q.pair[:, 1]]))
    return tally


def run(index, records, beta):
    h, queries, spec = task(records, index, "dev")
    print(spec, flush=True)
    decoders = [Projection(h, scheme, 505010+index) for scheme in SCHEMES]
    raw = [len(r) for r in h.head if len(r) >= 3]
    audit = []
    for d in decoders:
        fixed = d.triples.x
        row = dict(**spec, **d.audit, patch_rows=len(raw)-fixed.shape[0],
                   patch_items=sum(raw)-fixed.nnz, head3_rows=len(raw), head3_items=sum(raw))
        audit.append(row)
        print(d.scheme, row["patch_rows"], row["patch_items"], flush=True)
    write_rows(retail.WORK / f"controls-audit-{index}.csv", audit)
    pm = Pair.head_only(h.g)
    oracle = Triples(h.head)
    parts = [batch(queries.batch(slice(i, i+128)), h, pm, oracle, decoders, beta)
             for i in range(0, len(queries), 128)]
    data = {k:np.vstack([p[k] for p in parts]) for k in parts[0]}
    with np.load(retail.WORK / f"dev-{index}.npz") as ref:
        for key in ("pair", "p", "three", "info", "t_head", "t_shuffled", "t_pooled", "t_month"):
            assert np.array_equal(data[key], ref[key]), key
    np.savez_compressed(retail.WORK / f"control-{index}.npz", **data)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("months", type=int, nargs="*", default=range(12, 25))
    args = ap.parse_args()
    models = json.loads((retail.WORK / "models.json").read_text())
    corpus = retail.load()
    for i in args.months:
        run(i, corpus, models)
