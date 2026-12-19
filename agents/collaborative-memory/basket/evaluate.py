"""All-candidate historical evaluation with pre-feedback certificates."""
import argparse
import csv
import json

import numpy as np

import retail
from orders import H, Pair, Triples, task, triple_features
from projection import Projection, SCHEMES


def shortlist(scores, k=5):
    # Ascending lexical SKU order resolves ties.
    return np.argsort(-scores, axis=1, kind="stable")[:, :k]


def hits(q, ranking):
    correct = np.take_along_axis(q.targets, ranking, axis=1)
    return correct[:, 0].astype(int), correct.sum(axis=1)


def capture(metrics, key, q, ranking, base):
    hit, top = hits(q, ranking)
    metrics[key] = np.stack([hit, top, ranking[:, 0] != base[:, 0],
                             (np.sort(ranking) != np.sort(base)).any(axis=1)], axis=1)


def bounds_decision(low, high, k, ranking):
    exact = (low == high).all(axis=1)
    cut = np.partition(-high, k, axis=1)[:, k]
    floor = np.take_along_axis(low, ranking[:, :k], axis=1)
    # An item is forced if at most k upper bounds reach its lower bound.
    guaranteed = (floor > -cut[:, None]+1e-9).sum(axis=1)
    return np.where(exact, 0, k-guaranteed)


def shadow(q, g, model, base, bounds):
    tl, tu, wl, wu = bounds
    flo = triple_features(g, q.pair, tl, wl)
    fhi = triple_features(g, q.pair, tu, wu)
    low = base.copy()
    high = base.copy()
    for name, lower in flo.items():
        w = model.get(name, 0.)
        if not w:
            continue
        upper = fhi[name]
        low += w * (lower if w > 0 else upper)
        high += w * (upper if w > 0 else lower)
    return low, high


def verify(q, bounds, t, tw):
    tl, tu, wl, wu = bounds
    good = (tl <= t) & (t <= tu) & (wl <= tw+1e-12) & (tw <= wu+1e-12)
    good[np.arange(len(q))[:, None], q.pair] = True
    assert good.all()


def projected(metrics, key, q, low, high, full, full_order, base):
    ranking = shortlist(low)
    assert np.all(low <= full + 1e-8) and np.all(full <= high + 1e-8)
    unc_one = bounds_decision(low, high, 1, ranking)
    unc_five = bounds_decision(low, high, 5, ranking)
    one, top = hits(q, ranking)
    ref_one, ref_top = hits(q, full_order)
    switched = ranking[:, 0] != full_order[:, 0]
    changed = 5 - (ranking[:, :, None] == full_order[:, None, :]).any(axis=2).sum(axis=1)
    assert np.all(switched <= unc_one) and np.all(changed <= unc_five)
    base_one, base_top = hits(q, base)
    safe_one = np.where(unc_one == 0, one, base_one)
    safe_top = np.where(unc_five == 0, top, base_top)
    metrics[key] = np.stack([one, top, unc_one, unc_five, switched, changed,
                             np.abs(one-ref_one), np.abs(top-ref_top),
                             safe_one, safe_top, (unc_five > 0)], axis=1)


def evaluate_batch(h, q, pm, oracle, decoders, models):
    features = pm.features(q.pair)
    k = list(features)
    matrix = np.stack(np.broadcast_arrays(*features.values()), axis=-1)
    beta = np.array([[m.get(name, 0.) for name in k] for m in models.values()])
    backbone = dict(zip(models, np.moveaxis(matrix @ beta.T, -1, 0)))
    idx = np.arange(len(q))[:, None], q.pair
    for x in backbone.values():
        x[idx] = -np.inf
    t, tw = oracle.scores(q.pair)
    higher = triple_features(h.g, q.pair, t, tw)
    scores = {name: np.broadcast_to(features[name], t.shape).copy()
              for name in ["pop", "cos", "p", "ease3", "ease30", "ease300", "tail_ease"]}
    for name, model in models.items():
        scores[name] = backbone[name].copy()
        for key, value in higher.items():
            if key in model:
                scores[name] += model[key] * value
    base = shortlist(scores["pair"])
    metrics = {}
    for name, values in scores.items():
        values[idx] = -np.inf
        capture(metrics, name, q, shortlist(values), base)
    cases = {"t": "three", "w": "weighted", "r": "weighted_time"}
    full_ranks = {k: shortlist(scores[k]) for k in cases.values()}
    recent_base = shortlist(scores["pair_time"])
    for decoder in decoders:
        bounds = decoder.bounds(q.pair)
        verify(q, bounds, t, tw)
        for name, richer in cases.items():
            if name == "r" and decoder.scheme in ("pooled", "quarter", "shuffled"):
                continue
            low, high = shadow(q, h.g, models[richer], backbone[richer], bounds)
            projected(metrics, name+"_"+decoder.scheme, q, low, high,
                      scores[richer], full_ranks[richer], recent_base if name == "r" else base)
    metrics["info"] = np.column_stack((
        q.weight, q.order, q.customer, q.targets.sum(axis=1), h.g[q.pair[:, 0], q.pair[:, 1]]))
    return metrics


def write_rows(path, rows):
    with path.open("w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def evaluate(index, records, models, schemes, suffix):
    h, queries, spec = task(records, index, "dev")
    print(spec, flush=True)
    pm = Pair(h)
    oracle = Triples(h.head)
    decoders = [Projection(h, name, 505010+index) for name in schemes]
    audit = [dict(**spec, **d.audit) for d in decoders]
    write_rows(retail.WORK / f"audit{suffix}-{index}.csv", audit)
    pieces = []
    for start in range(0, len(queries), 128):
        q = queries.batch(slice(start, start+128))
        pieces.append(evaluate_batch(h, q, pm, oracle, decoders, models))
    metrics = {k: np.vstack([v[k] for v in pieces]) for k in pieces[0]}
    np.savez_compressed(retail.WORK / f"dev{suffix}-{index}.npz", **metrics)
    for k, v in metrics.items():
        if k == "info":
            continue
        print(k, np.round(np.average(v, axis=0, weights=queries.weight), 5), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("months", type=int, nargs="*", default=range(12, 25))
    ap.add_argument("--schemes", nargs="+", default=SCHEMES)
    ap.add_argument("--suffix", default="")
    args = ap.parse_args()
    models = json.loads((retail.WORK / "models.json").read_text())
    records = retail.load()
    for i in args.months:
        evaluate(i, records, models, args.schemes, args.suffix)


if __name__ == "__main__":
    main()
