"""Cross-domain challenge on three-month frozen Complete Journey histories."""
import argparse
import datetime as dt
import json
from collections import Counter, deque

import numpy as np

import journey
import retail
from controls import batch
from fit import logistic
from orders import H, Pair, Triples, count, make_queries, project, sampled_rows, weighted_pairs
from projection import Projection
from recover import check_recovery, incidence, mass
from second import peel_more
from summarize import Comparison, certificates, descriptive, recovery, table
from trades import evaluate as trade_test


class GroceryHistory:
    def __init__(self, records):
        f = Counter(s for row in records for s in row[-1])
        top = sorted(f, key=lambda s:(-f[s], s))[:H]
        ordered = sorted(top)+sorted(set(f)-set(top))
        self.lookup = {s:i for i,s in enumerate(ordered)}
        self.rows = [tuple(sorted(self.lookup[s] for s in row[-1])) for row in records]
        self.head = project(self.rows)
        self.g = count(self.head, H)
        self.wg, _, _ = weighted_pairs(self.head)
        months = np.array([r[0][:7] for r in records])
        self.groups = [np.flatnonzero(months == m) for m in sorted(set(months))]
        days = np.array([dt.date.fromisoformat(r[0]).toordinal() for r in records])
        weeks = (days-days.min()) // 7
        self.weeks = [np.flatnonzero(weeks == w) for w in sorted(set(weeks))]
        assert len(self.groups) == 3
        self.recent = count([self.head[i] for i in self.groups[-1]], H)


def stage(records, fit=False):
    start, end, test_end = (("2017-01","2017-04","2017-07") if fit else
                            ("2017-07","2017-10","2018-01"))
    buckets = [9, 10] if fit else [11, 12, 13, 14, 15]
    train = [r for r in records if r[1]<9 and start<=r[0]<end]
    test = [r for r in records if r[1] in buckets and end<=r[0]<test_end]
    assert set(r[2] for r in train).isdisjoint(r[2] for r in test)
    h = GroceryHistory(train)
    q = make_queries(test,h.lookup)
    spec = dict(history=start, test=end, train=len(train), skus=len(h.lookup),
                minhead=int(h.g.diagonal().min()), visits=len(test),
                eligible=len(np.unique(q.order)), customers=len(np.unique(q.customer)),
                queries=len(q))
    print(spec, flush=True)
    return h, q, spec


def fit_journey(records):
    h, q, spec = stage(records, True)
    keys, sample = sampled_rows(h, q, Pair.head_only(h.g), seed=78631)
    models = {}
    for name in ["pair", "three"]:
        selected = []
        for i,k in enumerate(keys):
            raw = k.removeprefix("weak_")
            if (i<2 or raw.startswith(("size_", "recent_", "tw_"))
                    or name=="pair" and raw.startswith("t_")):
                continue
            selected.append(i)
        coef = logistic(sample, selected)
        models[name] = {keys[i]:v for i,v in zip(selected, coef)}
    (retail.WORK/"grocery.json").write_text(json.dumps(dict(models=models,fit=spec)))


def sparse_peel(gram):
    g = gram.tocsr(copy=True)
    g.sort_indices()
    d = g.diagonal().copy()
    queue = deque(np.flatnonzero(d==1))
    initial, first = len(queue), 0
    rows = []
    while queue:
        vertex = queue.popleft()
        initial -= 1
        if d[vertex] == 0:
            continue
        assert d[vertex] == 1
        left, right = g.indptr[vertex:vertex+2]
        row = g.indices[left:right][g.data[left:right] > 0]
        for j in row:
            i,k = g.indptr[j:j+2]
            pos = i+np.searchsorted(g.indices[i:k],row)
            assert np.array_equal(g.indices[pos], row) and np.all(g.data[pos]>0)
            g.data[pos] -= 1
        d[row] -= 1
        queue.extend(row[d[row] == 1])
        rows.append(tuple(row))
        first += int(initial >= 0)
    g.eliminate_zeros()
    assert np.array_equal(g.diagonal(), d)
    return first, rows, g


def decode(gram, maximum):
    first, rows, remainder = sparse_peel(gram)
    active = np.flatnonzero(remainder.diagonal())
    if maximum>1 and len(active):
        assert len(active)<8800
        _, more, _ = peel_more(remainder[active][:,active].toarray(), maximum=maximum)
        rows.extend(tuple(active[list(r)]) for r in more)
    return first, rows, len(active)


def views(h, scheme):
    rand = np.random.default_rng(508952)
    groups = h.groups
    if scheme.startswith("head_week"):
        groups = h.weeks
    if scheme.startswith("pooled"):
        groups = [np.arange(len(h.rows))]
    if scheme == "shuffled":
        perm = rand.permutation(len(h.rows))
        groups = [perm[ids] for ids in groups]
    for ids in groups:
        rows = [h.rows[i] for i in ids]
        if scheme.startswith("head"):
            rows = project(rows)
        elif scheme == "random_tail":
            tails = [tuple(i for i in r if i>=H) for r in rows]
            perm = rand.permutation(len(tails))
            rows = [r+tails[j] for r,j in zip(project(rows),perm)]
        x = incidence(rows, H if scheme.startswith("head") else len(h.lookup))
        gram = (x.T@x).tocsr()
        yield gram, [h.head[i] for i in ids]


class GroceryProjection(Projection):
    def __init__(self, h, scheme):
        self.scheme = scheme
        self.residuals = []
        exact = []
        nnz = pivots = n_first = 0
        got = np.zeros(4, dtype=np.int64)
        for gram, target in views(h, scheme):
            g = gram[:H,:H].toarray()
            assert np.array_equal(g, count(target,H))
            nnz += (gram.nnz + np.count_nonzero(gram.diagonal())) // 2
            depth = 5 if scheme.endswith("_five") else 20 if scheme.endswith("_twenty") else 1
            first, found, active = decode(gram, depth)
            pivots = max(pivots, active)
            n_first += first
            rows = project(found)
            check_recovery(target, rows)
            got += mass(rows)
            self.residuals.append(g-count(rows,H))
            exact.extend(r for r in rows if len(r)>=3)
        self.triples = Triples(exact)
        raw = [len(r) for r in h.head if len(r)>=3]
        self.audit = dict(scheme=scheme, nnz=nnz, raw_items=sum(map(len,h.rows)),
                          max_active=pivots, first=n_first, patch_rows=len(raw)-len(exact),
                          patch_items=sum(raw)-sum(map(len,exact)),
                          head3_rows=len(raw), head3_items=sum(raw))
        for key, a, b in zip(["rows","items","pairs","triples"],mass(h.head),got):
            self.audit[key] = int(a)
            self.audit["got_"+key] = int(b)
        print(self.audit, flush=True)


SCHEMES = ["head", "head_five", "head_twenty", "head_week", "head_week_five",
           "month", "month_five", "pooled", "pooled_five", "random_tail", "shuffled"]


def evaluate(records):
    calibration = json.loads((retail.WORK/"grocery.json").read_text())
    h, q, spec = stage(records)
    table("groceries-cohorts", [calibration["fit"], spec])
    decoders = [GroceryProjection(h, name) for name in SCHEMES]
    table("groceries-recovery", list(recovery([p.audit for p in decoders])))
    pm, oracle = Pair.head_only(h.g), Triples(h.head)
    outputs = [batch(q.batch(slice(start,start+128)), h, pm, oracle, decoders,
                     calibration["models"], include_basic=True)
               for start in range(0,len(q),128)]
    result = {k:np.vstack([p[k] for p in outputs]) for k in outputs[0]}
    np.savez_compressed(retail.WORK/"grocery-results.npz", **result)
    comp = Comparison(result["info"])
    table("groceries-rankers", descriptive(result,comp))
    table("groceries-certificates", certificates(result,comp))
    schemes = {"head":h.groups, "pooled_head":[np.arange(len(h.head))], "head_week":h.weeks}
    table("groceries-trades",
          [dict(scheme=k, **trade_test(h,q,groups)) for k,groups in schemes.items()])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reuse-fit", action="store_true")
    args = ap.parse_args()
    data = journey.load()
    if not args.reuse_fit:
        fit_journey(data)
    evaluate(data)
