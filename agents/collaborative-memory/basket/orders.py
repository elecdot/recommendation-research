"""Define historical shopping tasks. No hidden labels in a request or predictor."""
from dataclasses import dataclass
from itertools import combinations
from types import SimpleNamespace

import numpy as np
from scipy import linalg

from recover import count, encode, incidence

H = 1000
QUERIES = 16
TRAIN_MONTHS = 6


@dataclass
class Queries:
    pair: np.ndarray
    order: np.ndarray
    customer: np.ndarray
    weight: np.ndarray
    targets: np.ndarray

    def __len__(self):
        return len(self.pair)

    def batch(self, select):
        return Queries(*(getattr(self, k)[select] for k in self.__annotations__))


def make_queries(test, lookup):
    qrows = []
    projected = []
    for _, _, customer, invoice, items in test:
        head = tuple(lookup[i] for i in items if lookup.get(i, H) < H)
        n = len(head)
        if n < 3:
            continue
        rng = np.random.default_rng(19_121_226 + invoice)
        pairs = list(combinations(head, 2))
        selected = rng.choice(len(pairs), min(len(pairs), QUERIES), replace=False)
        for j in selected:
            qrows.append((pairs[j], invoice, customer, 1 / len(selected)))
            projected.append(head)
    pair, order, customer, weight = map(np.array, zip(*qrows))
    targets = incidence(projected, H).toarray().astype(bool)
    targets[np.arange(len(pair))[:, None], pair] = False
    return Queries(pair, order, customer, weight, targets)


def project(rows):
    return [tuple(i for i in b if i < H) for b in rows]


def weighted_pairs(head):
    x = incidence(head, H)
    lengths = np.diff(x.indptr).astype(float)
    w = np.zeros(len(lengths))
    good = lengths >= 3
    w[good] = 2 / (lengths[good] * (lengths[good] - 1))
    xw = x.multiply(w[:, None]).tocsr()
    return (x.T @ xw).toarray(), x, xw


class History:
    def __init__(self, records):
        mapping, rows = encode(records)
        gram = count(rows, len(mapping))
        top = np.argsort(-gram.diagonal(), kind="stable")[:H]
        head = np.sort(top)
        tail = np.setdiff1d(np.arange(len(mapping)), head)
        reorder = np.concatenate([head, tail])
        old_to_new = np.argsort(reorder)
        self.lookup = {sku: int(old_to_new[v]) for sku, v in mapping.items()}
        self.rows = [tuple(sorted(old_to_new[list(r)])) for r in rows]
        self.head = project(self.rows)
        self.full = gram[np.ix_(reorder, reorder)]
        self.g = self.full[:H, :H].copy()
        self.wg, self.x, self.xw = weighted_pairs(self.head)
        months = [r[0][:7] for r in records]
        self.groups = [np.flatnonzero(np.array(months) == m)
                       for m in sorted(set(months))]
        assert len(self.groups) == TRAIN_MONTHS
        self.recent = count([self.head[i] for i in self.groups[-1]], H)


def task(records, index, part):
    months = sorted({r[0][:7] for r in records})
    month = months[index]
    train = [r for r in records if r[1] < 9 and
             months[index - TRAIN_MONTHS] <= r[0] < month]
    if part == "fit":
        groups = {9, 10}
        assert "2010-06" <= month <= "2010-11"
    elif part == "dev":
        groups = set(range(11, 16))
        assert "2010-12" <= month <= "2011-12"
    else:
        raise ValueError(part)
    test = [r for r in records if r[1] in groups and r[0][:7] == month]
    assert set(r[2] for r in train).isdisjoint(r[2] for r in test)
    h = History(train)
    queries = make_queries(test, h.lookup)
    summary = dict(month=month, train=len(train), skus=len(h.full),
                   minhead=h.g.diagonal().min(), visits=len(test),
                   eligible=len(np.unique(queries.order)), queries=len(queries))
    return h, queries, summary


def ease(g, ridge):
    reg = np.array(g, dtype=np.float64)
    reg[np.diag_indices(len(reg))] += ridge
    inverse = linalg.solve(reg, np.eye(len(g), H), assume_a="pos")
    weights = -inverse[:H] / inverse[:H].diagonal()
    np.fill_diagonal(weights, 0)
    return weights


class Pair:
    """Pair counts alone determine all except the explicitly marked controls."""

    @classmethod
    def head_only(cls, g):
        """Instantiate without a time, length or tail input."""
        return cls(SimpleNamespace(g=g), tail=False)

    def __init__(self, history, tail=True):
        self.g = history.g
        self.recent = getattr(history, "recent", None)
        self.wg = getattr(history, "wg", None)
        self.eases = {f"ease{r}": ease(history.g, r) for r in [3, 30, 300]}
        if tail:
            self.eases["tail_ease"] = ease(history.full, 30)

    def features(self, pair):
        a, b = pair.T
        g = self.g
        pop = g.diagonal().astype(float)
        m = g.sum(axis=1) / pop
        pab = g[a, b, None]
        result = {
            "pop": np.log(pop),
            "root_pop": np.sqrt(pop),
            "basket": np.log(m),
            "context": np.log1p(pab),
            "context_pop": np.log(pop[a, None]) + np.log(pop[b, None]),
        }

        def combine(key, left, right):
            result[key] = left + right
            result["weak_" + key] = np.minimum(left, right)

        def sides(i):
            co = g[i].astype(float)
            p = co / pop[i, None]
            cos = co / np.sqrt(pop[i, None] * pop)
            return {"log_co": np.log1p(co),
                    "p": p,
                    "lp": np.log1p(20*p),
                    "cos": cos,
                    "lcos": np.log1p(25*cos),
                    "back": np.log1p(20*co/pop),
                    "r_pop": np.sqrt(pop[i, None]) * p,
                    "small": np.log1p(1000*p/(m[i, None]+1))}

        left, right = sides(a), sides(b)
        for k in left:
            combine(k, left[k], right[k])
        for k, values in self.eases.items():
            combine(k, values[a], values[b])
            combine("log_" + k, np.arcsinh(50*values[a]), np.arcsinh(50*values[b]))
        result["product"] = np.log1p(10000*left["p"]*right["p"]/pop)
        result["shared"] = np.log1p(result["weak_p"]*pab)

        # Later-month and true-length information as separate ablations.
        r = self.recent
        if r is None:
            return result
        result["recent_pop"] = np.log1p(r.diagonal())
        result["recent_fraction"] = r.diagonal() / pop
        combine("recent_co", np.log1p(r[a]), np.log1p(r[b]))
        combine("recent_ratio", r[a] / (1+g[a]), r[b] / (1+g[b]))
        w = self.wg
        result["size_pop"] = np.log1p(30*w.diagonal())
        combine("size_co", np.log1p(30*w[a]), np.log1p(30*w[b]))
        combine("size_p", w[a] / (.2+w.diagonal()[a, None]),
                w[b] / (.2+w.diagonal()[b, None]))
        return result


def triple_features(g, pair, t, tw):
    a, b = pair.T
    # Every term is nondecreasing in t or tw at fixed pair counts.
    return {
        "t_log": np.log1p(t),
        "t_p": t / (1+g[a, b, None]),
        "t_weak": t / (1 + np.minimum(g[a], g[b])),
        "tw_log": np.log1p(100*tw),
        "tw_root": np.sqrt(tw),
    }


class Triples:
    def __init__(self, head):
        _, self.x, self.xw = weighted_pairs(head)
        self.xt = self.x.T.tocsr()

    def scores(self, pair):
        a, b = pair.T
        both = self.xt[a].multiply(self.xt[b])
        return (both @ self.x).toarray(), (both @ self.xw).toarray()


def sampled_rows(history, queries, pair_model, seed):
    rng = np.random.default_rng(seed)
    oracle = Triples(history.head)
    sampled = []
    for start in range(0, len(queries), 128):
        q = queries.batch(slice(start, start+128))
        feat = pair_model.features(q.pair)
        feat.update(triple_features(history.g, q.pair, *oracle.scores(q.pair)))
        visible = np.arange(len(q))[:, None], q.pair
        # Sample zeros with known inclusion probability 0.02, retaining every
        # positive and hard competitor. Use inverse-probability weights.
        keep = q.targets.copy()
        for key in ["ease30", "p", "cos", "pop"]:
            x = np.broadcast_to(feat[key], q.targets.shape).copy()
            x[visible] = -np.inf
            keep[np.arange(len(q))[:, None], np.argpartition(-x, 12)[:, :12]] = True
        weight = q.weight[:, None] * np.where(keep, 1., 50.)
        keep |= rng.random(keep.shape) < .02
        keep[visible] = False
        feat = dict(y=q.targets, weight=weight, **feat)
        matrix = np.column_stack([np.broadcast_to(v, keep.shape)[keep] for v in feat.values()])
        sampled.append(matrix.astype(np.float32))
    return list(feat), np.vstack(sampled)
