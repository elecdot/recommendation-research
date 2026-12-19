"""Independent scoring of every eligible two-item request in the development orders."""

import csv
import hashlib
import json
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
from scipy import sparse

REPORTS = Path("agents/collaborative-memory/basket")
WORK = Path("artifacts/collaborative-memory/basket")
H = 1000


def cohorts(grocery):
    filename = "groceries.json" if grocery else "orders.json"
    records = json.loads((WORK / filename).read_text())
    # Only the existing, development-only extracts are used.
    for _, group, uid, _, products in records:
        digest = hashlib.sha256(f"basket-20261219/{uid}".encode()).digest()
        assert group == int.from_bytes(digest[:8], "big") % 20 < 16
        assert products == sorted(set(products))
    assert len(set(row[3] for row in records)) == len(records)
    if grocery:
        models = json.loads((WORK / "grocery.json").read_text())["models"]
        periods = [("2017-07", "2017-10", "2018-01", "grocery-results.npz", False)]
    else:
        models = json.loads((WORK / "models.json").read_text())
        dates = sorted({r[0][:7] for r in records}) + ["2012-01"]
        periods = [(dates[j-6], dates[j], dates[j+1], f"dev-{j}.npz", j >= 18)
                   for j in range(12, 25)]
    for start, test, end, fname, late in periods:
        history = [r for r in records if r[1] < 9 and start <= r[0] < test]
        eval_rows = [r for r in records if 11 <= r[1] < 16 and test <= r[0] < end]
        assert {r[2] for r in history}.isdisjoint(r[2] for r in eval_rows)
        assert max(r[0] for r in history) < min(r[0] for r in eval_rows)
        yield history, eval_rows, models, WORK / fname, late


def requests(history, targets):
    freq = Counter(s for r in history for s in r[4])
    head = sorted(sorted(freq, key=lambda s: (-freq[s], s))[:H])
    key = {item: j for j, item in enumerate(head)}

    def items(row):
        return [key[t] for t in row[4] if t in key]

    train = [items(r) for r in history]
    truth, users, pairs, sample = [], [], [], []
    for row in targets:
        visible = items(row)
        if len(visible) < 3:
            continue
        m = comb(len(visible), 2)
        rng = np.random.default_rng(19_121_226 + row[3])
        sample.extend(len(pairs) + rng.choice(m, min(16, m), replace=False))
        pairs.extend(combinations(visible, 2))
        truth.append(visible)
        users.append(row[2])

    def binary(rows):
        mat = np.zeros((len(rows), H), dtype=np.int32)
        for j, row in enumerate(rows):
            mat[j, row] = 1
        return mat

    array = np.asarray(pairs)
    keys, index = np.unique(array[:, 0] * H + array[:, 1], return_inverse=True)
    contexts = np.column_stack(divmod(keys, H))
    orders = np.repeat(np.arange(len(truth)), [comb(len(s), 2) for s in truth])
    return (sparse.csr_matrix(binary(train)), binary(truth), np.array(users), orders,
            contexts, index, np.array(sample))


class Score:
    """Expand the two fitted linear scores directly from the Gram and a triple count."""

    def __init__(self, gram, models):
        self.g = gram.astype(float)
        pop = np.diag(self.g)
        self.pop = pop
        length = self.g.sum(1) / pop
        p = self.g / pop[:, None]
        cos = self.g / np.sqrt(np.outer(pop, pop))
        self.pc = p
        side = dict(log_co=np.log1p(self.g), p=p, lp=np.log1p(20*p), cos=cos,
                    lcos=np.log1p(25*cos), back=np.log1p(20*self.g/pop),
                    r_pop=p*np.sqrt(pop[:, None]), small=np.log1p(1000*p/(1+length[:, None])))
        for ridge in (3, 30, 300):
            inv = np.linalg.inv(self.g + ridge * np.eye(H))
            ease = -inv / np.diag(inv)
            np.fill_diagonal(ease, 0)
            side[f"ease{ridge}"] = ease
            side[f"log_ease{ridge}"] = np.arcsinh(50 * ease)
        self.models = [models[k] for k in ("pair", "three")]
        self.fixed = []
        self.additive = []
        self.weak = []
        for coef in self.models:
            value = (coef["pop"]*np.log(pop) + coef["root_pop"]*np.sqrt(pop)
                     + coef["basket"]*np.log(length))
            self.fixed.append(value)
            self.additive.append(sum(coef[k] * v for k, v in side.items()))
            self.weak.append([coef["weak_"+k] for k in side])
        self.side = list(side.values())

    def base(self, q):
        a, b = q.T
        shared = np.log1p(np.minimum(self.pc[a], self.pc[b]) * self.g[a, b, None])
        product = np.log1p(10000*self.pc[a]*self.pc[b]/self.pop)
        # The two context-only features cancel when ordering candidates.
        result = [self.fixed[j] + self.additive[j][a] + self.additive[j][b]
                  + c["product"]*product + c["shared"]*shared
                  for j, c in enumerate(self.models)]
        for j, matrix in enumerate(self.side):
            common = np.minimum(matrix[a], matrix[b])
            for k, val in enumerate(result):
                val += self.weak[k][j] * common
        for val in result:
            val[np.arange(len(q))[:, None], q] = -np.inf
        return result

    def params(self, q):
        a, b = q.T
        c = self.models[1]
        slope = c["t_p"]/(1+self.g[a, b, None]) + c["t_weak"]/(1+np.minimum(self.g[a], self.g[b]))
        return c["t_log"], slope


def triple_counts(x, q, postings):
    rows = [postings[i] & postings[j] for i, j in q]
    ptr = np.r_[0, np.cumsum([len(row) for row in rows])]
    hits = np.fromiter((i for row in rows for i in row), dtype=int)
    both = sparse.csr_matrix((np.ones(len(hits), dtype=np.int32), hits, ptr), shape=(len(q), x.shape[0]))
    return (both @ x).toarray()


def top(score):
    chosen = np.argpartition(-score, 5, axis=1)[:, :5]
    cutoff = np.take_along_axis(score, chosen, axis=1).min(axis=1)
    tie = (score >= cutoff[:, None]).sum(axis=1) > 5
    if tie.any():
        chosen[tie] = np.argsort(-score[tie], kind="stable")[:, :5]
    return np.column_stack((score.argmax(axis=1), np.sort(chosen)))


def all_metrics(source, targets, models, reference):
    x, truth, users, orders, contexts, index, sample = requests(source, targets)
    x_t = x.transpose().tocsr()
    postings = [set(x_t[i].indices) for i in range(H)]
    score = Score((x_t @ x).toarray(), models)
    ranks = []
    for j in range(0, len(contexts), 192):
        q = contexts[j:j+192]
        pair, three = score.base(q)
        t = triple_counts(x, q, postings)
        log, linear = score.params(q)
        three += log*np.log1p(t) + linear*t
        ranks.append(np.stack((top(pair), top(three)), axis=1))
    rank = np.concatenate(ranks)[index]
    success = truth[orders[:, None, None], rank]
    one = success[:, :, 0]
    five = success[:, :, 1:].sum(axis=2)
    changes = rank[:, 0] != rank[:, 1]
    counts = np.bincount(orders)
    with np.load(reference) as src:
        selected = orders[sample]
        assert np.array_equal(src["info"][:, 2], users[selected])
        assert np.array_equal(src["info"][:, 0], 1/np.minimum(counts[selected], 16))
        for j, name in enumerate(("pair", "three")):
            data = np.column_stack((one[:, j], five[:, j], changes[:, 0]*j,
                                    changes[:, 1:].any(1)*j))
            assert np.array_equal(src[name], data[sample])
    metrics = np.column_stack((one, five / 5, changes[:, 1:].any(1)))

    def average(block, sizes):
        sums = np.add.reduceat(block, np.cumsum(sizes)-sizes)
        return np.column_stack((users, sizes, sums / sizes[:, None]))

    return average(metrics, counts), average(metrics[sample], np.minimum(counts, 16))


def show(name, results):
    with (REPORTS / (name+"rankers.csv")).open() as stream:
        original = next(r for r in csv.DictReader(stream) if r["name"] == "three")
    for sample, records in enumerate(zip(*results)):
        user, n, p1, t1, p5, t5, switch = np.concatenate(records).T
        _, ix = np.unique(user, return_inverse=True)
        print(name+"rankers", "sample" if sample else "all", len(set(user)), len(n), int(n.sum()),
              "P5", p5.mean(), t5.mean(), "switch", switch.mean())
        for key, z in [("delta1", t1-p1), ("delta5", t5-p5)]:
            scores = np.bincount(ix, z-z.mean())
            se = scores.std(ddof=1)*np.sqrt(len(scores))/len(n)
            report = [z.mean(), z.mean()-1.96*se, z.mean()+1.96*se]
            if sample:
                for value, suffix in zip(report, ("", "_lo", "_hi"), strict=True):
                    assert abs(value - float(original[key+suffix])) <= 5e-9
            print(key, "mean and paired 95%", *report)


if __name__ == "__main__":
    for grocery in (True, False):
        result, sub = [], []
        for corpus, dev, coef, ref, late in cohorts(grocery):
            sample = all_metrics(corpus, dev, coef, ref)
            result.append(sample)
            if late:
                sub.append(sample)
        show("groceries-" if grocery else "", result)
        if sub:
            show("late-", sub)
