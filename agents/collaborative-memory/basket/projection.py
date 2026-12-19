"""Reconstruct and bound head-only features from sliced pair matrices."""
import numpy as np

from orders import H, Triples, project
from recover import check_recovery, count, mass, peel
from second import peel_more, peel_two


SCHEMES = [
    "pooled", "quarter", "month", "shuffled", "head", "drop_single",
    "drop_local", "one_pass",
]

EXTRA = [
    "head_two", "head_five", "pooled_five", "random_tail",
    "tags_1_64", "tags_1_256", "tags_1_1024",
    "tags_2_32", "tags_2_128", "tags_2_512",
]


def blocks(history, scheme, seed):
    if scheme in ("pooled", "pooled_five"):
        return [np.arange(len(history.rows))]
    if scheme == "quarter":
        return [np.concatenate(history.groups[i:i+3]) for i in [0, 3]]
    if scheme == "shuffled":
        shuffled = np.random.default_rng(seed).permutation(len(history.rows))
        return [shuffled[idx] for idx in history.groups]
    return history.groups


def selected(full, gram, scheme):
    k = len(gram)
    take = np.ones(k, dtype=bool)
    if scheme.startswith("head"):
        take[H:] = False
    if scheme == "drop_single":
        take[H:] = full.diagonal()[H:] != 1
    if scheme == "drop_local":
        take[H:] = gram.diagonal()[H:] != 1
    return np.flatnonzero(take)


def make_gram(source, original, scheme, rng):
    if scheme.startswith("head"):
        return count(project(source), H)
    if scheme == "random_tail":
        tails = [tuple(i for i in row if i >= H) for row in source]
        shuffled = [head + tails[j] for head, j in zip(project(source), rng.permutation(len(source)))]
        return count(shuffled, len(original))
    if scheme.startswith("tags"):
        _, channels, buckets = scheme.split("_")
        channels, buckets = int(channels), int(buckets)
        offsets = H + buckets*np.arange(channels)
        tags = rng.integers(buckets, size=(len(source), channels)) + offsets
        synthetic = [head + tuple(tag) for head, tag in zip(project(source), tags)]
        return count(synthetic, H + channels*buckets)
    full = count(source, len(original))
    take = selected(original, full, scheme)
    return full[np.ix_(take, take)]


class Projection:
    def __init__(self, h, scheme, seed):
        self.scheme = scheme
        self.residuals = []
        exact = []
        total = np.zeros(4, dtype=np.int64)
        found = np.zeros(4, dtype=np.int64)
        pair_entries = first_rows = 0
        rng = np.random.default_rng(seed+100000)
        for ids in blocks(h, scheme, seed):
            source = [h.rows[i] for i in ids]
            gram = make_gram(source, h.full, scheme, rng)
            assert np.array_equal(gram[:H, :H], count(project(source), H))
            pair_entries += (np.count_nonzero(gram) + np.count_nonzero(gram.diagonal())) // 2
            decoder = (peel_more if scheme.endswith("_five") else
                       peel_two if scheme.endswith("_two") else peel)
            first, decoded, residual = decoder(gram)
            first_rows += first
            if scheme == "one_pass":
                decoded = decoded[:first]
            head_rows = project(decoded)
            true_head = project(source)
            check_recovery(true_head, head_rows)
            total += mass(true_head)
            found += mass(head_rows)
            if scheme == "one_pass":
                rem = gram[:H, :H] - count(head_rows, H)
            else:
                rem = residual[:H, :H]
            assert np.array_equal(rem + count(head_rows, H), gram[:H, :H])
            self.residuals.append(rem.copy())
            exact.extend(r for r in head_rows if len(r) >= 3)
        self.triples = Triples(exact)
        self.audit = dict(scheme=scheme, groups=len(self.residuals),
                          nnz=pair_entries, first=first_rows,
                          raw_items=sum(map(len, h.rows)))
        for key, a, b in zip(["rows", "items", "pairs", "triples"], total, found):
            self.audit[key] = int(a)
            self.audit["got_" + key] = int(b)

    def bounds(self, pair):
        # Inputs are distinct from each other and from the scored candidate.
        # Sum independent per-slice bounds. L and U need not be jointly sharp.
        known, known_w = self.triples.scores(pair)
        lo = np.zeros_like(known)
        hi = np.zeros_like(known)
        a, b = pair.T
        for r in self.residuals:
            valid = r[a, b] > 0
            if not valid.any():
                continue
            i, j = pair[valid].T
            ij = r[i, j, None]
            ic, jc = r[i], r[j]
            hi[valid] += np.minimum(np.minimum(ic, jc), ij)
            lo[valid] += np.maximum(0, np.maximum(
                ic+jc-r.diagonal(), np.maximum(ic+ij-r[i,i,None], jc+ij-r[j,j,None])))
        return known + lo, known + hi, known_w + lo*(2/(H*(H-1))), known_w + hi/3
