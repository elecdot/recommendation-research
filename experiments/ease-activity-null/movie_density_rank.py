"""Exact movie screening on the full catalog, with redundant zero-score tails omitted."""

import csv
from itertools import pairwise

import numpy as np
from ranking import FAMILIES, rank_block


def rules(path):
    with path.open() as stream:
        return [
            tuple(float(row[c]) for c in ("a", "c", "b"))
            for row in csv.DictReader(stream)
        ]


def winners(coords, scores):
    # max() keeps the first index when all registered tie keys agree.
    return {
        group: coords[
            max(
                (i for i, coord in enumerate(coords) if allowed(coord)),
                key=lambda i: (scores[i], *(-abs(x) for x in coords[i][::-1])),
            )
        ]
        for group, allowed in FAMILIES.items()
    }


def direct_native(sc, fold, table, scale, finite, degree, cutoff=100):
    """Candidate b values come from this raw background; scores fix the native background."""
    a, c, off = degree
    assert off == 0 and scale > 0
    admissible = sorted({b for x, z, b in finite if (x, z) == (a, c)})
    assert 0 in admissible
    native = [(a, c * scale, b) for b in admissible]
    ndcg = sc.evaluate(fold, table, 1.0, native, (cutoff,), degree_centered=True)[
        :, :, 0
    ].mean(0)
    j = max(range(len(native)), key=lambda i: (ndcg[i], -abs(admissible[i])))
    rows = [
        {
            "raw_degree_a": a,
            "raw_degree_c": c,
            "native_alpha": a,
            "native_gamma": c * scale,
            "beta": b,
            "screen_ndcg": float(ndcg[i]),
            "cutoff": cutoff,
            "selected": i == j,
        }
        for i, b in enumerate(admissible)
    ]
    return {
        "beta": admissible[j],
        "screen_ndcg": float(ndcg[j]),
        "candidates": admissible,
    }, rows


def radius_path(coords, scores, radii):
    path = []
    for cap in radii:
        use = [i for i, (a, c, _) in enumerate(coords) if max(abs(a), abs(c)) <= cap]
        grid = [coords[i] for i in use]
        chosen = winners(grid, scores[use])
        for family in ("degree_null", "plus_observed_residual"):
            a, c, b = chosen[family]
            bset = [v for x, z, v in grid if x == a and z == c]
            path.append(
                {
                    "cap": cap,
                    "family": family,
                    "a": a,
                    "c": c,
                    "b": b,
                    "background_at_cap": max(abs(a), abs(c)) == cap,
                    "b_at_background_grid_edge": None
                    if family == "degree_null"
                    else b in (min(bset), max(bset)),
                    "screen_ndcg100": scores[use[grid.index((a, c, b))]],
                }
            )
    return path


def plateau(path, caps):
    values = {(r["family"], r["cap"]): r["screen_ndcg100"] for r in path}
    return {
        family: bool(
            max(values[family, b] - values[family, a] for a, b in pairwise(caps))
            <= 0.0002
        )
        for family in ("degree_null", "plus_observed_residual")
    }


class CompactScores:
    """Every omitted cold candidate has at least k earlier eligible cold peers.

    All cold items have zero in all four coordinates. Keep enough early cold
    IDs to cover even the user with the most masked cold inputs. Restore each
    user's ideal DCG from their complete target count.
    """

    def __init__(self, sc, fold, table, scale, k):
        self.k = k
        cold = np.flatnonzero(sc.freq == 0)
        cold_history = fold.h[:, cold].getnnz(axis=1)
        self.cols = np.sort(np.r_[sc.warm, cold[: k + max(cold_history)]])
        self.hw = fold.h[:, sc.warm].tocsr()
        self.h = fold.h[:, self.cols].tocsr()
        self.y = fold.y[:, self.cols].tocsr()
        self.relevant = fold.y.getnnz(axis=1)
        self.omitted_eligible = (
            fold.h.shape[1]
            - len(self.cols)
            - fold.h.getnnz(axis=1)
            + self.h.getnnz(axis=1)
        )
        self.positive = sc.positive[sc.warm][:, self.cols].tocsr()
        self.negative = sc.negative[sc.warm][:, self.cols].tocsr()
        self.sc, self.table, self.scale = sc, table, scale
        self.warm_at = np.searchsorted(self.cols, sc.warm)
        self.discount = 1 / np.log2(np.arange(k) + 2)
        self.ideal = np.r_[0, self.discount.cumsum()]

    def features(self, lo, hi):
        sc, hw = self.sc, self.hw[lo:hi]
        p = (hw @ self.positive).toarray(order="C")
        m = (hw @ self.negative).toarray(order="C")
        e = (hw @ sc.octave_hist.T).toarray() @ sc.mean[:, self.cols]
        profile = (hw @ sc.degree_hist.T).toarray()

        def project(scale):
            value = np.zeros_like(p)
            g = profile @ np.asarray(scale * self.table, dtype=np.float32)
            value[:, self.warm_at] = g[:, sc.codes]
            return value

        y = self.y[lo:hi].toarray().astype(np.int8)
        y[self.h[lo:hi].nonzero()] = -2
        return p, m, np.ascontiguousarray(e), project(1.0), project(self.scale), y

    def finite(self, coords):
        """The original float32 kernel and tie order, correcting for all true targets."""
        ks = np.array([self.k], np.int32)
        out = np.empty((len(self.relevant), len(coords)), dtype=np.float64)
        groups = [
            (a, np.asarray([i for i, r in enumerate(coords) if r[0] == a]))
            for a in sorted({r[0] for r in coords})
        ]
        for lo in range(0, len(out), 32):
            hi = min(lo + 32, len(out))
            p, m, e, _, scaled, y = self.features(lo, hi)
            residual = np.ascontiguousarray(m - e)
            totals = self.ideal[np.minimum(self.k, (y == 1).sum(1))]
            factor = totals / self.ideal[np.minimum(self.k, self.relevant[lo:hi])]
            for a, ids in groups:
                coefficients = np.array([coords[i][1:] for i in ids], np.float32)
                base = np.ascontiguousarray(p + np.float32(a) * e)
                rank = rank_block(
                    self.sc.kernel, base, scaled, residual, y, coefficients, ks
                )
                out[lo:hi, ids] = rank[:, :, 0, 0] * factor[:, None]
        return out.mean(0)

    def limits(self, coords, *, per_user=False):
        """Pure background ties by ID; finite-ray limit breaks them by positive evidence."""
        n = len(self.relevant)
        totals = np.zeros((2, len(coords)), float)
        ties = np.zeros((2, len(coords)), np.int64)
        events = np.empty((2, len(coords), n)) if per_user else None
        for lo in range(0, n, 32):
            p, m, e, _, scaled, labels = self.features(lo, min(lo + 32, n))
            for local, y in enumerate(labels):
                u = lo + local
                valid = np.flatnonzero(y != -2)
                ph = p[local, valid].astype(np.float64)
                eh, sh = (
                    e[local, valid].astype(np.float64),
                    scaled[local, valid].astype(np.float64),
                )
                rh = (m[local, valid] - e[local, valid]).astype(np.float64)
                for j, (a, c, b) in enumerate(coords):
                    gh = a * eh + c * sh + b * rh
                    boundary = np.partition(gh, len(gh) - self.k)[-self.k]
                    strict = np.flatnonzero(gh > boundary)
                    equal = np.flatnonzero(gh == boundary)
                    need = self.k - len(strict)
                    left = equal[:need]
                    right = equal[np.argsort(-ph[equal], kind="stable")[:need]]
                    for which, use in enumerate((left, right)):
                        pool = np.r_[strict, use]
                        if which == 0:
                            order = np.lexsort((valid[pool], -gh[pool]))
                            extent = len(equal) + (
                                self.omitted_eligible[u] if boundary == 0 else 0
                            )
                        else:
                            order = np.lexsort((valid[pool], -ph[pool], -gh[pool]))
                            edge_p = ph[right[-1]]
                            extent = np.count_nonzero(ph[equal] == edge_p)
                            if edge_p == 0 and boundary == 0:
                                extent += self.omitted_eligible[u]
                        top = valid[pool[order]]
                        score = (
                            (y[top] == 1)
                            @ self.discount
                            / self.ideal[min(self.relevant[u], self.k)]
                        )
                        totals[which, j] += score
                        if per_user:
                            events[which, j, u] = score
                        ties[which, j] += extent
        return (events if per_user else totals / n), ties / n

    def screen_rms(self, beta):
        # Candidate-centered residual; omitted cold residuals are exactly zero
        # but count towards each user's mean and the total number of eligible pairs.
        total = energy = reference_energy = 0.0
        for lo in range(0, len(self.relevant), 32):
            hi = min(lo + 32, len(self.relevant))
            _, m, _, native, _, labels = self.features(lo, hi)
            res = (m.astype(np.float64) - native).astype(np.float64)
            res[labels == -2] = 0.0
            ref = native.astype(np.float64)
            ref[labels == -2] = 0.0
            count = np.sum(labels != -2, axis=1) + self.omitted_eligible[lo:hi]
            energy += np.sum((res * res).sum(1) - res.sum(1) ** 2 / count)
            reference_energy += np.sum((ref * ref).sum(1) - ref.sum(1) ** 2 / count)
            total += count.sum()
        rms = float(np.sqrt(max(energy, 0) / total))
        return {
            "eligible_pairs": int(total),
            "native_residual_centered_rms": rms,
            "native_reference_centered_rms": float(
                np.sqrt(max(reference_energy, 0) / total)
            ),
            "selected_perturbation_centered_rms": abs(beta) * rms,
        }
