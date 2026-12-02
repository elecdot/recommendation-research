"""Fuse, keep separate, or spend a residual code on a layer contrast."""

from dataclasses import asdict, dataclass
from functools import lru_cache
from itertools import product

import numpy as np

from codec import BY_RATE, Table, packet, score_packet
from ranking import ROT, calibration_scores, dot_at


@dataclass(frozen=True)
class Spec:
    basis: str
    k1: str
    k2: str = ""
    mix: float = 0
    gamma: float = 0
    rotate: int = 0

    @property
    def family(self):
        if self.basis == "single" or (self.basis == "residual" and self.gamma == 0):
            return "fused"
        return "layer"

    def json(self):
        return asdict(self)


def specifications(rate):
    for rot, mix, kind in product((0, 1), (0, -0.5, 0.5, -1, 1), BY_RATE[rate]):
        yield Spec("single", kind, mix=mix, rotate=rot)
    allocations = [(12, 12)] if rate == 24 else [(24, 24), (36, 12), (12, 36)]
    for r1, r2 in allocations:
        families = list(dict.fromkeys([(BY_RATE[r1][0], BY_RATE[r2][0]),
                                       (BY_RATE[r1][1], BY_RATE[r2][1]),
                                       (BY_RATE[r1][-1], BY_RATE[r2][-1])]))
        for (k1, k2), rot in product(families, (0, 1)):
            for basis in ("parity", "contrast"):
                yield Spec(basis, k1, k2, rotate=rot)
            for gamma in (0, -0.35, 0.35, -1, 1):
                yield Spec("residual", k1, k2, gamma=gamma, rotate=rot)


class Builder:
    def __init__(self, model):
        self.model = model
        # Per-checkpoint caches, independent of calibration or held-out labels.
        self.space = lru_cache(maxsize=2)(self._space)
        self.table = lru_cache(maxsize=8)(self._table)

    def _space(self, rot):
        arrays = self.model.up, self.model.ud, self.model.ip, self.model.idiff
        return tuple(x @ ROT for x in arrays) if rot else arrays

    def _table(self, source, kind, mix, gamma, rot, first_kind):
        _, _, ip, contrast = self.space(rot)
        if source == "mean":
            values = ip + mix * contrast
        elif source == "contrast":
            values = contrast
        elif source == "residual":
            first = self.table("mean", first_kind, mix, 0, rot, "")[1]
            values = ip + mix * contrast - first + gamma * contrast
        else:
            raise ValueError(source)
        tab = Table.build(values, kind)
        return tab, tab.vectors()

    def materialize(self, spec):
        rot = spec.rotate
        if spec.basis == "parity":
            return [self.table("mean", spec.k1, 1, 0, rot, ""),
                    self.table("mean", spec.k2, -1, 0, rot, "")]
        first = self.table("mean", spec.k1, spec.mix, 0, rot, "")
        if spec.basis == "single":
            return [first]
        if spec.basis == "contrast":
            return [first, self.table("contrast", spec.k2, 0, 0, rot, "")]
        return [first, self.table("residual", spec.k2, spec.mix, spec.gamma, rot, spec.k1)]

    def features(self, view, spec):
        up, ud, _, _ = self.space(spec.rotate)
        feats = np.zeros((4, *view.ids.shape), dtype=np.float32)
        for j, (_, item) in enumerate(self.materialize(spec)):
            for k, user in enumerate((up, ud)):
                feats[2*j+k] = dot_at(user[view.users], item, view.ids)
        return feats

    def score(self, view, spec, coeff, verify=True):
        up, ud, _, _ = self.space(spec.rotate)
        up, ud = up[view.users], ud[view.users]
        coeff = np.asarray(coeff, dtype=np.float32)[view.groups]
        materials = self.materialize(spec)
        scores = np.zeros(view.ids.shape, dtype=np.float32)
        queries = []
        for j, (_, table) in enumerate(materials):
            query = coeff[:, 2*j, None]*up + coeff[:, 2*j+1, None]*ud
            if len(materials) == 2:
                query = query.astype(np.float16).astype(np.float32)
            queries.append(query)
            scores += dot_at(query, table, view.ids)
        row = min(3, len(view.users)-1)
        blob = packet(view.ids[row], [q[row] for q in queries], [t[0] for t in materials])
        if verify:
            ids, decoded = score_packet(blob)
            np.testing.assert_array_equal(ids, view.ids[row])
            np.testing.assert_allclose(decoded, scores[row], atol=3e-5, rtol=2e-5)
        return scores, len(blob)


def stored_weights(basis, parameters):
    """Map (a,b,c) from the mean/contrast basis to the transmitted channels."""
    p = np.atleast_2d(parameters)
    a, b, c = p.T
    if basis == "parity":
        return np.column_stack((1+b, a+c, 1-b, a-c)).astype(np.float32)/2
    return np.column_stack((np.ones(len(a)), a, b, c)).astype(np.float32)


def tune(view, features, basis):
    axis = [0., -0.5, 0.5, -1., 1.]
    if basis == "single":
        params = np.array([(a, 0, 0) for a in [*axis, -2, 2]])
    else:
        tail = [1., 0., 0.5, 1.5, 2.] if basis == "residual" else axis
        params = np.array(list(product(axis, tail, axis)))
    coeff = stored_weights(basis, params)
    quality = calibration_scores(view, features, coeff)
    # Refine around both the global and the three degree-specific optima.
    starts = np.unique(params[quality.argmax(axis=0)], axis=0)
    refined = set()
    for start in starts:
        for dim in range(1 if basis == "single" else 3):
            for shift in (-0.25, 0.25, -1, 1):
                proposal = start.copy()
                proposal[dim] += shift
                refined.add(tuple(proposal))
    fine = stored_weights(basis, sorted(refined))
    coeff = np.concatenate((coeff, fine))
    quality = np.vstack((quality, calibration_scores(view, features, fine)))
    best = quality.argmax(axis=0)
    global_rule = np.repeat(coeff[best[:1]], 3, axis=0)
    per_group = coeff[best[1:]]
    group_sizes = np.bincount(view.groups, minlength=3)
    stratified = np.average(quality[best[1:], np.arange(1, 4)], weights=group_sizes)
    return [(float(quality[best[0], 0]), global_rule),
            (float(stratified), per_group)]
