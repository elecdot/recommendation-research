"""Expose only training and development cohorts to score construction and tuning."""

from dataclasses import dataclass

import numpy as np
from common import OUT, load, yelp_bank, yelp_cohorts, yelp_train
from compact import Encoder
from external_fit import fetch, reference_table
from geo_cohorts import load_cohort, training
from ranking import Scorer, load_fold, subset
from tables import GroupTable, degree_reference, item_classes, market_reference
from worlds import RESULT, checked_length

TASKS = ("yelp", "fsq", "bright")


def base_data(name):
    return yelp_train() if name == "yelp" else training(name)


def training_model(name, ridge=256):
    if name != "yelp":
        return fetch(name, ridge)
    if ridge == 256:
        return yelp_bank()
    from nulls import DATA
    from scipy import sparse

    archived = DATA / f"selected-ridge-{ridge}-p01.npz"
    if archived.exists():
        return sparse.load_npz(archived).tocsr()
    from common import CACHE
    from nulls import fit_bank

    path = CACHE / "yelp" / f"bank-{ridge}.npz"
    if not path.exists():
        bank, _ = fit_bank(yelp_train()[0], ridge)
        sparse.save_npz(path, bank)
    return sparse.load_npz(path).tocsr()


def development(name, role):
    if role not in ("screen", "validation"):
        raise ValueError("Select a development cohort")
    if name != "yelp":
        return load_cohort(name, role)
    screen, held = yelp_cohorts()
    if role == "screen":
        return screen
    from nulls import DATA

    all_rows = load_fold(DATA, "val")
    extra = np.setdiff1d(all_rows.sample, np.union1d(screen.sample, held.sample))
    assert len(extra) == 2048
    return subset(all_rows, extra)


@dataclass
class Context:
    name: str
    encoder: Encoder
    degree: np.ndarray
    scale: float
    background: tuple

    @property
    def sc(self):
        return self.encoder.sc

    @property
    def market(self):
        return self.encoder.market

    def null(self):
        if self.name == "yelp":
            return market_reference(self.sc.freq, self.market, checked_length("training"))
        codes = item_classes(self.sc.freq, self.market)[0]
        return GroupTable(codes, reference_table(self.name, "market"), True)


def context(name):
    x, market = base_data(name)
    sc = Scorer(x, training_model(name))
    if name == "yelp":
        d = degree_reference(sc)
        record = load(RESULT / "screen/00-pilot.json")
    else:
        d = reference_table(name, "degree")
        record = load(OUT / name / "background.json")
    a, c, _ = record["selection"]["primary"]["degree"]
    scale = sc.scale(d)
    np.testing.assert_allclose(scale, record["scale"], rtol=1e-10)
    return Context(name, Encoder(name, x, sc, market), d, scale, (a, c * scale))


def features(ctx, fold):
    """Yield native score components computed in the same order as the range audit."""
    from range_rank import components

    offset = 0
    for p, e, _, _, y, m, d in components(ctx.sc, fold, ctx.degree, ctx.scale):
        h = fold.h[offset : offset + len(p)]
        a, c = ctx.background
        yield h, y, p, e, d, m, p + np.float32(a) * e + np.float32(c) * d
        offset += len(p)
