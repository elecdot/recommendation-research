"""Post hoc account of the exact added coefficient mass, by target popularity band."""

from banks import context as sparse_context

# isort: split
import numpy as np
from alternatives import mass_by_cell
from common import OUT
from context import context
from scipy.stats import spearmanr
from study import write_rows
from supplement import CORRECTED, make
from utility import BUCKETS


def compute(ctx):
    sc = ctx.sc
    d = sc.freq.astype(float)
    branch = make(ctx, CORRECTED, None)
    group = branch.groups
    table = group.table
    size, excluded = mass_by_cell(sc, group.codes, sc.positive)
    # Work on the nonzero conditional means. Empty cells have zero M contribution.
    mass = np.zeros(len(d))
    predicted = np.zeros(len(d))
    observed = np.asarray((-branch.explicit).T @ d).ravel()
    empirical = np.asarray(sc.negative.T @ d).ravel()
    cells = 0
    for g, (a, b) in enumerate(zip(table.indptr[:-1], table.indptr[1:])):
        if a == b:
            continue
        items = table.indices[a:b]
        w = size[g] - np.where(group.codes[items] == g, d[items], 0.0)
        delta = excluded[g, items].toarray().ravel()
        assert np.all(w > delta)
        L = table.data[a:b].astype(float) * (w - delta)
        odds = delta / (w - delta)
        mass[items] += L
        predicted[items] += odds * L
        cells += len(L)
    np.testing.assert_allclose(mass, empirical, rtol=1.0e-6, atol=1.0e-12)
    np.testing.assert_allclose(predicted, observed, rtol=1.0e-9, atol=1.0e-12)
    bands = np.searchsorted([1, 2, 4, 8, 16, 32, 64, 128], d, side="right")
    warm = d > 0
    exposed = empirical > 0
    factor = np.divide(observed, empirical, out=np.zeros_like(observed), where=exposed)
    summary = {
        "dataset": ctx.name,
        "items": len(d),
        "warm": int(warm.sum()),
        "nonzero_means": cells,
        "added_over_M": observed.sum() / empirical.sum(),
        "correlation_with_amount": spearmanr(d[warm], observed[warm]).statistic,
        "correlation_with_ratio": spearmanr(d[exposed], factor[exposed]).statistic,
        "high_items": (d >= 32).sum() / warm.sum(),
        "M_high": empirical[d >= 32].sum() / empirical.sum(),
        "added_high": observed[d >= 32].sum() / observed.sum(),
    }
    rows = []
    for i, label in enumerate(BUCKETS):
        m = bands == i
        base = empirical[m].sum()
        gain = observed[m].sum()
        rows.append(
            {
                "dataset": ctx.name,
                "bin": label,
                "items": int(m.sum()),
                "base": base,
                "extra": gain,
                "added_share": gain / observed.sum(),
                "base_share": base / empirical.sum(),
                "ratio": gain / base if base > 0 else "",
            }
        )
    return summary, rows


if __name__ == "__main__":
    all_stats, all_rows = [], []
    for platform in ("fsq", "bright", "yelp", "transfer"):
        stat, rows = compute(context(platform) if platform != "transfer" else sparse_context())
        all_stats.append(stat)
        all_rows.extend(rows)
        print(platform, stat, flush=True)
    write_rows(OUT / "posthoc/positive-transfer.csv", all_stats)
    write_rows(OUT / "posthoc/positive-bands.csv", all_rows)
