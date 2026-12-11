"""Small independent oracles for signed budgets, degree-cell orientation and catalog ranking."""

from fractions import Fraction

import numpy as np
from movie_density import budgets, degree_tables, empirical_levels, threshold
from movie_density_rank import (
    CompactScores,
    direct_native,
    plateau,
    radius_path,
    winners,
)
from movie_density_reserve import interaction
from ranking import Fold, Scorer
from scipy import sparse


def check_budgets():
    assert list(budgets(4208).values()) == [
        107774,
        177031,
        354061,
        708122,
        1416244,
        3144885,
    ]
    assert budgets(2, {"half": Fraction(1, 4)}) == {"half": 1}
    try:
        threshold(np.array([1.0, 1.0]), 3)
    except ValueError:
        pass
    else:
        raise AssertionError("A strictly negative budget must not be filled with zeros")
    rng = np.random.default_rng(55122)
    n = 51
    weight = rng.integers(-12, 12, size=(n, n)).astype(np.float32)  # source-by-target
    np.fill_diagonal(weight, 0)
    group = np.arange(n) % 7
    levels = {
        "low": Fraction(1, 100),
        "middle": Fraction(1, 16),
        "high": Fraction(1, 5),
    }
    counts = budgets(n, levels)
    means, records = degree_tables(
        ((j, np.ascontiguousarray(weight.T[j : j + 5])) for j in range(0, n, 5)),
        group,
        levels,
    )
    high_cut = np.sort(-weight[weight < 0])[-counts["high"]]
    archived = weight.copy()
    archived[(archived < 0) & (archived > -high_cut)] = 0
    previous = np.zeros_like(weight, dtype=bool)
    for name, bank, row in empirical_levels(sparse.csr_matrix(archived), n, levels):
        cut = np.sort(-weight[weight < 0])[-counts[name]]
        keep = weight <= -cut
        assert (
            np.all(keep[previous])
            and cut == row["threshold"] == records[name]["threshold"]
        )
        expected = np.where(weight > 0, weight, np.where(keep, weight, 0))
        np.testing.assert_array_equal(bank.toarray(), expected)
        raw_mag = np.maximum(-weight.astype(float), 0)
        archived_mag = np.maximum(-archived.astype(float), 0)
        assert archived_mag.sum() < raw_mag.sum()
        np.testing.assert_allclose(row["archived_high_negative_l1"], archived_mag.sum())
        np.testing.assert_allclose(row["negative_mass"], raw_mag[keep].sum())
        np.testing.assert_allclose(
            row["fraction_of_archived_high_negative_l1"],
            raw_mag[keep].sum() / archived_mag.sum(),
        )
        np.testing.assert_allclose(
            row["fraction_of_archived_high_negative_l2_squared"],
            (raw_mag[keep] ** 2).sum() / (archived_mag**2).sum(),
        )
        np.testing.assert_allclose(
            records[name]["fraction_of_unpruned_reference_negative_l1"],
            raw_mag[keep].sum() / raw_mag.sum(),
        )
        assert (
            row["retained_negative"]
            == records[name]["retained_negative"]
            == int(keep.sum())
        )
        assert (
            row["retained_negative"] > row["requested_negative"]
        )  # tie-straddling boundaries
        for i in range(7):
            for j in range(7):
                pairs = (
                    (group[:, None] == i)
                    & (group[None, :] == j)
                    & ~np.eye(n, dtype=bool)
                )
                value = (
                    np.where(keep & pairs, -weight, 0).sum(dtype=np.float64)
                    / pairs.sum()
                )
                np.testing.assert_allclose(means[name][i, j], value, atol=1e-14)
        assert not np.array_equal(means[name], means[name].T)
        previous = keep


def check_ranking():
    rng = np.random.default_rng(91094)
    n, k, users = 90, 5, 12
    warm = np.arange(1, 60, 3)  # interleave warm and cold catalog tie IDs
    train = np.zeros((22, n), np.float32)
    for j in warm:
        train[rng.choice(len(train), 1 + j % 11, replace=False), j] = 1
    w = np.zeros((n, n), np.float32)
    w[np.ix_(warm, warm)] = rng.integers(-10, 12, size=(len(warm), len(warm))) / 8
    np.fill_diagonal(w, 0)
    sc = Scorer(sparse.csr_matrix(train), sparse.csr_matrix(w))
    h, y = np.zeros((users, n), np.float32), np.zeros((users, n), np.float32)
    for i in range(users):
        selected = rng.choice(n, 22, replace=False)
        h[i, selected[:5]] = 1
        y[i, selected[5:]] = 1
    h[0], y[0] = 0, 0
    h[0, [3, 5, 6, 8, 9]] = 1
    y[0, [0, 76, 78, 80, 88]] = 1  # top IDs and deliberately omitted true targets
    h, y = sparse.csr_matrix(h), sparse.csr_matrix(y)
    empty = sparse.csr_matrix(h.shape, dtype=np.float32)
    fold = Fold(h, y, empty, empty, np.arange(users))
    table = rng.integers(0, 8, size=(len(sc.degree), len(sc.degree))) / 8
    scale = 0.75
    compact = CompactScores(sc, fold, table, scale, k)
    coords = [
        (0, 0, 0),
        (0.75, -0.75, 0),
        (0.75, -1, 0.25),
        (128, -64, -8),
        (-2, 1, 1.75),
    ]
    full = sc.evaluate(fold, table, scale, coords, [k])[:, :, 0].mean(0)
    np.testing.assert_allclose(compact.finite(coords), full, rtol=0, atol=2e-15)
    limits = [(0, 0, 0), (0.5, -1, 0.25), (-0.5, 0.25, 1), (1, 0, 0)]
    scored, tie_rows = compact.limits(limits, per_user=True)
    ref = np.empty_like(scored)
    ties = np.zeros_like(scored)
    p, m, e, native, z, _ = compact.features(0, users)
    native_amp = []
    degree = (0.75, -0.75, 0.0)
    b_values = [-2.0, 0.0, 0.25, 2.0]
    direct, direct_rows = direct_native(
        sc,
        fold,
        table,
        scale,
        [(*degree[:2], b) for b in b_values] + [(0.0, 0.0, 128.0)],
        degree,
        k,
    )
    assert (
        direct["candidates"] == b_values
    )  # the 128 from another raw background is ineligible
    direct_oracle = []
    for u in range(users):
        hist, target = h[u].indices, y[u].indices
        elig = np.setdiff1d(np.arange(n), hist)
        p0, m0, e0, z0, nu = [np.zeros(n) for _ in range(5)]
        for long, short in zip((p0, m0, e0, z0, nu), (p, m, e, z, native), strict=True):
            long[compact.cols] = short[u]
        amp = m0[elig] - nu[elig]
        native_amp.append(amp - np.mean(amp))
        base = p0.astype(np.float32) + np.float32(degree[0]) * e0.astype(np.float32)
        base += np.float32(degree[1] * scale) * nu.astype(np.float32)
        r0 = m0.astype(np.float32) - nu.astype(np.float32)
        direct_oracle.append(
            [
                np.isin(
                    elig[
                        np.argsort(-(base + np.float32(b) * r0)[elig], kind="stable")[
                            :k
                        ]
                    ],
                    target,
                )
                @ compact.discount
                / compact.ideal[min(k, len(target))]
                for b in b_values
            ]
        )
        for j, (a, c, b) in enumerate(limits):
            g = (
                a * e0
                + c * z0
                + b * (m0.astype(np.float32) - e0.astype(np.float32)).astype(np.float64)
            )
            for mode in (0, 1):
                order = np.lexsort(
                    (elig, -g[elig]) if mode == 0 else (elig, -p0[elig], -g[elig])
                )
                top = elig[order[:k]]
                ref[mode, j, u] = (
                    np.isin(top, target)
                    @ compact.discount
                    / compact.ideal[min(k, len(target))]
                )
                same = g[elig] == g[top[-1]]
                if mode:
                    same &= p0[elig] == p0[top[-1]]
                ties[mode, j, u] = same.sum()
    np.testing.assert_allclose(scored, ref, rtol=0, atol=2e-15)
    means = np.mean(direct_oracle, axis=0)
    np.testing.assert_allclose(
        [r["screen_ndcg"] for r in direct_rows], means, rtol=0, atol=2e-15
    )
    selected_index = max(
        range(len(b_values)), key=lambda i: (means[i], -abs(b_values[i]))
    )
    assert direct["beta"] == b_values[selected_index]
    np.testing.assert_allclose(tie_rows, ties.mean(2))
    assert np.any(scored[0] != scored[1])  # p=0 tie and finite-ray tie differ
    want = np.sqrt(np.mean(np.concatenate(native_amp) ** 2))
    amp_check = compact.screen_rms(-2)
    np.testing.assert_allclose(
        amp_check["native_residual_centered_rms"], want, rtol=1e-12
    )
    np.testing.assert_allclose(
        amp_check["selected_perturbation_centered_rms"], 2 * want, rtol=1e-12
    )
    tie = winners([(-1, 0, 0), (1, 0, 0), (1, -1, 1)], [0.4, 0.4, 0.4])
    assert tie["degree_null"] == tie["plus_observed_residual"] == (-1, 0, 0)
    wider = [
        (1, 0, 0),
        (1, 0, 1),
        (32, 0, 0),
        (64, 0, 0),
        (128, 0, 0),
        (32, 0, 1),
        (64, 0, 1),
        (128, 0, 1),
    ]
    path = radius_path(
        wider,
        np.array([0.2, 0.201, 0.201, 0.2011, 0.20125, 0.202, 0.2024, 0.20245]),
        (32, 64, 128),
    )
    assert plateau(path, (32, 64, 128)) == {
        "degree_null": True,
        "plus_observed_residual": False,
    }
    mix = interaction(
        (np.arange(7) / 10, np.arange(7) / 12), (np.arange(7) / 8, np.arange(7) / 7)
    )
    a, b = mix["low_gain_minus_high_gain"]
    np.testing.assert_allclose(
        b - a,
        (np.arange(7) / 12 - np.arange(7) / 10) - (np.arange(7) / 7 - np.arange(7) / 8),
    )


if __name__ == "__main__":
    check_budgets()
    check_ranking()
    print(
        "Fixture passed: negative-only ties, orientation, nested supports, full-catalog NDCG, "
        "both limit orders, residual amplitude, deterministic selection and paired interaction."
    )
