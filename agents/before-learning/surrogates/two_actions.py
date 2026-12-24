"""Construct and certify a finite two-action audit. All data are synthetic.

Each source (target) measurement is on a fresh, uniformly randomized action.
Multiply the binary sign by +1 for action 1 and -1 for action 2. Only the
two resulting counts of positive signs are used. See README.md for the model.
"""

import argparse
from fractions import Fraction
from functools import lru_cache
from math import ceil, comb, floor, isqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


def choose(n: int, k: int) -> int:
    return comb(n, k) if 0 <= k <= n else 0


def folded_counts(n: int) -> np.ndarray:
    """Scaled P(folded positives | forced positives), scale 2**n."""
    rows = np.zeros((n + 1, n // 2 + 1), dtype=object)
    for forced in range(n + 1):
        for observed in range(forced, n + 1):
            folded = min(observed, n - observed)
            rows[forced, folded] += 2**forced * comb(n - forced, observed - forced)
    assert all(total == 2**n for total in rows.sum(axis=1))
    return rows


@lru_cache(maxsize=4)
def certificate_matrix(direct: int, product: int, extra: int, transpose: bool):
    """Exact Bernstein coefficients for E[score] at sign means (a, a*b).

    Return integer rows, row denominators, and coefficients of a²(1-b)²
    over a common denominator. With transpose=True score indexing is (ab,a).
    The square is [0,1] x [0,1]. The coefficient system may be conservative.
    """
    d, r = direct, product
    p = d + r
    na, nb = p + extra, r + extra
    assert d >= 1 and r >= 1 and min(na, nb) >= 2
    fd, fr = folded_counts(d), folded_counts(r)
    count = fd.shape[1] * fr.shape[1]
    # h successes in na Bernoulli(a) trials, b flags in the first r
    # Bernoulli(b) trials. Of the d direct signs force u positive, and
    # of the r product signs force v positive. Others are fair.
    unraised = np.empty((na + 1, r + 1, count), dtype=object)
    for h in range(na + 1):
        for b in range(r + 1):
            weights = np.array(
                [
                    [
                        comb(d, u) * comb(b, v) * choose(na - d - b, h - u - v)
                        for v in range(b + 1)
                    ]
                    for u in range(d + 1)
                ],
                dtype=object,
            )
            joint = fd.T @ weights @ fr[: b + 1]
            unraised[h, b] = (joint.T if transpose else joint).ravel()
    # Condition also on the total k successes in nb Bernoulli(b) trials.
    elevate = np.array(
        [
            [comb(r, b) * choose(extra, k - b) for b in range(r + 1)]
            for k in range(nb + 1)
        ],
        dtype=object,
    )
    rows = (elevate @ unraised).reshape(-1, count)
    den = np.array(
        [
            comb(na, h) * comb(nb, k) * 2**p
            for h in range(na + 1)
            for k in range(nb + 1)
        ],
        dtype=object,
    )
    assert np.array_equal(rows.sum(axis=1), den)
    penalty = np.array(
        [
            h * (h - 1) * (nb - k) * (nb - k - 1)
            for h in range(na + 1)
            for k in range(nb + 1)
        ],
        dtype=object,
    )
    return rows, den, penalty, na * (na - 1) * nb * (nb - 1)


def optimize(t: int, s: int, extra: int, people: int, scale: int) -> tuple[int, ...]:
    """Choose a candidate score in floating point. No bound relies on LP accuracy."""
    a, da, _, _ = certificate_matrix(t, s, extra, False)
    b, db, loss, loss_den = certificate_matrix(s, t, extra, True)
    a = np.asarray(a, dtype=float) / np.asarray(da, dtype=float)[:, None]
    b = np.asarray(b, dtype=float) / np.asarray(db, dtype=float)[:, None]
    loss = np.asarray(loss, dtype=float) / loss_den
    n = a.shape[1]
    # Variables are score, upper bound under the null, min score, max score.
    rows = np.zeros((2 * len(a) + len(b) + 2 * n, n + 3))
    rows[: len(a), :n] = a
    rows[: len(a), n] = -1
    rows[len(a) : 2 * len(a), :n] = -a
    rows[2 * len(a) : -2 * n, :n] = -b
    rows[-2 * n : -n, :n] = -np.eye(n)
    rows[-2 * n : -n, n + 1] = 1
    rows[-n:, :n] = np.eye(n)
    rows[-n:, n + 2] = -1
    objective = np.zeros(n + 3)
    objective[-3:] = [1, -(6 / people) ** 0.5, (6 / people) ** 0.5]
    result = linprog(
        objective,
        A_ub=rows,
        b_ub=np.concatenate([np.zeros(2 * len(a)), -loss, np.zeros(2 * n)]),
        bounds=(None, None),
        method="highs",
    )
    if not result.success:
        raise RuntimeError(result.message)
    return tuple(round(float(z) * scale) for z in result.x[:n])


def certify(
    score: tuple[int, ...], t: int, s: int, extra: int, people: int, scale: int
) -> dict[str, Fraction]:
    """Use exact integer arithmetic, valid even for a suboptimal score."""
    q = np.array(score, dtype=object)
    a, da, _, _ = certificate_matrix(t, s, extra, False)
    b, db, loss, loss_den = certificate_matrix(s, t, extra, True)
    null = [Fraction(v, z * scale) for v, z in zip(a @ q, da, strict=True)]
    alt = [
        Fraction(v, z * scale) - Fraction(g, loss_den)
        for v, z, g in zip(b @ q, db, loss, strict=True)
    ]
    slack = min(min(null), min(alt))
    cap = max(null)
    span = Fraction(max(score) - min(score), scale)
    # ln(20) < 3, so each one-sided error is below 0.05.
    precision = 10**12
    padding = Fraction(isqrt((3 * precision**2) // (2 * people)) + 1, precision)
    assert 2 * people * padding**2 >= 3
    threshold = Fraction(ceil((cap + span * padding) * 10**8), 10**8)
    separation = threshold - slack + span * padding
    return dict(
        cap=cap,
        slack=slack,
        span=span,
        threshold=threshold,
        separation=separation,
    )


def compare_histogram(
    weights: tuple[int, ...],
    histogram: tuple[int, ...],
    people: int,
    scale: int,
    threshold: Fraction,
) -> tuple[Fraction, bool]:
    """Each person's two folded counts index one cell. Preselect the score table."""
    if len(weights) != len(histogram) or min(histogram) < 0 or sum(histogram) != people:
        raise ValueError("expected a nonnegative folded histogram totaling --people")
    total = sum(w * count for w, count in zip(weights, histogram, strict=True))
    mean_score = Fraction(total, people * scale)
    return mean_score, mean_score > threshold


def verify_coefficients(t: int, s: int, extra: int, score: tuple[int, ...]) -> None:
    """Check every coefficient by power expansion and direct degree elevation."""

    def powers(n):
        # Power coefficients of C(n,i) (1+x)^i (1-x)^(n-i).
        return np.array(
            [
                [
                    comb(n, i)
                    * sum(
                        choose(i, k) * choose(n - i, j - k) * (-1) ** (j - k)
                        for k in range(j + 1)
                    )
                    for j in range(n + 1)
                ]
                for i in range(n + 1)
            ],
            dtype=object,
        )

    def elevate(n, degree):
        # Monomial x^j has Bernstein coefficient C(h,j)/C(n,j) at h.
        # Multiplying each row by C(n,h) leaves integers only.
        return np.array(
            [
                [choose(n - j, h - j) for j in range(degree + 1)]
                for h in range(n + 1)
            ],
            dtype=object,
        )

    q = np.array(score, dtype=object).reshape(t // 2 + 1, s // 2 + 1)
    full = np.array(
        [
            [q[min(i, t - i), min(j, s - j)] for j in range(s + 1)]
            for i in range(t + 1)
        ],
        dtype=object,
    )
    coefficients = powers(t).T @ full @ powers(s)
    assert not coefficients[1::2, :].any() and not coefficients[:, 1::2].any()
    for transposed, d, r in [(False, t, s), (True, s, t)]:
        mat, den, loss, loss_den = certificate_matrix(d, r, extra, transposed)
        na, nb = d + r + extra, r + extra
        ab = np.zeros((d + r + 1, r + 1), dtype=object)
        for i in range(t + 1):
            for j in range(s + 1):
                ab[i + j, i if transposed else j] += coefficients[i, j]
        direct = elevate(na, d + r) @ ab @ elevate(nb, r).T
        assert np.array_equal(direct.ravel(), mat @ q.ravel())
        squared = np.outer(elevate(na, 2)[:, 2], elevate(nb, 2) @ [1, -2, 1])
        assert np.array_equal(squared.ravel() * loss_den * 2 ** (d + r), loss * den)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--people", type=int, default=10000)
    parser.add_argument("--source", type=int, default=8)
    parser.add_argument("--target", type=int, default=2)
    parser.add_argument("--extra", type=int, default=32)
    parser.add_argument("--save", type=Path, help="write integer weights, no raw data")
    parser.add_argument("--verify", type=Path, help="certify saved weights, bypass LP")
    parser.add_argument(
        "--histogram",
        type=Path,
        help="folded counts in weight-table order from an independent randomized audit",
    )
    args = parser.parse_args()
    n, t, s, extra = args.people, args.source, args.target, args.extra
    if min(n, t, s, extra) < 1:
        parser.error("all sizes must be positive")
    scale = 10**8
    if args.verify:
        weights = tuple(int(v) for v in args.verify.read_text().split())
    else:
        weights = optimize(t, s, extra, n, scale)
    if len(weights) != (t // 2 + 1) * (s // 2 + 1):
        parser.error("wrong number of weights for the specified budgets")
    certificate = certify(weights, t, s, extra, n, scale)
    verify_coefficients(t, s, extra, weights)
    print(f"N={n} t={t} s={s} extra={extra} scale={scale}")
    for name, value in certificate.items():
        if name == "slack":
            print(f"{name} >= {floor(value * 10**8) / 10**8:.8f}")
        else:
            print(f"{name} <= {ceil(value * 10**8) / 10**8:.8f}")
    if args.histogram:
        histogram = tuple(int(v) for v in args.histogram.read_text().split())
        mean, reject = compare_histogram(weights, histogram, n, scale, certificate["threshold"])
        print(f"mean_score={mean} reject={reject}")
    if args.save:
        row = s // 2 + 1
        args.save.write_text(
            "".join(
                " ".join(map(str, weights[i : i + row])) + "\n"
                for i in range(0, len(weights), row)
            )
        )


if __name__ == "__main__":
    main()
