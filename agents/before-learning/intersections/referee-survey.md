# Independent check of the SUSHI projection and decision results

25 December 2026 · [Design at a654dde](survey-design.md) · [Study](README.md)

**Verdict.** I reproduced the nine identification certificates and score maxima, the five interior minima, and both game calculations. The mixed upper bounds survive an independent integer check. I also found a lower bound that separates all three decision settings. For each $k=3,\ldots,7$, a **uniform lottery over just three item splits** guarantees more than every fixed choice can guarantee. Even an unrestricted lottery loses to choosing the split after seeing the population. This comparison is exploratory. The [earlier study](../pilots.md) already used these development rankings.

## What is guaranteed

For this section $w$ ranges over all populations of 2,000 binary rows with the observed item Gram and row size $k$. Repeated rows are allowed. Each threshold gets its own feasibility problem. Write $F_j(w)$ for the best balanced gain in basis points when the item half $j$ is fixed and the users can be partitioned **after** seeing $w$. In the randomized game the population may depend on the announced lottery $p$, but is fixed before the draw. The three guarantees are

$$
d=\max_j\min_w F_j(w),\qquad
R=\max_p\min_w\sum_j p_j F_j(w),\qquad
T=\min_w\max_j F_j(w).
$$

The last column gives $U=\max_w\max_j F_j(w)$. All numbers are basis points above the same uniform baseline for that $k$. $L$ and $B$ are certified lower and upper bounds on $R$. Only the displayed upper bounds $B$ are rounded outward, to the next hundredth.

| $k$ | Observed optimum | $d$ | $L$ | $B$ | $T$ | $U$ |
|---:|---:|---:|---:|---:|---:|---:|
|1|981|981|981|981|981|981|
|2|1211|1211|1211|1211|1211|1211|
|3|1360|1143|1173|1222.56|1239|1424|
|4|1519|1127|$3514/3$|1281.82|1297|1618|
|5|1440|1138|$3521/3$|1265.99|1281|1779|
|6|1542|1184|$3701/3$|1290.88|1299|1615|
|7|1340|1114|1144|1204.40|1220|1547|
|8|1250|1250|1250|1250|1250|1250|
|9|999|999|999|999|999|999|

Sources for the checked results are the [maxima](survey.json), [minima](minimum.json), [games](game.json), and the additional calculation below. For $k=1$ the diagonal gives the count of every singleton and for $k=2$ each off-diagonal gives the count of exactly one row pattern. Complementation deals with $k=8,9$. In these four cases all $F_j$ are fixed even though user labels can still be permuted.

At $k=5$ the attainable extreme optima differ by **498 bp**, giving minimax absolute estimation error **249 bp** from the item Gram and row size on this class. Any point estimate misses at least one endpoint by half the range. The midpoint attains that bound. This does not require every intervening score to be attainable. The separate mixed strategy guarantee answers a decision question. For example, $T-B$ lower-bounds the worst-case expected regret of every lottery, since the best split on every population earns at least $T$.

**Information matters even after a split is chosen.** If both user and item labels must be assigned before seeing any rows, arbitrary user permutations preserve the item Gram. Averaging over permutations gives zero gain for every balanced assignment, and hence for every lottery over such assignments. A uniform choice of a user assignment or its negative guarantees zero on each population. Without later user assignment, the randomized maximin gain is therefore exactly zero. Conversely, if an adversary can see a random item draw before choosing $w$, the value with later user assignment reduces to $d$.

## Why the certificates work

Write $G=XX^\top$, $H=X^\top X$. Binary entries give $X\mathbf1=\operatorname{diag}(G)$. Consequently

$$
X H^j\mathbf1=G^j\operatorname{diag}(G),\qquad j\ge1.
$$

When the positive-power vectors span $\operatorname{im}H$, the right-hand sides determine the action there. On $\ker H$, $X$ vanishes because $\|Xv\|^2=v^\top H v$. These orthogonal spaces exhaust the domain. This argument uses **both** exact labeled Grams. The rank test itself needs only $H$. I independently obtained rank 10 for both $H$ and the ten walk vectors at every threshold by elimination modulo 65537. A nonzero determinant modulo one prime proves nonsingularity over the rationals. A zero modular determinant would be inconclusive. The check never recovers individual records.

For these constant-row-size inputs, the second starting vector in the [general repair argument](repair.tex) adds no information. Indeed $H\mathbf1=k X^\top\mathbf1$. If the walk test fails, a positive-eigenvalue unit eigenvector $v\perp\mathbf1$ exists by orthogonal decomposition into eigenspaces. The reflection $I-2vv^\top$ commutes with $H$ and fixes both $\mathbf1$ and $X^\top\mathbf1$. Multiplying $X$ on the right by this reflection preserves both Grams and both margins and changes the matrix, since $Xv\ne0$. This proves a converse for unrestricted real matrices with these margins. The reflected matrix can leave the binary class.

For a chosen item half let $Z$ count selected items from that half. The row contribution before multiplying by the user sign is $2Z-k$. Balanced signs cancel $k$. Pairing the upper half of the $Z$ values against the lower half gives $F_j=\min_c\sum_i |Z_i-c|$ since $2\cdot10^4/(2000\cdot10)=1$. An integer median suffices. Each integer cost has parity $\sum_i Z_i\bmod 2$, as $N$ is even. Flipping every entry changes $Z$ to $5-Z$, preserving the cost after reflecting $c$. For row size $r\ge2$ the sum of pair counts incident to an item is $r-1$ times its count, and the sum of all unordered pair counts is $\binom r2N$. This justifies the study scripts' smaller constraint matrix and their use of the known total in price corrections.

For nonnegative pattern counts with $Aw=b$ and $\sum w_i=N$, any integer price vector $a$, cost $f$ and positive scale $S$ satisfy

$$
S f^\top w \ge a^\top b-N\max\{0,\max_i[(a^\top A)_i-S f_i]\}.
$$

Reversing the comparison and adding the maximum deficit works for an upper bound. In [survey_projection.py](survey_projection.py) a weighted mean over centers upper-bounds the minimum cost. The actual sum of the rounded nonnegative weights is the correct denominator. The scalar calculation is valid because each fixed-center maximum under the three scalar moments can be attained on at most three support points. On each unit interval in the center, the resulting envelope is piecewise affine and its minimum occurs at an endpoint or an intersection, including the case of a flat piece. The resulting bound was sharpened by the full constraints for $k=5,6,7$.

In [survey_minimum.py](survey_minimum.py), $F_j\le u_j$ requires at least one affordable center for that split. A branch selecting one such center per split need never assert that it is the median. It suffices that it is affordable. For selected constraints $Pw\le g$, nonnegative integer weights $v$ rule out a branch whenever

$$
a^\top b -N\max\{0,\max_i[(a^\top A)_i-(v^\top P)_i]\}>v^\top g .
$$

No normalization of $v$ is needed. Rounding the per-split targets down and the per-center lower bounds up to their known parities is valid **for integer counts**. A branch certificate may exclude fractional counts only after these integer restrictions. The independent branch check below starts from just $|Nc-\sum Z_i|\le u_j$, then chooses a violated split and branches over every surviving center. It closes every branch at $T-1$ and directly checks an integer witness at $T$.

In [survey_game.py](survey_game.py) the lower bound on every center for one split supplies the fixed guarantee. Defeating each split with some feasible population supplies the reverse inequality. For randomization, if a mixture over feasible populations leaves every pure split at most $B$ in expectation, linearity gives that bound for every lottery. Some population then holds that lottery to at most $B$. Rounding the population probabilities and recomputing their sum preserves validity. The script's stopping target and heuristic choice of new witnesses make no claim about optimality of the mixture. Repeated witnesses are harmless, so counts of checked tables should be read as proposals, potentially including repeats.

## A constructive lower bound for randomization

I searched triples among highly ranked splits using the same item-side information, then froze one successful triple $J$ per interior threshold for the independent check. In a tie the checker uses increasing binary mask order on the smaller of a mask and its complement. Define $f_{jc}$ to be the vector of costs $|Z-c|$ on row patterns. Then

$$
\min_w \frac13\sum_{j\in J} F_j(w)
= \frac13\min_{(c_j)_{j\in J}}\min_w
\left(\sum_{j\in J} f_{jc_j}\right)^\top w .
$$

There are at most $6^3$ center tuples. The price inequality bounds the inner minimum for **each** tuple. Apply parity to the summed cost before dividing by three. This gives $L$ in the table, hence $d<L\le R\le B<T$ for all five interior thresholds. The improvement over the fixed guarantee is at least **30 bp** each time. The loss to the adaptive guarantee is at least **8.12 bp** each time. The lottery uses only the item summary for its first decision. The later user assignment still uses the realized rows. No exact value of $R$ is claimed.

## Scope and precedents

- The exact extrema $d,T,U$ and the bounds on $R$ describe the compatibility class of the reused [SUSHI questionnaire](https://www.kamishima.net/sushi/) development sample. They measure a hypothetical hit on an observed top-$k$ set. They carry no sampling probabilities, generalization guarantee, or causal claim about future behavior. A witness at one threshold may violate summaries from other thresholds. The survey data need no column regularity and the worst-case half-regular constructions in the study should be kept separate.
- [Everett and Borgatti, §Projection and data loss](https://doi.org/10.1016/j.socnet.2012.05.004) explicitly raise recoverability from the two projections. [Kirkland, Corollary 1.1.1](https://server.math.umanitoba.ca/~kirkland/actor_event_paper_revised.pdf#page=4) bounds collision probability for two uniformly chosen binary matrices. It does not give the probability that a particular matrix admits a distinct mate. [Kim and Kirkland, Corollary 3.10](https://arxiv.org/pdf/2304.07868#page=8) characterize the sign-change subclass. Here the walk identity avoids classifying mates.
- [Liu and Siemons, Theorems 1.1–1.2](https://arxiv.org/pdf/1911.00062#page=3) relate the walk matrix to the spectral decomposition of a starting vector and reconstruct an ordinary graph from its sufficiently high-rank walks. The survey uses the action of a rectangular binary map between two known Gram operators. Full positive-power rank means that the all-ones vector has a nonzero projection on each positive eigenspace and each such space is one-dimensional, by the Vandermonde identity. This is a sufficient test. The graph rank threshold for adjacency recovery does not transfer automatically.
- [LaRock and Lambiotte, Fig. 1 and §2](https://arxiv.org/pdf/2506.01479#page=2) enumerate simple hypergraphs compatible with one projection. Their [§4 conclusion](https://arxiv.org/pdf/2506.01479#page=16) explicitly raises the consequence of non-uniqueness on real datasets. Here rows can repeat, and a decision statistic and an order of observation are fixed. Optimizing those quantities avoids enumerating all realizations. This focused comparison establishes a connection, without asserting priority.

## Reproduction

The design is from commit **a654dde**. SHA-256 prefixes of the checked files are **de881386e601** for the projection code, **48b21c904f2d** for the minimum code, and **d4c6634207f1** for the game code. Their aggregate files have prefixes **19aacd3642f6**, **4accde6238b3**, and **6682f010852f**, respectively. Root lock **fbc425c3b208**, CPython 3.12.16, NumPy 2.5.5, SciPy 1.18.1. I used the licensed local 2016 archive, menu A only, the first 2,000 positions of the seeded permutation of 5,000 row indices, and no user attributes or held-out results. The command below runs from the repository root with two logical CPUs on the review machine. Keep Python assertions enabled. In particular the original minimum script invokes its two threshold checks **inside** assertions, so running Python with optimization can silently skip the proof.

The checker recomputes the ranking indicators using inverse permutations. It uses all 252 oriented item halves before matching complements and all 55 distinct Gram coordinates on the direct top-$k$ patterns. It checks upper limits by excluding the next attainable parity at each split. It verifies a lower endpoint against a separately pruned tree. The integer proposals and adversarial mixtures come from the study scripts, and are reindexed, rescored and checked here. This shares SciPy for proposing prices and witnesses. The certificate arithmetic decides the bounds. After scaling by $10^8$ each price magnitude is bounded by $10^{11}$. Even $55 \cdot 10^{11}\cdot 50000$ is below $2^{63}$, covering the largest right-hand-side product in these calculations. Weighted costs use nonnegative multipliers totaling at most $2\cdot10^8$. Modular elimination reduces at each step. No individual information, overlap matrices or witness populations are printed or persisted.

```bash
PYTHONDONTWRITEBYTECODE=1 UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 14,15 uv run --offline --locked python -B - <<'PY'
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
from fractions import Fraction as Q
from itertools import product
from math import ceil
import json
import sys
import numpy as np
from scipy.optimize import linprog

if not __debug__:
    raise RuntimeError("This verification requires Python assertions")
repo = Path("agents/before-learning/intersections")
file = Path("artifacts/collaborative-memory/orders/sushi3-2016.zip")
assert sha256(file.read_bytes()).hexdigest() == (
    "4f8bbf3acd6f796cb3d0add6c73c394664982c57d3b48e75e92014e5278558a8"
)
take = np.zeros(5000, dtype=bool)
take[np.random.Generator(np.random.PCG64(461903)).permutation(5000)[:2000]] = True
with ZipFile(file) as z, z.open("sushi3-2016/sushi3a.5000.10.order") as f:
    assert next(f).split() == [b"10", b"1"]
    order = np.array(
        [list(map(int, a.split())) for a, keep in zip(f, take, strict=True) if keep]
    )
assert order.shape == (2000, 12) and (order[:, :2] == [0, 10]).all()
assert (np.sort(order[:, 2:]) == np.arange(10)).all()
pos = order[:, 2:].argsort(axis=1)
N = len(pos)


# Enumerate subsets by ascending bit mask.
def subsets(k):
    return np.array(
        [[(i >> j) & 1 for j in range(10)] for i in range(1024) if i.bit_count() == k]
    )


cuts = subsets(5)
assert len(cuts) == 252 and (cuts + cuts[::-1] == 1).all()


def nonsingular(A):
    p = 65537
    M = A.copy() % p
    for j in range(len(M)):
        q = j + np.flatnonzero(M[j:, j])[0]
        M[[j, q]] = M[[q, j]]
        M[j] = (pow(int(M[j, j]), -1, p) * M[j]) % p
        M[j + 1 :] = (M[j + 1 :] - M[j + 1 :, j, None] * M[j]) % p


def context(k):
    x = (pos < k).astype(np.int64)
    h = x.T @ x
    v = np.ones(10, dtype=np.int64)
    columns = []
    for _ in range(10):
        v = (h @ v) % 65537
        columns.append(v)
    nonsingular(h)
    nonsingular(np.stack(columns))
    z = cuts @ x.T
    med = np.arange(max(0, k - 5), min(5, k) + 1)
    D = np.abs(z[:, None, :] - med[None, :, None]).sum(2).min(1)
    assert (D == D[::-1]).all()
    pats = subsets(k)
    i, j = np.triu_indices(10)
    A = (pats[:, i] * pats[:, j]).T
    b = h[i, j]
    cost = np.abs((cuts[:126] @ pats.T)[:, None, :] - med[None, :, None])
    return A, b, cost, D[:126], z[:126].sum(1), (z[:126] ** 2).sum(1), med


S = 10**8


def scaled(v):
    assert np.isfinite(v).all() and np.max(abs(v)) < 1000
    return np.rint(v * S).astype(np.int64)


# None always requires an integer infeasibility certificate.
def impossible(E, e, G, g):
    m, d = E.shape
    out = linprog(
        np.r_[np.zeros(d), 1.0],
        np.c_[G, -np.ones(len(G))],
        g,
        np.c_[E, np.zeros(m)],
        e,
        [(0, None)] * d + [(None, None)],
        method="highs-ds",
    )
    assert out.success
    a = scaled(out.eqlin.marginals)
    v = np.maximum(0, scaled(-out.ineqlin.marginals))
    assert v.sum() <= 2 * S
    gap = max(0, int((a @ E - v @ G).max()))
    if int(a @ e) - N * gap > int(v @ g):
        return None
    return out.x[:-1]


def next_score(T, p):
    return T + 1 + (int(p) - T - 1) % 2


def verify_upper(T, scalar):
    E = np.stack([np.ones_like(md), md, md**2])
    M = abs(md[:, None] - md)
    for j in range(len(C)):
        G = M if scalar else C[j]
        z = np.full(len(G), -next_score(T, s[j]))
        if impossible(E, np.array([N, s[j], t[j]]), -M, z) is None:
            continue
        assert not scalar and impossible(A, b, -G, z) is None
    return True


# Rule out adaptive score at most T using triangle-inequality pruning.
def adaptive(T):
    rhs = T - (T - s) % 2
    allowed = [
        np.flatnonzero(abs(N * md - v) <= u) for v, u in zip(s, rhs, strict=True)
    ]
    if any(len(L) == 0 for L in allowed):
        return True
    mandatory = [(j, L[0]) for j, L in enumerate(allowed) if len(L) == 1]

    def rec(fixed):
        ids, centers = zip(*fixed, strict=True)
        x = impossible(A, b, C[ids, centers], rhs[list(ids)])
        if x is None:
            return True
        slack = (C @ x).min(1) - rhs
        j = slack.argmax()
        assert slack[j] > 1e-6 and j not in ids
        return all(rec(fixed + [(j, c)]) for c in allowed[j])

    return rec(mandatory)


def lower(f):
    r = linprog(f, A_eq=A, b_eq=b, method="highs-ds")
    assert r.success
    a = scaled(r.eqlin.marginals)
    return Q(int(a @ b) - N * max(0, int((a @ A - S * f).max())), S)


def round_up(f, parity):
    y = ceil(lower(f))
    return int(y + (int(parity) - y) % 2)


def values():
    return np.array([[round_up(f, s[j]) for f in line] for j, line in enumerate(C)])


ranks = {3: [0, 1, 8], 4: [0, 2, 3], 5: [0, 1, 2], 6: [0, 1, 13], 7: [0, 2, 12]}

sys.path.insert(0, str(repo))
import survey_projection as pr
import survey_minimum as mn
import survey_game as gm


def records(name):
    return {item["k"]: item for item in json.loads((repo / f"{name}.json").read_text())}


hi, lo, game = map(records, ["survey", "minimum", "game"])
assert set(hi) == set(range(1, 10)) and set(lo) == set(game) == set(ranks)


# Re-index each proposed integer witness in the direct top-k coordinates.
def remap(P):
    masks = (P if k <= 5 else 1 - P) @ (1 << np.arange(10))
    assert (np.sort(masks) == subsets(k) @ (1 << np.arange(10))).all()
    return masks.argsort()


def check(w):
    u = w[remap(source)]
    assert u.dtype == np.int64 and all(0 <= x <= N for x in u)
    assert u.sum() == N and (A @ u == b).all()
    return (C @ u).min(1)


orig_candidate = pr.candidate


def candidate(*args):
    w = orig_candidate(*args)
    if w is not None:
        maxima.append(int(check(w).max()))
    return w


pr.candidate = candidate
old_mix = gm.mix


# Check every proposed mixture with plain Python integer arithmetic.
def mix(scores):
    out = old_mix(scores)
    coeff = [max(0, round(float(x) * 10**7)) for x in out[1]]
    assert len(scores) == len(checked)
    worst = max(
        sum(u * int(v) for u, v in zip(coeff, row, strict=True))
        for row in zip(*checked, strict=True)
    )
    assert Q(worst, sum(coeff)) == out[0]
    mixed.append(out[0])
    return out


gm.mix = mix
given = pr.menu_a()
assert np.array_equal(given.argsort(1), pos)
for k in range(1, 10):
    A, b, C, D, s, t, md = context(k)
    source = pr.row_patterns(10, min(k, 10 - k))
    maxima = [int(D.max())]
    standard = pr.row_patterns(10, 5)
    assert pr.audit(given, k, standard[standard[:, 0] == 1]) == hi[k]
    assert maxima[0] == hi[k]["observed_bp"] and max(maxima) == hi[k]["upper_bp"]
    assert verify_upper(hi[k]["scalar_bound_bp"], True)
    assert verify_upper(hi[k]["upper_bp"], False)
    if k in lo:
        T = lo[k]["minimum_bp"]
        assert adaptive(T - 1)
        P = mn.Problem(given, k)
        checked = []
        old_check = P.check

        def validate(w):
            pr_scores = old_check(w)
            now = check(w)
            assert (now == pr_scores[mapping]).all()
            checked.append(now)
            return pr_scores

        r = P.cuts @ (1 << np.arange(10))
        canonical = np.minimum(r, 1023 - r)
        assert (np.sort(canonical) == cuts[:126] @ (1 << np.arange(10))).all()
        mapping = canonical.argsort()
        P.check = validate
        assert P.solve() == lo[k] and len(checked) == 1 and checked[0].max() == T
        checked.clear()
        mixed = []
        assert gm.play(P) == game[k]
        d = game[k]["fixed_item_guarantee_bp"]
        assert np.min(checked, axis=0).max() == d
        B = Q(game[k]["mixed_upper_bp_fraction"])
        assert min(mixed) == B < T
        assert ceil(100 * B) / 100 == game[k]["mixed_upper_bp_rounded_up"]
        L = values()
        assert L.min(1).max() == d
        ind = np.argsort(-L.min(1), kind="stable")[ranks[k]]
        low = min(
            round_up(C[ind, a].sum(0), s[ind].sum())
            for a in product(range(len(md)), repeat=3)
        )
        assert low == {3: 3519, 4: 3514, 5: 3521, 6: 3701, 7: 3432}[k]
        assert d < Q(int(low), 3) <= B
        print(k, d, Q(int(low), 3), B, T, flush=True)
    else:
        print(k, D.max(), flush=True)
PY
```
