# Referee report on the symmetric linear experiment

25 December 2026. I reviewed Theorems 1–3 in the eight files below. I found no counterexample or missing rate argument in their stated regimes. My main requests are to clarify the exact-null promise, state how a promise algorithm is extended on exceptional inputs, and make the treatment of a bounded short side explicit if the claim after Theorem 2 is intended that broadly. The higher-arity remarks and priority claims are outside this review.

The source snapshot had base commit `a88fcf1` and the following SHA-256 prefixes for the manuscript files.

| File | Prefix |
| --- | --- |
| `paper.tex` | `5c4132ec2f95` |
| `experiment.tex` | `ffa96a4d2a58` |
| `noise.tex` | `a849813a4e0b` |
| `posterior.tex` | `b2a45dea9c6b` |
| `transcript.tex` | `1a159db4a00a` |
| `graphs.tex` | `dfad4e8632e8` |
| `split.tex` | `52689524bdbd` |
| `upper.tex` | `823046aa0ad2` |

## Points to clarify

1. In the abstract, “detecting any improvement” needs the alternative $D\ge\varepsilon$. With no gap, a single changed checkerboard in an otherwise constant table has $D=1/(2lh)>0$. The same null-path argument gives $\Omega(lh)$ reads. Also, exact zero with both margins $1/2$ forces the whole table to equal $1/2$, by the rectangle argument. This rules out a binary null at those margins. Theorem 2 makes the right distinctions.
2. In the mechanism paragraph, specify that each **base sign** is marginally fair. The graph simulator also answers deterministic queries, including all queries internal to a pair.
3. In `split.tex` at the testing reduction, cap the decision tree on every input and define arbitrary behavior on histories with no promised completion. Use the original unconditioned sign laws. The probability of an off-promise table enters the error additively as $o(1)$. This also handles expected budgets by truncation on the promised inputs. Conditioning the entire experiment on the value ranges would require a further argument.
4. The learning bound just after Theorem 2 is proved when the smaller dimension is sufficiently large. If one dimension may remain bounded, take $l\ge h$, $h<h_0$ for the fixed threshold of the proof, and use $Y_{ij}=\sigma_i$ deterministically. Then $D=1/2$ and the same decoding has correlation $\ge 1-2\varepsilon$ on success. This requires $\Omega(l)$ bits by the same product-law tail argument. Each fresh answer supplies at most one bit and $NM\le4h_0l$. For bounded $l$ as well, opposite constant choices of $\sigma$ require a query with probability at least $1/3$ for $\varepsilon<1/2$, since on the no-query event the two success probabilities sum to at most one. This extends the formula to the bounded case. Alternatively, specify that both dimensions grow.

## Attempts to break Theorem 3

**The filtration.** Fixing the tape and compressing repeats leaves a predictable fresh pair or a dummy at each step. The posterior density at a compatible prefix includes exactly the factors of its distinct observations. The deterministic decision to stop after a bad answer adds no likelihood for that prefix. Conditioning on a later event such as survival to the horizon would change the density. The manuscript uses only the former conditioning. In particular the query that triggers the stop still has a good predecessor. After that step all guarded martingale increments vanish.

**Adversarially selected vertices.** For fixed vectors the new coefficient $x_i y_j+x_j y_i$ has squared sum $\le2$ over distinct unordered pairs. For a low-degree support on one side and a flat vector on the other, the smaller variance bound holds at the tested prefix. The crossing inequality includes its variance restriction, so it can be applied to deterministic candidate supports before the union bound. It would be unsafe to fix a realized final support and then invoke independent signs. For the square estimate, the simultaneous maxima argument survives dependence between both endpoints. With $r_j=0$ stop at time zero. For the other coordinates the live indicators at edge $ij$ are predictable, and the total squared coefficient is at most $2\sum_i r_i^2\sum_{j\ne i}x_j^2$. The overshoot can only help. Rounding down the maxima costs at most the bound $\sum_i(Z_i^*)^2\le 2\sum_i r_i^2+2q$. The new edge adds exactly $x_i^2+x_j^2$ to the predictable diagonal correction. The remaining martingale has squared coefficient sum $\le 8\sum_i(Z_i^*)^2$. The sum of maxima is used only to bound the failure probability of the variance restriction. No independence or predictable knowledge of the maxima is needed.

**Stars and cycles.** Write $m_d$ for the prior moment of order $d$. Any forest has likelihood ratio one by integrating leaves. On a star, even with every edge revealed, the center has its original marginal. Given its value $x$, leaf $i$ has posterior mean $\beta Y_{0i}xm_2$. Thus $A_{0i}=\beta m_2^2Y_{0i}$ and $A_{ij}=\beta^2m_2^3Y_{0i}Y_{0j}$ for distinct leaves. The latent leaf coordinates are conditionally correlated even though the revealed star costs zero KL. A single cycle of length $k$ has likelihood ratio $1+(\beta m_2)^k\prod_eY_e$. Updates to $A$ therefore reach unqueried entries, and one-edge marginals alone cannot imply transcript fairness. The paper keeps the whole second-moment matrix.

**Posterior curvature.** The cited convex-domain variance inequality applies with dimension parameter $\infty$ and potential $-f$. The compact closures of the smooth convex approximants in `posterior.tex` suffice. Their boundaries have measure zero. The integrands and normalization constants converge for each fixed finite dimension. No Neumann condition is imposed on the test function in this form. [Kolesnikov and Milman, Theorem 3.1(1)](https://arxiv.org/pdf/1310.2526#page=13) If a one-dimensional marginal is a concern, adjoin an independent coordinate with potential $\lambda x^2/2$ on an interval and apply the two-dimensional box inequality to a function of the original coordinate.

For $j\in R$ the residual after the linear tilt lies between $\exp(-2\gamma a^2K^4)$ and one uniformly on the box. The normalized second moment is bounded below by the lower endpoint times the tilted second moment since its denominator is at most one under the tilt. The tilt increases the absolute second moment by monotonicity of $\cosh$. This remains true for arbitrary fixed $z_H$. Centering this second moment would invalidate the argument.

The positive covariance term in $\nabla^2G$ is controlled in any **one** direction by conditional Poincaré. In particular, with $Q=\beta M_{HR}$,
$$
 QQ^\top-D
 =\beta^2\big[(M^2-\operatorname{diag}d)_{HH}
      +\operatorname{diag}(d_{H\to H})-M_{HH}^2\big]
 \preceq a^2(\eta+\alpha)I.
$$
Dropping the last square here is legitimate in the upper direction. The same Frobenius error on all off-diagonal blocks is bounded by $10\sqrt2\,a^2K^2\sqrt{c_a}$ using $|t|\le1/2$. One may take $C=16$ in the first noise bound and this error, then $\xi=1/[100(1+16a+a^2)]$. The final directional Hessian upper bound in `posterior.tex` is then below $-1/2$. The choices of $K,\eta,\gamma,\alpha,c_a$ and the lower threshold on $q$ can follow in the indicated order. The constants can be extremely small but are independent of $q$.

For an explicit check on dimension loss let $L=(a^2+\xi+2Ca\xi+\xi^2)/(1-\xi)$. Taking the supremum over unit directions after scalar Cauchy–Schwarz bounds the squared norm of the score-covariance vector by $L\operatorname{Var}(g\mid z_H)$. The full bound is
$$
 \operatorname{Var}(g)
 \le 4\mathbb E\|\nabla_Hg\|^2+
     \frac{1+4L}{1-\xi}\mathbb E\|\nabla_Rg\|^2.
$$
A coordinatewise bound followed by summation could cost $|H|$. Global sign reversal of the prefix posterior gives mean zero, hence a bound $C_P I$ for $\mathbb Ezz^\top$, where $C_P$ is the larger coefficient. The quadratic variance is then at most $4C_P^2\|W\|_F^2$.

**Prediction and rare events.** Conditional Jensen uses $\mathbb E_1[A_B\mid\mathcal F_{t-1}]=A_{t-1}$ for the guarded process. This works even if the next pair is selected for a large current prediction. Symmetry and distinctness account for the factor $1/2$ in the energy charge. The guarded KL is $O_a(B\beta^4)$. For $p_0>0$ the flag gives
$$
 p_1\le\frac{\log2+O_a(B/q^2)}{cq}.
$$
The full and guarded chains have identical contributions up to and including the first violation. Each later step has expected divergence at most $\Pr_1(\text{violation before this step})\beta^2K^4$. Hence the extra KL is at most $Bp_1\beta^2K^4=O_a(B/q^2)$ even for $B=o(q^2)$. A constant TV comparison alone would lose a factor of order $q$ here. If $p_0=0$, strict positivity at every branch gives $p_1=0$.

## Independent checks on Theorems 1 and 2

**A deterministic identity for the paired graph.** I tried using cuts that keep many pairs unsplit. In fact a stronger identity holds for every sign pattern in `graphs.tex`,
$$
 \operatorname{mc}(G)
 =\binom l2+\sum_i\binom{h_i}2+
   \max_{s\in\{\pm1\}^q}\sum_{i<j}h_i h_jY_{ij}s_i s_j .
$$
The maximum can be attained by splitting every pair, hence also by a bisection when $N$ is even. To see this, suppose $m$ pairs remain unsplit in a candidate cut. Their contribution beyond the baseline through the $u$ variables is $(m-(\sum_r u_r)^2)/2\le\lfloor m/2\rfloor$. Arbitrarily match these $m$ pairs into $\lfloor m/2\rfloor$ disjoint twosomes. Split them, using a fresh fair orientation for the first member of each twosome and choosing the other so that $Y_{ij}v_rv_s=1$. Orient any leftover independently. All interactions with already split pairs and between different twosomes have mean zero. This gives at least the old value in expectation. Once all pairs split, writing $V_i=\sum_{r\in i}v_r$ makes the within-group contribution $(V_i^2-h_i)/2$. The total is convex in each $V_i$ separately, so some optimum has every $V_i=\pm h_i$. This identity independently confirms the weaker inequalities in the paper.

Each paired vertex has exactly one neighbor in each other pair. There are $l(l-1)$ edges regardless of the signs. The squared weights of independent cross-group signs sum to at most $2l^4/q^2$. Both the null union bound and the alternative witness variance use those weights. For the lower witness, first bound each $h_i h_j$ below by $l^2/(4q^2)$, then subtract the unweighted diagonal $\sum_i z_i^2\le qK^2$. The order of these operations avoids a spurious dependence on the group weights. Choosing $a$ after bounding the absolute mean uniformly below for $K\ge2$ is consistent with subsequently taking $K=K(a)$. The isolate for odd $N$ does not change a cut size. The fixed edge count transfers the separation to deletion distance.

**The table.** After removing the constant term by balance, the unnormalized contrast on a pair block is $2Y_{ij}v_iw_j$ with $v_i,w_j$ half-differences. This gives the stated $1/2$ on normalization. The cross-half restriction really uses $2q$ latent variables, explaining $a/\sqrt{2q}$. For the tolerant test choose $C_1$ first, $a$ second, and the table threshold $C\ge2(C_1+1)$, then let $\varepsilon$ be sufficiently small. The learning argument is valid for fractional pair differences. The orientation ambiguity is resolved entirely from the returned column signs. The event for the product-law information lower bound is the decoded correlation event, which depends only on the hidden vector and the transcript. The noise event is used to prove its high probability under the joint law.

**The upper bounds.** A potential failure in `upper.tex` would be inserting independent swap signs while the norm still singles out the first list. The density change to $P+S+S'$ precedes that step and preserves every old score pointwise. After the enlargement the feature norm is bounded by $2$ even conditional on both lists. Repeated draws may be treated as distinct positions. The kernel still has zero diagonal, so independent rounding preserves the expected quadratic. For bisection take both sizes even. Repairing a fractional mass of magnitude $\Delta$ needs only that much average absolute change in coordinates. The same position convention ensures the median argument in the rectangular proof permits splitting ties exactly. I found no missing logarithmic or dimension factor.

## Finite adversarial check

I expanded the likelihood over all subsets of revealed edges. For a subset $F$ the coefficient before its observed sign product is $\beta^{|F|}\prod_i m_{\deg_F(i)}$. Incrementing the two exponents gives the numerator for each posterior matrix entry. A Walsh transform evaluates all complete sign tables and averaging over unread signs recovers the prefix integrals. This gives a check independent of the recursive posterior update.

At $q=5$, $K=2$, $\beta=1/8$ and $B=8$, backwards optimization over 52,905 partial tables gave KL $2.9135154813\cdot10^{-6}$, versus $2.0649667117\cdot10^{-6}$ for the best fixed set. The terminal objective is $Z\log Z$ averaged under the fair-sign law, where $Z$ is the prefix likelihood ratio. The next action can maximize the average of its two children. Thus feedback genuinely helped in this finite instance. The theorem bounds asymptotic order.

A second policy follows different edges depending on its first triangle product. Forcing a stop when $\|M\|>2.95$ gave $p_0=0.1875$, $p_1=0.1877844663$ and KL $1.8616957834\cdot10^{-6}$, below the unguarded $1.9371619284\cdot10^{-6}$. This artificial threshold makes the continuation term nonzero. The script checks posterior averaging, the KL chain, the predictable-index charge, the energy identity and the flag and continuation inequalities. It also enumerates every cut of 64 twelve-vertex graphs and every balanced split of 512 binary $8\times10$ tables, with unequal group sizes. All assertions passed. These are finite floating-point checks of identities and reductions. They do not test the asymptotic tail constants.

Run from the root with the code below as the only Python block in this report. I used Python 3.12.16, NumPy 2.5.5, and `uv.lock` SHA-256 prefix `fbc425c3b208`. The synthetic inputs are fully enumerated and use no random draws.

```sh
sed -n '/^```python$/,/^```$/p' agents/before-learning/queries/referee-spike.md |
  sed '1d' | sed '$d' |
  UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 uv run --locked --offline python -B -
```

```python
from functools import cache
from itertools import combinations, product
from math import erf, exp, log, pi, prod, sqrt
import numpy as np

q, B, K, beta = 5, 8, 2, 1/8
edges = list(combinations(range(q), 2))
bits = [1 << i for i in range(len(edges))]
all_edges = sum(bits)
mu = [1., 0.]
c = sqrt(2/pi)*exp(-K*K/2)/erf(K/sqrt(2))
for d in range(2, q+2):
    mu.append((d-1)*mu[d-2] - c*K**(d-1) if d % 2 == 0 else 0.)

# Integrate every monomial of the likelihood and its second-moment numerator.
coeff = []
for m in range(all_edges+1):
    deg = [0]*q
    for b, (i, j) in zip(bits, edges):
        if b & m:
            deg[i] += 1
            deg[j] += 1
    coeff.append([prod(mu[d] for d in deg)] +
                 [prod(mu[d+(u==i)+(u==j)] for u,d in enumerate(deg))
                  for i in range(q) for j in range(q)])
    coeff[-1] = np.array(coeff[-1])*beta**m.bit_count()
# Evaluate at every complete table by the Walsh transform.
full = np.array(coeff)
for b in bits:
    even = [m for m in range(all_edges+1) if not (b & m)]
    odd = [m+b for m in even]
    full[even], full[odd] = full[even]+full[odd], full[even]-full[odd]

@cache
def integ(m, n):  # m records revealed pairs and n records negative answers
    r = all_edges ^ m
    if not r:
        return full[n]
    b = r & -r
    return (integ(m+b, n) + integ(m+b, n+b))/2

def post(m, n):
    a = integ(m, n)
    return a[0], a[1:].reshape(q, q)/a[0]

def loss(m, n):
    z = integ(m, n)[0]
    return z*log(z)

@cache
def best(m, n):
    if m.bit_count() == B:
        return loss(m, n)
    return max((best(m+b, n)+best(m+b, n+b))/2 for b in bits if not (m & b))

def fixed(S):
    return sum(loss(sum(S), sum(b*y for b,y in zip(S, answers)))
               for answers in product(range(2), repeat=B)) / (1<<B)

adaptive = best(0, 0)
static = max(fixed(S) for S in combinations(bits, B))
print("adaptive", adaptive, "states", best.cache_info().currsize)
print("fixed", static)
assert adaptive > static + 1e-7
A0 = post(0, 0)[1]
assert np.allclose(A0, mu[2]*np.eye(q))
assert abs(integ(15, 5)[0]-1) < 1e-12  # a signed star
assert abs(integ(19, 1)[0]-(1-(beta*mu[2])**3)) < 1e-12  # a negative triangle

def tree(m, n, guard):
    z, A = post(m, n)
    M = np.zeros((q, q))
    for b, (i, j) in zip(bits, edges):
        if m & b:
            M[i,j] = M[j,i] = -1 if n & b else 1
    t = m.bit_count()
    stop = int(guard and max(abs(np.linalg.eigvalsh(M))) > 2.95)
    if stop or t == B:
        return np.array([loss(m,n), 0., 0., 0., z*((A-A0)**2).sum(), stop, stop*z])
    positive = t < 3 or M[0,1]*M[0,2]*M[1,2] > 0
    k = ([0,1,4,2,5,7,3,6] if positive else [0,1,4,2,8,9,6,5])[t]
    b, (i,j) = bits[k], edges[k]
    assert not m & b
    out = np.zeros(7)
    avg = np.zeros_like(A)
    for y, child in [(1,n), (-1,n+b)]:
        zz, U = post(m+b, child)
        assert abs(zz/z - (1+y*beta*A[i,j])) < 1e-12
        avg += zz*U/(2*z)
        out += tree(m+b, child, guard)/2
        out[1] += zz/2*log(zz/z)
        out[3] += zz/2*((U-A)**2).sum()
    assert np.max(abs(avg-A)) < 1e-12
    out[2] += z*A[i,j]**2
    return out

for guard in [False, True]:
    kl, chain, pred, inc, end, p0, p1 = tree(0, 0, guard)
    print("guard", guard, "KL", kl, "p0", p0, "p1", p1)
    assert abs(kl-chain) < 1e-12 and abs(inc-end) < 1e-12
    assert kl <= beta**2*pred+1e-12 and 2*pred <= end+1e-12
    if not guard:
        whole = kl
    else:
        assert 0 < p0 < p1 < 1
        assert p1*log(p1/p0)+(1-p1)*log((1-p1)/(1-p0)) <= kl+1e-12
        assert 0 < whole-kl <= p1*B*beta**2*K**4

def signs(k):
    return np.array(list(product([-1, 1], repeat=k)))

def bal(k):
    x = signs(k)
    return x[x.sum(axis=1)==0]

g = [0,0,1,1,2,3]
X, W = signs(12), signs(4)[:,g]
for vals in signs(6):
    Y = np.eye(4, dtype=int)
    for (i,j), v in zip(combinations(range(4), 2), vals):
        Y[i,j] = Y[j,i] = v
    cut, score = np.zeros(len(X), int), np.zeros(len(W), int)
    deg = np.zeros(12, int)
    for r,s in combinations(range(6), 2):
        y = Y[g[r], g[s]]
        score += y*W[:,r]*W[:,s]
        for t in [0,1]:
            i,j = 2*r+t, 2*s+(t ^ int(y==1))
            deg[[i,j]] += 1
            cut += X[:,i] != X[:,j]
    assert (deg==5).all()
    assert max(cut) == max(cut[X.sum(axis=1)==0]) == 15+max(score)

r, s = [0,0,1,2], [0,1,1,2,2]
X, V, W = bal(8), bal(10), signs(3)
for vals in signs(9):
    Z = vals.reshape(3,3)[np.ix_(r, s)]
    A = (1+np.kron(Z, [[1,-1],[-1,1]]))//2
    assert (A.sum(0)==4).all() and (A.sum(1)==5).all()
    assert (X @ A @ V.T).max() == 2*(W[:,r] @ Z @ W[:,s].T).max()
print("64 graphs, 512 tables passed")
```
