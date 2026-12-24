# Referee report on the two-Gram manuscript

25 December 2026 · Review of [paper.tex](paper.tex) and its seven inputs on top of repository revision `a654dde`. For the reviewed versions the SHA-256 prefixes of `paper`, `inequality`, `lift`, `stability` and `repair` were `fc28709e`, `8b405a65`, `af7d97d8`, `e2030832` and `9d4b6a2b`.

## Judgment

**Positive on the central mathematics, subject to a few precise edits.** I find the logarithmic lower envelope and its exact binary sharpness convincing. The substantive result concerns a value functional on a fiber of two labeled projections. The opposite-corner comparison and the scale-dependent estimate explain something that a spectral-norm bound and a bare example of nonuniqueness both leave unresolved. The exact lift handles the severe constraint that the newly created individual rows and columns must agree in both projections. This makes a credible theory submission if the priority assessment holds. I did not conduct a new literature search or independently establish priority.

As a recommender referee I would ask for a narrow abstract and conclusion. This is an information comparison for balanced equal-exposure recommendations on a fully specified static response table. The ranking example demonstrates the distinction between an attainable optimum and a guarantee before observing the rows. It supplies no evidence of user benefit on held-out data. It also shows a situation where both exact Grams determine everything. I would resist a claim that two similarity matrices generally destroy useful information, a claim about sparse logs with unobserved responses, or a general lower bound on graph recommenders. The complete labeled user Gram by itself has over two orders of magnitude more entries than this particular survey table. Calling the observation a storage saving would be misleading.

## Changes I would request

1. **Specify the amplitude in the measurable extension.** [stability.tex](stability.tex), final paragraph, says “bounded measurable kernels”. State $|A|,|B|\le1$ almost everywhere, and use the supremum over measurable signs. For arbitrary common essential bound $L>0$ the rescaled inequality is $D(A)\ge b^2\log(eL/b)/(200L)$. The bound independent of $L$ would be false. Take row masses $(1-s,s)$, column masses $(s,1-s)$, and normalized indicator bases. In these bases use $A=\tfrac12 I$, $B=\tfrac12\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. Both Grams coincide, $D(B)=1/2$, and $D(A)=\sqrt{s(1-s)}\to0$. Each finite kernel is bounded. With the unit bound restored the common product-partition approximation and the passage through the stability result work.
2. **Quantify the supplementary query game.** In [repair.tex](repair.tex), state $0<\epsilon\le1$, positive even $N,M$, unbounded computation, and success separately on each input over the learner's randomness. Otherwise the displayed budget can be negative for $\epsilon>2$. Say that for every sufficiently small $\epsilon$ there is a common pair of Grams and a family of compatible simple-spectrum tables such that any randomized adaptive method succeeding on every member uses $\Omega(\epsilon^{-2})$ queries in the worst case. The proof with a uniform prior on hidden signs establishes this statement. A fixed instance alone admits a hard-coded answer. Use “at least order” for the lower bound in the introduction if discussing the entire simple-spectrum class. The upper bound has a logarithmic gap on that class.
3. **Separate one common optimizer from an oracle with a tie rule.** The printed sharpness statement about disclosure of one particular optimizer is valid. A rule that can encode extra information in its choice among ties is a different observation. The construction below can eliminate that distinction altogether at little cost. I would include it if the information supplied by disclosing the policy is central.
4. **Make the survey verification path easy to locate.** The modular rank check and the constructive lower bounds $L$ live in the independent code block in [referee-survey.md](referee-survey.md#reproduction). The three survey programs alone do not reproduce those two pieces. Point there immediately under the table, or extract a fourth checker. Include the permutation seed `461903` and generator `numpy.random.default_rng` in the paper or a linked run record. The [design](survey-design.md) predates the named walk and maximum analyses. Keep the other analyses identified as exploratory.

## Independent checks

**Main inequality.** In [inequality.tex](inequality.tex) I get the same trace comparison. Enlarging a maximizing projection for $YY^*$ by a top left singular vector of $W$ costs at most one threshold penalty, even when the vector has a component in the old projection. The other bound uses the maximizing projection for $PAA^*P$ itself. This choice is essential in the subsequent singular-vector equations. The integral multiplier estimate gives $\sqrt{\pi/8}$ for both exponents. For the weighted Hilbert–Schmidt bound the exponent after dividing by $\rho\eta$ is at most $-h/2-|k|+\max(0,-k/2)$, which suffices on either side of $k=0$. The two singular-vector inequalities close with $\max(u,v)\le2\delta/\tau$. The density weights each integrate to eight in the threshold's logarithm. The accounting gives $64K\sqrt{32/3} R$ before solving for $2\log(1/b)$. The balanced transfer loses at most a factor four on the smaller sign norm and includes the extra factor two from binary centering. It yields the stated $1/400$. The one-sided construction attains its lower envelope as $m\to\infty$ at fixed rational $t$, and $m$ can grow fast enough for the same asymptotic order as $t\downarrow0$.

**Perturbations.** With the signs of the two differences as written in [stability.tex](stability.tex), the excess is bounded using the maximizing projections for $M_B$ and $T_A$. Under the putative counterexample the Schatten fourth moment argument works even for rectangular matrices. Substituting the factorization for the two copies of $A$ in $\operatorname{tr}(AA^*AA^*)$ and moving the first $r^{1/2}$ to the end gives exactly the displayed trace. The rank sum is at most $2048(1.8)^2 T^2/200^2<T^2$. The density regularization costs a factor $1/0.995$, leaving the factorization constant below $1.792$. The new coefficient of $R$ is about $198.551<199<200(255/256)$, so the strict contradiction holds. In the necessity example the middle factor has positive and negative parts on orthogonal subspaces with trace one each. The sum of the two trace errors is $4b^2$. Add that $2\delta<b$ lets the exactness argument apply **to $B$ alone**, since its minimum margins equal $b$ while $A=0$ lacks positive margins. This proves optimal trace tolerance order. The operator-norm threshold still has a gap.

**Sign lift.** In [lift.tex](lift.tex) the two averaged cross products have the same coefficient, and their sum cancels even when either product alone would be nonzero. The mask coordinates must stay common across base cells. The two independent sign coordinates and the regular margins justify factoring the remaining expectations. Each residual has zero margins within every block, making the exactness argument valid after rational replication. The orientation doubling gives balanced extremizers. All odd moments on each set of three coordinates vanish, and pair moments are the Grams, giving equality of every three-coordinate law on each axis separately.

**Learning.** The action on $Q_\lambda c$ is known since $Xc=G\mathbf1$ in ordinary coordinates. After removing the known image, the free linear part indeed has dimension $\sum m_\lambda^2$. Shared uniform draws with replacement give independent sample indices even when a previously read answer is reused. Dependence across tests does not affect a union bound. Orthogonal direct sums use the maximum block error. For the lower bound, condition on the learner's randomness and the transcript. Unqueried signs remain independent fair signs. Bessel's inequality on the item functions yields the claimed upper bound on conditional expected performance. For example $d=\lfloor1/(192\epsilon^2)\rfloor$ makes $\Delta\ge4\epsilon$, so the success criterion forces expected gain at least $\Delta/6$. Since $\max_i p_i\le4/(3d)$, the bound $\tfrac12\sqrt{k}\max_i p_i$ forces $k=\Omega(d)$. This family has constant optimum across orientations. It proves a cost of choosing a split and supplies no analogous lower bound for estimating its value.

**Survey.** I restricted this review to the text, aggregate outputs and code. I did not access any individual data or rerun the archive checks. The median expression, parity adjustment, prices with a bounded correction, branching over every surviving center, and order of the minimax quantifiers agree. The reported $k=5$ width is $1779-1281=498$ basis points and the midpoint risk is $249$. The lottery has its guarantee only with user reassignment after seeing the realized population and item split. With both assignments committed from $H$, the permutation argument gives exact randomized value zero. The comparisons separately condition on each threshold. Pooling all nine summaries would pose a different problem.

## Optional strengthening that removes all tie ambiguity

The following small variation of [lift.tex](lift.tex) preserves the sharp order, exact rational target and triple laws and makes the **full set of optimal splits identical and unique up to simultaneous sign reversal**. This is an additional derivation, beyond what the reviewed draft states.

In the normalized indicator bases let $P$ denote the original cyclic permutation, $J$ the $d$-by-$d$ all-ones matrix, and $t=2^{-d}$. Replace the coefficient matrices $\lambda I,\lambda P$ by
\[
     \lambda(I+tJ),\qquad \lambda(P+tJ).
\]
This is a common addition in the normalized bases. Both products on either side reduce to $\lambda^2[I+(2t+dt^2)J]$ because $PJ=JP=J$. All entries of both kernels become strictly positive. The common added entry is $\lambda t/\sqrt{p_iq_j}\le1/4$. Before rescaling the sum in a cell is thus at most $3/2$. Each sign objective increases by exactly
\[
   s=\lambda t\Big(\sum_i\sqrt{p_i}\Big)^2=4\lambda^2(1-t)^2.
\]
For a rational binary target $0<b\le9/256$ take $d=\lfloor\log_2(9/(64b))\rfloor$. The larger unscaled objective $b_d+s$ is at least $4b$. Multiply both kernels by $2b/(b_d+s)\le1/2$ before applying the lift with $\theta=1$. The smaller resulting binary gain is $b(2d\lambda^2+s)/(b_d+s)=O(b^2\log(e/b))$ and the larger is exactly $b$.

Choose the residual bound strictly below $\sqrt{d_0e_0}$ for each scaled kernel. If either within-cell variance is positive the lost base value strictly exceeds any residual contribution, by the two bounds in the lift proof. Hence every maximizer is constant on each original index's copies. Strict positivity of all base entries forces both sign vectors to be the same global constant. This uniqueness survives the orientation doubling. The induced two vectors of half-differences are in the sign boxes, and can be represented by independent random sign vectors with these means. A maximizing mean payoff forces every pair in the product support to maximize. The two simultaneous constant pairs contain no product set of size greater than one. Thus the two half-difference vectors are themselves fixed simultaneous constant signs, forcing precisely the two oriented balanced labelings. Disclosing the whole set of maximizing assignments leaves the value ambiguous.

## Synthetic audit and reproduction

I parsed the TikZ cells and marked groups in [example.tex](example.tex) directly. Both margins are six. The $853{,}776$ labeled tests give maxima $28$ and $24$, with $2$ and $226$ maximizers respectively and exactly $2$ joint maximizers. The marked cells give $50$ and $48$ successes out of $72$. This proves the $1/72$ lower bound under expected absolute loss for the disclosed pair. A useful extra detail is that this finite example already has **simple positive singular values**. With $v=(1,1,1,-1,-1,-1,0,\ldots,0)^\top$, $Y=X+vv^\top$ and $Xv=X^\top v=-3v$. The switch reverses exactly one singular direction. The nonzero characteristic factor of $X^\top X$ has degree nine and is square-free modulo 13. This finite observation makes no assertion about simplicity of the spectrum in the asymptotic construction.

The following check uses only the synthetic artwork and rational formulas. Run from the repository root with the locked project. It also checks the proposed variation for $2\le d\le16$.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 UV_CONCURRENT_DOWNLOADS=1 UV_CACHE_DIR=/tmp/lightgcn-uv-cache uv run --locked --offline python -B - <<'PY'
import re
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import numpy as np

scopes = Path("agents/before-learning/intersections/example.tex").read_text().split(r"\begin{scope}")[1:]
S = np.full((924, 12), -1, dtype=np.int64)
for i, subset in enumerate(combinations(range(12), 6)):
    S[i, list(subset)] = 1
mats, opt = [], []
for scope, best, count, good in zip(scopes, (28, 24), (2, 226), (50, 48), strict=True):
    A = np.zeros((12, 12), dtype=np.int64)
    for p, q in re.findall(r"(\d+)/(\d+)", scope.split("}{")[0]):
        A[11-int(q), int(p)] = 1
    marks = re.findall(r"\\foreach \\i in \{([\d,]+)\}", scope)
    x, y = [2*np.isin(np.arange(1, 13), list(map(int, z.split(","))))-1 for z in marks]
    assert (A.sum(0) == 6).all() and (A.sum(1) == 6).all()
    scores = S @ A @ S.T
    assert scores.max() == x @ A @ y == best
    assert (scores == best).sum() == count and A[x[:, None] == y].sum() == good
    mats.append(A)
    opt.append(scores == best)
X, Y = mats
assert (opt[0] & opt[1]).sum() == 2
assert np.array_equal(X.T @ X, Y.T @ Y) and np.array_equal(X @ X.T, Y @ Y.T)
v = np.repeat([1, -1, 0, 0], 3)
assert (Y == X + np.outer(v, v)).all()
assert (X @ v == -3*v).all() and (X.T @ v == -3*v).all()

# Exact characteristic polynomial and square-free test.
H = (X.T @ X).astype(object)
I = np.identity(12, dtype=object)
T, coeff = I, [1]
for k in range(1, 13):
    U = H @ T
    assert np.trace(U) % k == 0
    coeff.append(-np.trace(U)//k)
    T = U + coeff[-1]*I
assert coeff[-3:] == [0, 0, 0] and coeff[-4] != 0
p = [z % 13 for z in coeff[:-3]]
q = [(9-i)*z % 13 for i, z in enumerate(p[:-1])]
while q:
    while len(p) >= len(q):
        f = p[0]*pow(q[0], -1, 13)
        p = [(a-f*b) % 13 for a,b in zip(p,q)] + p[len(q):]
        while p and not p[0]:
            p.pop(0)
    p, q = q, p
assert len(p) == 1

for d in range(2, 17):
    n = 2**d
    p0, t = Q(3*n*n, 4*(n*n-1)), Q(1,n)
    lam = p0*t
    p = np.array([p0/4**i for i in range(d)], dtype=object)
    q = p[::-1].copy()
    A = np.zeros((d,d), dtype=object)
    B = A.copy()
    for i in range(d):
        for j in range(d):
            w = Q(2**(i+d-1-j), n)
            A[i,j] = w*(int(i == j)+t)
            B[i,j] = w*(int(j == (i-1)%d)+t)
            assert min(A[i,j],B[i,j]) > 0 and A[i,j]+B[i,j] <= Q(3,2)
    assert np.array_equal((A*q) @ A.T, (B*q) @ B.T)
    assert np.array_equal((A.T*p) @ A, (B.T*p) @ B)
    s = 4*lam**2*(1-t)**2
    assert p @ A @ q == 2*d*lam**2+s
    assert p @ B @ q == p0*lam+(d-1)*lam**2+s >= Q(9,16)*t
print("Synthetic figure, spectrum and positive perturbation checks passed.")
PY
```
