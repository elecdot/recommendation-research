# Independent review of the correlation clustering argument

25 December 2026. I checked [the proposed extension](clustering.md) at SHA-256
`40614389ad114f991fe2f887ee0583625eb8205b0a64bdb7755e6e60e3093ec1`
and [the width proof](alphabet.md) at
`2b1f497b082d35641545ffa519c936cd42a8545f9b89888b83d75e0aa4dcf447`
on base `a654dde`. This is an internal review. I checked the graph reduction
conditional on [the transcript theorem](experiment.tex). I did not independently
reprove its posterior variance estimate.

**Verdict.** I find no blocking gap in (C1), (C2), the simultaneous value
bound or the adaptive lower-bound reduction. Specify $|A_{ij}|\le 1$ in
the width statement. With arbitrary bounded entries the right side needs
a factor $\max_{ij}|A_{ij}|$, already necessary for one row, column and
label. The observation model is an arbitrary pair oracle. The curve uses
at most $q$ clusters and the cost is divided by the square of the current
number of vertices. The lower bound applies for sufficiently large $n$,
sufficiently small $\varepsilon$ and every $2\le q\le n$. It also applies
to estimating all costs together. For $q=1$ alone the cost is just a count
of negative edges.

Two simplifications are available. The $q=1$ coordinate of the signed
score already estimates the positive edge density. Also, a common
allocation of the coding budget to labels gives a stronger decay per
band, $O(k^{-1/2}\log^{3/2}(4k+2))$. The latter is a separate derivation
in this review and can be omitted if retaining the original proof.

## Checks of the proposed proof

Use $a=1/k$, $L=\log(4k+2)$, $K=2^t$, $\|c\|_2=1$ and the notation
of [§§2–7](alphabet.md). With $u\le k$, $v\le 2k+1$, the logarithm in
that argument is at most $2L$. Delete zero masses. All equalities on row
coordinates after dividing by $\sqrt R$ are needed only on its support.

**The restriction and the minimizer.** On each sign outcome a single
permutation of the labels works across all rows because the underlying
$A$ is shared. Sorting by absolute mass gives the claimed cap. After the
positive and negative copies are introduced the cap must apply to their
*sum*. Allowing cancellation in the expanded simplex preserves the score
class and makes the constraint convex. Thus the means of both the
original and the competing filtrations obey it. There is a maximizer and
the terminal random arrays have finite support.

The minimization in (4) can remain global. In a replacement only
$D_{t-1},D_t,v_t$ can change. The bound on $D'_{t-1}$ cancels $D_{t-1}$
before summing. On a suffix the right side involving $v_{t+1}$ is at
most $(16+2(1+1/\sqrt2))/\sqrt2$ times the suffix sum of $\sqrt K v_t$.
This coefficient is below 16. The earlier levels cost at most
$C a\sum_{K<k^{3/2}}\sqrt K=O(k^{-1/4})$ even if there are no later
levels. The absolute sign-sum tail in §2.1 scales by $a$ by homogeneity.
The tilt in §2.2, (6) and (C1) then give
$$
 \sum_{\rm late}\sqrt K E_t
 \le C\sqrt{\sum_t\mathbb E b_t^2}\,
          \sqrt{\sqrt a\,(L+L^3)}
 \le C a^{1/4}L^2 .
$$
Neither replacement probabilities nor winning labels need be independent
of the signs. On the flag, $|z_t|\le 2a$ and the summed flag probability
is at most $2\log v$. Off the flag, (8) and (9) require the bin, flag
and **both** approximants to be recorded on the same replacement atom.

**Conditional entropy.** Write $\rho(r)=\nu M_r$, and let
$H_b(r)=\sum_{e=(j,b,\pm)}\rho_e(r)\log(\rho_e(r)/\nu_j)$.
The log-sum bound is $m\log(m/2)\le H_b(r)\le 0$, for mass $m\le a$.
In particular $-H_b(r)\le a\log(2e/a)$, including $k=1$.
The nonnegative integrand $D(x,y)=x\log(x/y)-x+y$ is essential for
partial masses. For $t\ge r$,
$$
 \mathbb E[B_{tb}\mid\mathcal G_{r-1}]
 =\mathbb E[H_b(t+1)-H_b(t-1)\mid\mathcal G_{r-1}] .
$$
Condition first on $\mathcal G_{t-1}$ to remove the linear part of the
increment. Hence the conditional sum from $r$ to $N-1$ is bounded by
$2a\log(2e/a)$. If $\tau$ is the first $t$ with $P_{tb}>x$, the event
$\{\tau=r\}$ belongs to $\mathcal G_{r-1}$. Nonnegativity bounds the
expected sum over exceedances by $2a\log(2e/a)\Pr(\tau<\infty)$.
With $p=P_{0b}$ the latter probability is at most $\min(1,p/x)$ by
stopping the martingale on that same parent filtration. Integrate
against $\theta x^{\theta-1}\,dx$ on $(0,1)$ to get $p(1+\log(1/p))$
or $2\sqrt p-p$ at the two exponents. Summing over labels proves (C2).
The same conditional convexity comparison permits charging one-step
column drops against $B_{tb}$ with the parent weight $P_{tb}$.

**Spectra and Gaussian estimates.** Choose one singular expansion
supported on the separate blocks, with a fixed order at ties. Use this
same expansion for all ranks. The row and column squared lengths of
the truncated matrix are at most $aR_{ib}$ and $P_{tb}\rho_{jb\pm}$
by orthogonal projection. The mixed change on one block costs at most
$\sqrt{aP_{tb}}\|\Delta\sqrt{R_b}\|_2\|\Delta\sqrt{\rho_b}\|_2$.
The scalar inequality $(\sqrt x-\sqrt y)^2\le D(x,y)$ holds without
equal masses. Thus the summed losses in (11) cost at most
$C(a\log u+\sum_{t,b}\mathbb E P_{tb}B_{tb})$. Telescoping at matching
ranks costs another $a$ at the endpoint. This gives $C aL^2$ in both
parts of (10), uniformly in the shift, using
$2^\ell s_{t,2^\ell+1}^2\le 2W_{t,\ell}$ for $\ell\ge0$.

For (17) the variance bound $a$ holds row by row after undoing the
weight. A single Gaussian input serves all retained ranks. Packing with
the parent-dependent threshold $C\sum_j2^{-\eta j}H_{t,j}/a$ gives
$C_\eta 2^{\eta j}L^2$ after summing over $t$, with an absolute exponent
in $\exp(c e_{t,j}^2/a)$. The dyadic KL bins in (12)–(13) have one
radius per bin, so packing yields one list per budget after union over
bins. The centers can be chosen among the possible targets or zero.
This is needed when bounding multiplier rounding.

**Large ratios in the draft.** The dummy has zero image and can be
omitted from both approximations, keeping it in the total divergence.
In §6.2 high blocks add in the Hilbert norm over levels and signs with
coefficients $2^{-3g/2}$. Low blocks use independent Gaussian coordinates
even when distinct $g$ share a direction. Both squared costs and the
sum of $J_t$ are $O(aL^2)$ by (10). For the middle blocks
$d_{ge}\le\sqrt{P_{tb}}$ gives $\sum_t\mathbb E S_t\le C\sqrt a L$ by (C2).
The last estimate follows from $S_t\kappa\le C B_t+J_t$ and
$S_t/b_t^2\le C$. In particular no summation of $B_t$ without the small
factor $S_t/b_t^2$ is needed there.

For §6.1 set $d=\min(a,m)$. The draft's allocation gives
$W/b_t^2\le C d(1+\log(1/d))$. Its square is at most $C a m L^2$.
For $m<a$ this follows by writing $m=ax$ and bounding
$x\log^2(1/x)$, which avoids a monotonicity assumption near one.
Also $W/(b_t^2\sqrt a)\le C\sqrt a(1+\log(1/a))\le C'$ uniformly.
Consequently the quartic contraction of $\Psi$ after scaling by
$a^{-1/4}$ costs $C m L^2$ at this level, summed under row weights of
total mass one. Rounding costs at most $C K^{-4}/a$. Each multiplier
is at most $C\sqrt K$ since $m\le\min(1,C B_t)$. The integer allocations
and rounded multipliers cost $O(k\log(2K))=O(K)$ here.

The combination in §7 works at $z_t/a^{1/4}$. The quadratic cost is
$O(L^2)$, and for integer $j\ge1$ the three summed tail bounds are
$C_\eta L^2 2^{\eta j}e^{-c_3j}$, $C L^2 2^{-j}/j$ and
$C L^3 e^{-c_4j}$. The first exponent is independent of $\eta$.
Taking $\eta$ small and integrating these tails gives (C1).

## A stronger alternative using the same budget for both codes

In fact the band bound can use just the exponent-one case of (C2).
Start the late comparisons at $K\ge kL$. The earlier contribution is
$O(\sqrt{aL})$. I obtain
$$
 \sum_{\rm late}\mathbb E R[\exp(c z_t^2/a)-1]\le C L^2 . \tag{R1}
$$
This changes the tilt bound to $C\sqrt a L^{3/2}$. Group zero, the
flag and the high and low parts of §6.2 already have the required scale.
Here are the two changes for positive large-ratio increments.

Fix a parent and an unflagged descendant. Suppress $t$ in $P_b,B_b,m_b$
but keep $b_t$ for the recorded bin. Ignore labels with $P_b m_b=0$.
If none remain use zero. Otherwise $B_t>0$, $m_b\le\min(a,C B_b)$.
Give both the middle-block and exponential approximations the budget
$$
 K_b=\lceil K B_b/B_t\rceil
$$
on each active label. Its sum is at most $K+k$, including when some
divergence belongs to the dummy. Lists depend only on the parent and
the specified integer budget. Record the budget vector and the two
rounded multipliers per label at precision $1/K$. This adds
$O(k\log(2K))=O(K)$ for $K\ge kL$. The codes never need to record
the exact $B_b$.

**Exponential part.** Normalize the prior *within label* to
$\rho_e/r_b$, where $r_b=\sum_{e\in b}\rho_e\le a$ and $r_b>0$
by support. Take the target $\sum_{g\ge1}\delta_{g,e}/m_b$ there.
Its divergence satisfies
$$
 m_b\kappa_b\le C B_b+m_b\log(a/m_b).
$$
Use (13) on the normalized row law of the label and multiply by
$\sqrt K m_b/b_t$. Before rounding the squared scale is at most
$$
 D_b^2=C\frac{K m_b^2(1+\kappa_b)}{K_b b_t^2}
 \le C' m_b(1+\log(a/m_b)).
$$
Thus $D_b^2\le C a$ and $D_b^4/a^2\le C m_b/a$. Quartic contraction
and averaging over labels give
$$
 R\Psi(c e_t^{(4)}/\sqrt a)
 \le C a^{-1}\sum_b P_b B_b + C K^{-4}/a^2 .
$$
The first sum over levels and signs is $O(L^2)$ by (C2) and the
rounding series is bounded.

**Middle blocks.** Keep the same global singular ranks. For columns
of label $b$ take the middle projection $h_{ge}$ as in §6.2 and use
$\widetilde h_{ge}=h_{ge}/\sqrt{P_b}$, with length $d_{ge}\le1$.
These vectors are on disjoint row blocks across labels. Write
$$
 S_b=\sum_{g\ge1}\sum_{e\in b}\delta_{g,e} d_{ge},\qquad
 J_b=\sum_{g\ge1}\sum_{e\in b}2^{-g}\rho_e d_{ge}^2.
$$
Then $\sum_b P_b J_b\le J_t$ for the original $J_t$.
When $S_b>0$ use (12) on the normalized directions, with prior
$2^{-g}\rho_e d_{ge}^2/J_b$ and target $\delta_{g,e}d_{ge}/S_b$.
Exactly the log expansion of §6.2 gives
$S_b\kappa\le C B_b+S_b\log_+(J_b/S_b)\le C B_b+J_b$, since the
$d\log(1/d)$ term costs at most $m_b$. For $S_b=0$ take zero.
With multiplier $\sqrt{K P_b} S_b/b_t$ the squared error in the
weighted row coordinates of this block is bounded by
$$
 C P_b\frac{S_b^2}{B_b}(1+\kappa)+C K^{-2}
 \le C' P_b(B_b+J_b)+C K^{-2}.
$$
Orthogonality across labels permits addition of the squares. By (C2)
and the bound on $J_t$, the sum over all levels in expectation is
$O(aL^2)$, including $\sum_{K\ge kL} k/K^2=O(a)$ over powers of two.
Both multipliers are at most $C\sqrt K$. This completes the quadratic
estimate. Apply §7 to $z_t/\sqrt a$ to obtain (R1).

**A stress test for band decay.** For dyadic $k\ge4$ take
$h=\log_2 k$ and $kh$ rows arranged in $k$ blocks of $h$.
Columns are uniform sign strings of length $kh$ and $A_{ij}$ is bit $i$
of column $j$ in sign notation. Take $c_i=1/\sqrt{kh}$. Given the row
signs, assign each column to the first block where all its bits agree
with the corresponding signs, or to the dummy if none does. Label $b$
has mass $p_b=(1-1/k)^{b-1}/k\in[1/(ek),1/k]$. For a row in block $b$,
earlier labels give zero, label $b$ gives $\xi_i p_b$, and each later
label $d$ gives $-\xi_i p_d/(k-1)$ by conditioning on failure in block
$b$. Hence the expected signed maximum per row is at least
$(p_b-1/(k(k-1)))/2$. This yields band width
$\Omega(\sqrt{\log k/k})$. It rules out a log-free $O(k^{-1/2})$ bound
for the enlarged band. This example leaves the summable decay intact.

## The entire cost curve

For the one-sided width $w$, the identity for the maximum and scalar
contraction give $w(F\vee G)\le w(F)+w(G)$ with no multiplicative loss
under iteration. Scalar contraction follows coordinate by coordinate by
pairing the opposite signs and using $\big||x|-|y|\big|\le|x-y|$. For fixed
count in a band, changing a sign costs at most $2a|c_i|$ in the
supremum. The centered maximum over counts therefore adds at most
$C a\sqrt{\log(2k)}$. The proposed stopping option $-1/k$ works even if
all current scores are negative. Since the continuing class contains
zero, adding that singleton to its union costs at most $a$. Summing the
dyadic costs proves the width bound for the union. Padding every
truncated maximum with a zero score could change a negative maximum.

The support-function calculation uses the norm
$(2/s)\sum_i\|v_{i,:}\|_\infty$. By symmetry the score difference is
$\langle y+x,A(y-x)\rangle$, so this norm controls both directions.
Its dual ball has row $\ell_1$ radii $2/s$, giving exactly $2n/s$ times
the displayed empirical supremum. Compare convex images for each $q$
separately before taking the maximum. Jensen, matching and orientation
as in [§1](alphabet.md) give a constant times $\mathbb E\sqrt{m}/s$
for the paired sign lists, where $\mathbb E m=s(1-s/n)$. Zero belongs
to the full class, so the absolute supremum costs at most twice the
one-sided width by sign symmetry. For $n>2s$ doubling yields
$O(s^{-1/2})=O(\sqrt{1/s-1/n})$. Allowing unused labels defines $V_q$
on an $s$-sample even when $q>s$.

For a complete signed graph the normalized minimum disagreement count
$D_q$ has the exact formula
$$
 D_q=\frac{1-1/n}{4}+\frac{V_1}{4}-\frac{V_q}{2}.
$$
Indeed $n^2 V_1=4|E^+|-n(n-1)$. Thus the expected maximum cost error is
at most $(1/s-1/n)/4$ plus three quarters of the expected maximum score
error. This proves the same finite-population rate for the whole curve,
without a separate concentration argument. Markov and full observation
when capped at $n$ give the $2/3$ guarantee.

## Adaptive lower bound and a finite check

Use unordered scores $W_q=n^2 V_q/2$, $T=\sum_{i<j}A_{ij}$, and
$M=\max_\sigma\sum_{i<j} A_{ij}\sigma_i\sigma_j$. For every $q\ge2$,
$$
 (T+M)/2=W_2\le W_q\le M.
$$
The last inequality follows by assigning random independent fair signs
to whole clusters. For the [paired graph](graphs.tex) with reversed
polarity and $n=2l$, the positive degree is $l$, $|E^+|=l^2$ and
$T=l$. The quadratic score is exactly
$$
 \sum_r \sigma_{r,+}\sigma_{r,-}
 +4\sum_{r<s}Y_{i(r)i(s)}v_r v_s,\qquad
 v_r=(\sigma_{r,+}-\sigma_{r,-})/2 .
$$
The within-group terms are $O(l^2/q_0)$ and the cross-group maximum
is attained at endpoints of the group-average box. With
$\sum_{i<j}h_i^2h_j^2\le2l^4/q_0^2$, a sign tail and union over $2^{q_0}$
endpoints give $M\le C l^2/\sqrt{q_0}$ under the null except with
probability exponentially small in $q_0$. Under the alternative split
all pairs using $\operatorname{sgn} z_i$. The $-l$ cancels $T$ in
$W_2$, leaving twice the orientation sum. Its cross-group mean
conditional on the latent variables is at least $c a_0 l^2/\sqrt{q_0}$
with high probability and its variance is $O(l^4/q_0^2)$ by the
calculation in [graphs.tex](graphs.tex). The within-group term is
nonnegative. Choosing $a_0$ large gives a uniform gap exceeding
$2\varepsilon n^2$ because $\varepsilon\sqrt{q_0}\le1$. A deterministic
odd vertex changes the cost by at most $n-1$, negligible on that scale
since $q_0\le l$. Cache each base sign once. Thresholding the estimate
would then distinguish the two transcript laws with constant advantage.

The inequalities in the sandwich matter. Six pairs, in three groups
of two, with all cross-group signs $-1$ give $W_2=14$ and $W_3\ge18$.
This rules out replacing the general clustering optimum by the
two-cluster optimum on the hard family. Here is the exact check on
CPython 3.12.16 in the locked root project, with every binary labeling
and one explicit ternary labeling. No random input or split is used.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked --offline python -B - <<'PY'
from itertools import combinations,product
def score(x):
    return sum((1 if i//2==j//2 else (-1)**(i+j)*(1 if i//4==j//4 else -1)) for i,j in combinations(range(12),2) if x[i]==x[j])
print(max(map(score,product(range(2),repeat=12))),score((0,1,0,1,1,2,1,2,2,0,2,0)))
PY
~~~

## Closest comparisons checked

- The unrestricted cost equals edge-edit distance to induced-$P_3$-freeness.
  Fiat and Ron give polynomial query complexity for this exact property
  using a cover with $O(1/\varepsilon)$ parts.
  [Theorem 1.1 and §4](https://arxiv.org/pdf/2001.01452#page=6).
  Bonchi, García-Soriano and Kutzkov give polynomial-query local additive
  approximation and tolerant testing.
  [Lemma 3.1 and Theorem 3.6](https://arxiv.org/pdf/1312.5105#page=7).
- Bhaskara, Daruki and Venkatasubramanian give a weighted vertex coreset
  for maximum agreements, including less dense graphs. On a complete
  unit-weight signed graph their stated importance rule has order
  $\min(n,\varepsilon^{-8}\log n)$ expected vertices, with high
  probability guarantees for the value.
  [Definition 4.1 and Theorem 4.2](https://arxiv.org/pdf/1802.06992#page=5).
- For fixed $q$, agreements are a bounded Max-2CSP with $q$ labels.
  The optimal vertex accuracy exponent
  already follows from Bei and Wu with alphabet-dependent constants.
  [Theorem 3](https://arxiv.org/pdf/2611.03468#page=6).
  Carenini and Seth's general testing-to-estimation reduction states
  polynomial dependence.
  [Theorem 2](https://arxiv.org/pdf/2611.04276#page=3).
- Bressan et al. give $O(n/\varepsilon^2)$ queries for returning a
  clustering. [Theorems 6–7](https://arxiv.org/pdf/1905.11902#page=7).
  Garg, He and Papakonstantinou prove the matching search lower bound.
  Their cost lower bound uses random queries and a space parameter.
  [Theorems 1–2 and model distinctions](https://arxiv.org/pdf/2605.23104#page=3).
  He's later cubic adaptive bound is for Max-Cut.
  [Theorem 1.4](https://arxiv.org/pdf/2611.00682#page=5).

I checked web and arXiv full-text results including late-2026 work on
induced-$P_3$ distance, cluster editing, maximum agreements, dense CSP
sampling and adaptive graph queries. I did not find the simultaneous,
alphabet-independent sampling guarantee or the matching adaptive
value bound in the sources checked. Recent indexing and citation
coverage are incomplete. The defensible comparison is the rate, oracle
and simultaneous quantifier, with no assertion of priority.
