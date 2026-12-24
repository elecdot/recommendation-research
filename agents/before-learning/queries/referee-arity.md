# Independent review of arity in dense CSP sampling

25 December 2026 · Internal review of [the arity proof](arity.md), SHA-256
`7911377749a0a4f7db3ca1f2645e93a01313cc69dc401509b507fab7ca623aa6`
on base `5311ca5`. I checked the [bounded-arity fallback](referee-freegames.md)
at `d519128cbc67` and the reduction to the [width lemma](alphabet.md)
at `2b1f497b082d`. I treated that lemma as conditional. The
[appendix update](#appendix-update) below covers the later proof
of the full rate, including §5.4.

**Verdict.** I found no blocking gap in (1) or (18). For $n\ge C_0r^2$,
$0<\varepsilon\le c_0$, and $\log(2/\varepsilon)\lesssim
r^{1/4}/\sqrt{\log(2r)}$, the ordered scalar estimation rate is
$\Theta(\min\{n,r^{5/2}\log^2(2q)/\varepsilon^2\})$ under the stated
vertex access. For smaller errors the two estimates need not match.
Neither proof in (1) depends on the width lemma. The separate $r^4$
bound follows from its statement. Equation (18) is a lower bound
only. This is a proof check, without a priority judgment.

### Changes suggested on the original draft

* State $0<\varepsilon\le1$ for the upper guarantees, and repeat the
  small-error and population assumptions in §4. In the introduction
  give the actual first error term $\sqrt{\log(2r)/b}$ and log list
  size $O(b\log^2(2q))$. Dropping the first logarithm in the informal
  description hides the reason for the accuracy restriction.
* Specify the padded list of **types** as row $(z_t,y_t,\sigma_t)_{t=1,2}$,
  column $(t,g,w)$ or inert. Use one fixed public decoding of each
  type's labels, duplicating valid actions. The hidden $f$'s are absent.
  If supplied, the parity bias could be detected with $O(\delta^{-2})$
  rows in the two experiments by averaging its signs.
* Mention $N\ge 2r$ throughout (11)–(13), and $j\ge1$ for (10).
  Choose $B$ before choosing the absolute lower bound on $b/r^{3/2}$.
  The latter can enforce $b\ge 2rB$ for all $r$ because
  $\log(2r)/\sqrt r$ is bounded. In §3 keep the list construction as
  the shortest proof. The alternative entropy argument has total
  **one-step** drop at most $\log D$, and the two-step sum in (6) of
  the alphabet draft is at most $2\log D$ by overlap.
* In §4 let the probability of hitting both pools be conditional
  on a uniform **distinct** tuple with exactly one row, with its row
  identity fixed. Add the conjunction reduction below. It resolves
  the normalization issue for binomial-distance testing directly.

## Normalization and access

[Bernasconi et al., Definition 2.1](https://arxiv.org/pdf/2608.00203#page=7)
use distinct ordered tuples with $[0,1]$ payoffs divided by $n^r$.
Their [Definition 1.3](https://arxiv.org/pdf/2608.00203#page=5)
uses deletion distance $\varepsilon n^r$, and
[§6.2](https://arxiv.org/pdf/2608.00203#page=27) pads missing
constraints with acceptance. With all distinct tuples present and
$\alpha_n=[n]_r/n^r$, the deletion fraction on the power scale is
$\alpha_n-\mathrm{OPT}$. A satisfiable instance has score $\alpha_n$.
Even the all-accepting instance has $1-\mathrm{OPT}=1-\alpha_n>0$
for $r\ge2$. This difference matters for arbitrarily small errors.
The draft uses the correct deletion count. Its constant predicates
are legitimate bounded tables.

**The testing lower bound also transfers to one predicate per
unordered set with binomial distance.** For every $r$-set $e$, take
the conjunction of all $r!$ predicates on its orderings, reindexing
their labels consistently. An assignment violating $V$ ordered
constraints violates at least $V/r!$ of these conjunctions. Thus
$V\ge\varepsilon n^r$ implies at least
$\varepsilon n^r/r!\ge\varepsilon\binom nr$ deletions. Every planted
assignment still satisfies everything. An induced-subinstance query
is simulated using exactly the same vertices. This argument works
for two-sided tests and the entire fixed-$n$ range. The tables here
have declared scope $e$ and may ignore arguments, as in the draft.
[Blais and Seth, §2](https://arxiv.org/pdf/2403.18777#page=9) use
$\binom nr$ and write $(q,k)$ for (arity, alphabet). Their
[Theorem 1](https://arxiv.org/pdf/2403.18777#page=16) is an upper
bound with cubic arity dependence up to logarithms.

**Scalar estimation uses a different conversion.**
[Bei and Wu, model](https://arxiv.org/pdf/2611.03468#page=5) count
one table per unordered set with power-scale error. Putting $g_e/r!$
on each ordering preserves their score exactly. In the other direction,
averaging an ordered instance's tables per set divides its power-scale
score by $r!$ and can make a Boolean table fractional. The all-ones
unordered score is already at most $1/r!$. No fixed-error growing-arity
lower bound survives on that scale. Conjunction preserves perfect
satisfaction but can destroy objective gaps.

[Their Theorem 3](https://arxiv.org/pdf/2611.03468#page=6) also uses
independent retention. For either upper rate let $\lambda$ be the
uncapped size with a sufficiently large multiplier. Use
$p=\min(1,\lambda/n)$. When $p<1$, $M=|S|$ differs from $\lambda$
by at most $4\sqrt\lambda$ except with probability $1/16$.
On that event $M\ge\lambda/2$ and
$|(M/\lambda)^r-1|\le \exp(4r/\sqrt\lambda)-1\le\varepsilon/2$.
Conditionally on each such size, the expected absolute power-normalized
error is at most $\varepsilon/8$ by (17) or §3 with larger constants.
Markov gives failure probability at most $1/4$ at error $\varepsilon/2$.
The change to denominator $\lambda^r$ costs at most the remaining
$\varepsilon/2$ since the normalized score has magnitude at most one.
This gives their rescaling $p^{-r}$ and the size cap with success above
$2/3$. When $p=1$ the estimator is exact.

## Lower bounds

1. **Likelihood.** Conditional on the kind sequence and the planted
   words, sampled rows are independent. The column list is sampled
   without replacement from a fixed multiset, common under both laws.
   A uniformly permuted type list can answer each new name in order.
   The reserved-slot comparison is computed from the requested names.
   This simulation avoids conditioning on an adaptively selected set
   of names. Equation (4) is equality for the padded full list and
   an upper bound after information is discarded. For two independent
   lists of hidden words, averaging the product of signs over each
   nonzero $y$ gives $1$ at zero word difference and $-1/(2^h-1)$
   elsewhere. Thus $\mathbb EW^2=1/(2^h-1)$, including $h=1$.
   The two ranges of the moment-generating bound give variance proxy
   $C/h$ per $W$, hence $C/P$ per $X_t$. Replace the product by
   $(X_1^2+X_2^2)/2$ **before** applying the nonnegative hypergeometric
   expansion. For $a=s(m/n)\delta^2/2<cP$ the square-root factor
   in the bound on (4) is at most $1+2a/(cP-a)$ by tail integration.
   This proves the required variation bound, including $\delta=1$.
2. **Boolean payoff and slopes.** For $h=1$ the row needs exactly two
   labels and the columns also need two. For $h\ge2$,
   $1+2^{2h-2}\ge2^h$. The relative order of the reserved names
   is uniform even conditional on the other positions. The promotion
   identity for $B$ uses $k/n$ times a hypergeometric point probability
   with parameters $(n-1,a,k-1)$. In the lower-slope interval the
   success and failure populations are both $\Omega(n)$, so the numerator
   products lose at most $e^{O(k^2/n)}$ relative to powers. Only the
   denominator needs this comparison for the global upper slope.
   Take $b_0$ large enough that the maximizing binomial parameter is
   interior. All constants can be fixed uniformly for $k,l\ge r/4$.
3. **Defects and uniformity over labels.** Put $W_G=\sum_v d_v(d_v-1)$
   over both parts of the retained bipartite graph. Counting ordered
   pairs of edges gives the exact identity
   $$
   \mathbb E Z^2=\mathbb E Z+
   \frac{k[l]_2 \sum_{\rm rows}[d_v]_2+l[k]_2\sum_{\rm cols}[d_v]_2}{[n]_3}
   +\frac{[k]_2[l]_2(E(E-1)-W_G)}{[n]_4}.
   $$
   The group request bound controls column degrees regardless of all
   answers. The row degree bound uses the pool size. Hence the loss
   is at least $c\min(1,r^2d/(M+r))$, proving (6). The request tail
   is uniform since $n/M\ge C_0\sqrt r$. The union bound runs over
   $2^{2Mh^2}$ representative lists, independent of how the actual
   list is chosen. It need never run over all column labels.
4. **Constants and floors.** Choose the slope and defect constants,
   then $b_0$, $A$, $D$, $K$, and finally $C_0$ large and $c_0$
   small. The first $\lfloor m\delta/8\rfloor$ promoted rows stay
   within the slope interval since $a_0/n=1/8+O(1/n)$.
   In §1.3, $n/M\ge Krh^2$, so even the rounded pool size is
   $\ge Ch$. The floor of a square root loses at most a factor two
   above one. Consequently
   $P\asymp\min(r^{3/2}\log^2(2q),n/(Kr))$ and
   $P/\delta^2=D^{-2}\min(n,rP/\varepsilon^2)$ as needed.
   Both testing errors sum to at most $2/3+0.004<3/4$.
   The direct fallback uses the empirical value bounds (A)
   of [the earlier review](referee-freegames.md). Its row counts,
   separation $(13/6)e$ and mixture moment bound suffice since
   $r^{3/2}$ is bounded on the omitted arities.
5. **Satisfiability.** Every allowed answer satisfies the row's
   parity, so each failed representative equation forces at least one
   different word. Given both hits, the selected column of that side
   is uniform in its pool. The unconditional fraction of violated
   ordered constraints on the null good event is at least
   $$
     \frac{1-2e^{-0.99}}{32}\frac{rm}{n}
        \left(1-\frac{(r-1)m}{n}-\frac{(r-1)(r-2)}{2n}\right).
   $$
   For example $D=256$ suffices with the stated population and error
   restrictions tightened as necessary. The probability of an exceptional
   null is at most $\exp(2P\log2-m/8)$. One may take $K\ge128$.
   If $m=KM$, then $h=1$ and $nP/m=n/K$. Otherwise
   $m\asymp\varepsilon n/r$ and $P\asymp\min(r\log^2(2q),m/K)$.
   The promised test can be extended and capped off-promise, charging the
   exceptional mass unconditionally. The $r=2$ fallback has deletion
   fraction at least $(13/64)\,6\varepsilon>\varepsilon$.

## Upper bounds

* **Radius and derivative.** Changing only label $a_i$ to $a$ changes
  the objective by $r w_i(g_x(i,a)-g_x(i,a_i))$ since collisions
  vanish. Thus the active label attains $f_x(i)$, transferring the
  first projection's $L^2(x)$ bound to the uniform norm. This
  hypothesis matters. With uniform weights take $K$ to indicate
  distinct vertices with exactly one label equal to one and give
  every vertex label zero.
  Then the on-support projection vanishes but every maximum equals
  $[m-1]_{r-1}/m^{r-1}$, approaching one for fixed $r$.
  The interpolated weight upper bound is $1/l\le2/m$ and the lower
  bound is $(1-t)/m$. Finitely many attaining polynomials suffice
  for almost-everywhere differentiation. The endpoint costs no jump.
* **Projection identities.** In (10) the two types of terms at each
  order are orthogonal after integration in $h$. Relative to their
  kernel energies the coefficients are bounded by
  $a^2 2^{1-a}/(jN)$ and $(a+1)2^{1-a}/N$ respectively. Each
  energy appears at most twice. For (11), $\sup s_h^2\le4r$
  follows by triangle inequality on the two first projections, and
  $\mathbb E_x s_h^2\le2$ follows from the second-order component
  identity on support. At an off-support $h$ apply the expansion to
  $K^h$ as a separate kernel, bounding the two higher-order remainders
  together by $4r^2/N^2$ in mean square. For (12), independence of
  the batch used to evaluate the norm makes the function error
  exactly its integrated mean square in expectation. The bound
  $\lVert v_h\rVert_\infty\le4r$ suffices for the fourth moment.
* **Selection.** One can store $3\max_d N_dJ_d$ observations for all
  lower estimates and an independent $2\max_d N_dJ_d$ for all gates.
  Repartition deterministically within each family. The median
  upper-tail integral contributes at most
  $32CD_N(2/\sqrt{32})^{J_d}(1+1/(J_d/2-1))$. With
  $b/(2d)\le N_d\le b/d$, a passing $d>1$ with $d>w^2/A^2$
  requires a gate error. Conversely $d_0>1$ and $c'\le1/(18A^2)$
  imply $s_h\ge3Ar/\sqrt{N_{d_0}}$. Thus $\Pr(d_*<d_0)$ is bounded
  by that gate's error probability. Choosing the multiplier in $J_d$
  large absorbs $d^2$ and $q$ into the exponential, then taking
  $B$ large absorbs $r$ when $d_0=B$. All of (15) follows without
  independence across $d$ or across actions.
* **Packing and chaining.** The map from those auxiliary observations
  to $\widehat f$ uses no unknown $x$. Under the product uniform prior
  the same map works for all targets. A ball with actual probability
  $\ge1/2$ has prior mass $\ge\exp(-2\,\mathrm{KL}-2\log2)$, with
  $\mathrm{KL}\le O(b\log(2q))\log(2q)$. A maximal packing gives
  centers in the class, so the initial radius used in chaining is
  valid. For the symmetrization, generate the matching **before**
  choosing independent orientations, conditional on union and
  intersection. The variance proxy is at most
  $2\sum_i g_i^2/l^2$. At level $j$ use only differences of
  approximants for a common target. Their log count is at most the
  sum of adjacent log counts. The residual also obeys the displayed
  bound for $J=0$ since $1/\sqrt{b_J'}\le Q/\sqrt m$.
  Integration costs two. The doubling sum is finite uniformly since
  $\log(2+2^ju)\le j\log 2+\log(2+u)$. Substituting a multiplier
  $A$ into (1) leaves expected error at most
  $C(1+\log A)\varepsilon/\sqrt A$ for $A\ge1$.
* **Conditional width reduction.** Restrict to $\rho_e>0$. The
  list's first accepted column has mass
  $\sum_{j=1}^{\lceil D\rceil}(1-1/D)^{j-1}z_e/D$ at $e$.
  This is a common positive multiple of $z$ for every row.
  The enlarged class includes zero, allowing absolute width to cost
  at most twice signed width. The two matched lists each have
  coefficient norm at most $\sqrt m/l$. Taking $D=(2q)^{r-1}$
  yields the claimed rate. No entropy extension of the width
  lemma is needed.

## Reproduction

On the versions above, CPython 3.12.16 and root lock SHA-256 prefix
`fbc425c3b208`, I reran the displayed block in [the draft](arity.md#finite-checks)
with its command. It produced 120 kernels, likelihood second moments
$17/16,65/64,577/576$, and 3,682 slopes. The two-row moments also
equal $1+1/(16(Mh(2^h-1))^2)$ by centering and independence.

The additional deterministic enumeration below tests (5) and the
second-moment identity on all 512 bipartite graphs with three vertices
per side and one inert vertex. It uses $b_0=k=l=2$ to test the exact
identities. In the second test every one of 256 assignments is checked
for each of two parity pairs. On eight vertices with $r=4$ the minimum
violation counts (ordered, conjoined) are $(0,0)$ for equal parities
and $(288,15)$ for opposite parities. These small tests have no
external data, random seeds or splits and make no asymptotic claim.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python -B -W error - <<'PY'
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, perm

def bit(i, j):
    return 1 << (3*i + j-3) if i < 3 <= j < 6 else 0

draws = Counter()
for b, c, a, d, e, f in permutations(range(7), 6):
    hits = bit(a,e) | bit(a,f) | bit(d,e) | bit(d,f)
    draws[b<c, (1<<a) | (1<<d), hits] += 1
assert all(v == draws[not t, R, H] for (t,R,H),v in draws.items())
for G in range(512):
    deg = [sum(bool(G & bit(i,j)) for j in range(3,6)) for i in range(3)]
    deg += [sum(bool(G & bit(i,j)) for i in range(3)) for j in range(3,6)]
    E = G.bit_count()
    A = sum((d>0)<<i for i,d in enumerate(deg[:3]))
    W = sum(d*(d-1) for d in deg)
    mu = F(4*E,perm(7,2))
    m2 = mu + F(4*W,perm(7,3)) + F(4*(E*(E-1)-W),perm(7,4))
    z1 = z2 = bad = paid = 0
    for (t,R,H),v in draws.items():
        z = (G & H).bit_count()
        z1 += v*z
        z2 += v*z*z
        bad += v*(z>0)
        paid += v*(bool(A&R) if t else z==0)
    N = perm(7,6)
    assert z1 == N*mu and z2 == N*m2 and bad*z2 >= z1*z1
    assert 2*paid == N*(2-F(comb(7-A.bit_count(),2),21))-bad
print("defect graphs", G+1)

# Rows 0 and 1, pools {2,3,4}, {5,6,7}, both with words 0,1,1.
rows = []
for T in permutations(range(8),4):
    i = [x for x in T if x<2]
    a = [x for x in T if 2<=x<5]
    b = [x for x in T if x>=5]
    if len(i)==1 and a and b:
        rows.append((i[0],a[0],b[0],tuple(sorted(T))))
counts = Counter((i,a,b) for i,a,b,S in rows)
assert len(counts)==18 and len(set(counts.values()))==1
for p in (0,1):
    scores = []
    for x in product(range(2),repeat=8):
        def passes(i,j):
            word = (j-2)%3 != 0
            ans = x[i] ^ (i*p if j>=5 else 0)
            return (word & ans)==x[j]
        B = [S for i,a,b,S in rows if not (passes(i,a) and passes(i,b))]
        assert len(B) <= 24*len(set(B))
        scores.append((len(B),len(set(B))))
    print("parity",p,"labelings",len(scores),"min violations",*map(min,zip(*scores)))
PY
~~~

## Appendix update

I checked the revised [§5](arity.md) at SHA-256
`f05f40e76a17b9a22385bccfb4a44a0832caf2edc9c32587930b0377cd7e264e`,
with the same base and lockfile. This version corrects the introductory
error term. My main check here was the application of (27) in §5.4.
I also checked the expanded scope discussion and reran the new
numerical examples in revision
**ad02d2ef8a76dcf9d928a42bc8c403aff7be8cfdd4ec87e54e1f50e5e8e022ef**.
Its conversion by averaging assumes ordered entries in $[0,1]$.
Signed averages stay in $[-1,1]$. For unordered power-scale error,
use the retention proof with $r!\varepsilon$ in the nontrivial regime
$r!\varepsilon\le1$. Above that regime the zero estimate suffices.
For the unordered binomial scale use ordered tolerance $\alpha_n
\varepsilon$ before division by $\alpha_n$.

**Verdict on §5.4.** Given (27), (30) and hence (19) follow, including
the $\varepsilon^{-2}$ dependence for arbitrarily small positive
$\varepsilon$. The cost adjustment must be made in both scores, as in
this revision. I find no gap from conditioning on the root, overlaps
in the packing, ties, or interchanging limits. This conclusion about
(19) retains the draft's dependency on the exponential code. In
particular the statement of the unweighted width bound alone does
not justify (27).

### From the sign space to the recorded estimates

* There are finitely many sign vectors. For each, maximize the
  **absolute** sum over the compact class, choosing a target
  deterministically. Choose the nets independently of the realized
  signs. For the coarse chain only, stop at $b$ even if $b>m/Q^2$.
  No residual is charged there. Each difference of centers used for
  one target has the preceding radius bound. This costs
  $C\eta^{-1/2}Q(r^{1/4}+\log^{3/2}(2r))$ under the original
  independent signs. No independence conditional on a root atom
  is asserted. For (31), $r/b\le 1/\sqrt b$.
* Clipping the auxiliary estimates preserves success because their
  target ranges are known. With $C\log(2rq)$ median copies the
  expected fraction of rows failing at any action is at most
  $\rho_*/2$ by summing the individual probabilities over actions
  and averaging over rows. The $O(b\log(2rq))$ auxiliary draws
  cost at most $O(b Q\log(2rq))$ in divergence from the **same**
  uniform product prior. For a maximal family of disjoint success
  sets, each omitted target overlaps a selected one. Off at most
  $2\rho_*$ of rows a shared estimate gives
  $|s_h-\widetilde s_h|\le2$ and
  $|g_h-\widetilde g_h|\le C(2+s_h+\widetilde s_h)/\sqrt b$.
  The right side is $\le C'(1+s_h)/\sqrt b$. Hence recording the
  selected target's **true pair** works. A hitting set of actual
  observations is unnecessary. Neither active labels nor good-row
  indicators are included in the root.
* The joint log cardinality adds $O(bQ^2)$ for $f^0$, already
  covered by $C bQ\log(2rq)$. A dyadic $k_T$ within a constant
  factor of that quantity suffices, since $k_{T-1}=k_T/2$.
  The cost from (31) is at most
  $C\eta^{-1/2}\sqrt{Q\log(2rq)\log(2r)}
    \le C\eta^{-1/2} Q\log(2r)$.
  Even when $N=T$, (27) covers the single initial term.

### Clipping and the correction series

Take, for example, the least even $p\ge 170\log(2r)$ and
$b=C_b(2r)^{16}$ for a sufficiently large fixed integer $C_b$.
For each of the two U-statistics, an order-$a$ term is averaged over
$[b]_a$ lists. Canonical centering eliminates all patterns with a
singleton. The other patterns have at most $ap/2$ distinct indices.
Using the bound $2^a$ on the kernel projection and $[b]_a\ge(b/2)^a$
gives $L^p$ norm at most $(4ap/\sqrt b)^a$ before its binomial
coefficient. Thus the higher orders of the difference together cost at
most $2\sum_{a\ge2}(4erp/\sqrt b)^a=O(1/\sqrt b)$. This applies to
every fixed action, including off-support actions. Markov at $e$
times that norm and Bernstein for the linear term cost at most
$3e^{-p}\le B_*^{-2}$. Since $1+s_h\le3(1+s_h^0)$ on a good row,
(32) and those bounds fit inside $\tau_h$ with a uniform $C_1$.
The fresh law $x^b$ in (33) is evaluated for fixed $x$ and fixed
recorded estimates. The packing experiment has already ended.
A union bound over all actions in (33) would be unnecessary.

The two signs of the clipped residual use variables in $[0,1]$ because
$|Y_h-c_h|\le4$. For either sign, independent inputs and conditionally
independent Bernoulli trials give $R\sim\mathrm{Bin}(m_j,p_j)$ after
averaging over inputs. The residual mean is at most
$\binom{m_j}{5}p_j^5/m_j\le m_j^4p_j^5$. At $p_j\le m_j^{-2}$
this is $\le m_j^{-6}=m_{j+1}^{-2}$. The coefficient is $16/m_j$
because the original tail was divided by four and the truncated count
is divided by four again. Its matrix can use the difference of the two
conditional expectations on the same inputs, bounded in magnitude by
one. The length is exactly
$n_j=bB_*^{(3^{j+1}-1)/2}\le b m_j^{3/2}$. Even on bad rows the
absolute sum of corrections is at most $\sum_j16/m_j$, uniformly bounded
at every simplex input. These auxiliary products can contain repeated
vertices and impose no condition such as $m\ge n_j$.

### Both sets of winners

Write $e=e_J$ and $\gamma=\sqrt e$. The expanded actions for $F_i$
are $G'_a$, $g'_a-e$, and $g'_a+G'_b-g'_b-2e$ with row index
suppressed. For $P_i$ they are zero and $G'_b-g'_b-e$. Thus each
expanded action has at most one approximate score and at most two
raw scores. In the third branch the two raw matrices can share
the same column law. Put $\lambda=4(2r)^{-10}$ and
$d=(2r)^{10}$ when a raw term is present, dividing its combined
matrix by four. Put $d=0$ otherwise.

For every row, $P_i\ge G'_a-g'_a-e$ for all $a$, and
$F_i\ge\max g'+P_i-e$, which gives
$|F_i-P_i-\max g'|\le e$. The additional uniform error to the
unpenalized score is at most $\gamma(1+\max s^0)$. On a good row
$P_i=0$ and $\max G'\ge\max g'-e$. We can therefore choose
**simultaneously** the zero action for $P_i$ and a first-branch
winner $a$ for $F_i$. These choices depend on the terminal target,
which (26) allows. For any true active $a_i$,
$$
 \gamma(s^0_{ia}-s^0_{i,a_i})
 \le G_{ia}-G_{i,a_i}\le g_{ia}-g_{i,a_i}+2e\le 2e .
$$
This proves (35) even at exact ties.

**A tie with unequal scales can actually occur.** For even $r$ and
odd $m$, assign each vertex $i$ a balanced coloring of the other
$m-1$ vertices by signs. On a distinct tuple with exactly one label
equal to one, say at $i$, let $K$ be the majority sign of the other
$r-1$ vertices in that coloring. Set it to zero otherwise. Give
every vertex label zero and uniform weight. Then every $g_x(i,a)$
is zero, by balance for $a=1$. This is a best response labeling.
Every active scale vanishes. For fixed even $r$ as $m\to\infty$,
the other scales satisfy, uniformly in $i$,
$$
 s_{(i,1)}^2\longrightarrow
 (r-1)^2\left[2^{2-r}\binom{r-2}{(r-2)/2}\right]^2=\Theta(r).
$$
Indeed given one of the other colors, the limiting first projection
is that sign times the probability that the remaining $r-2$ signs
tie. They become independent fair signs in the limit. Thus choosing
the wrong true tie at every row can lose a factor of order $r$ in
the average squared scale. Even scores $G=(0,e)$ satisfy the
pointwise inequalities (34) for $g=(0,0)$ and would force the
high-scale winner without the cost. This tests what follows from
(34) alone.

For the main term the resulting average of $(1+s^0)^2$ at chosen
actions using that term is $\le C(1+\eta^{-1}+r\rho_*)$ in either
function, by (11), (32), and (35). The factor $\eta^{1/2}$ in
$d=\tau/\lambda$ makes (26) hold with a fixed large multiplier in
$\lambda$. For the raw term the corresponding average of $d^2$ is
at most $2\rho_*(2r)^{20}\le1$. The correction multipliers are at
most one. The number of actions can be padded to $q^2+2q+1$.
Labels, matrices and intercepts describing the action lists are
fixed at the root. The estimates of these averages hold for each
terminal target. For every product length $a$,
$\mathrm{KL}(x^a\Vert\mathrm{Unif}(\mathcal H)^a)\le aQ$.

### Costs and limits

Let $R=\log(2r)$. For the main component, $U=O(Q+R)$, $L=O(R)$,
and its cost in (27) is at most
$C\eta^{-1/2}R\sqrt{Q(Q+R)R}\le C\eta^{-1/2}Q R^2$.
The raw component contributes at most
$C(2r)^{-10}\sqrt{rQ(Q+R)R}\le C Q$.
For the corrections, writing $z=2r$, a bound on the displayed
series including $\sqrt b$ and omitting $C Q$ is
$$
 z^8\sqrt{\log z}
 \sum_{j\ge0}(j+2)6^{j/2}z^{-20\cdot 3^j}
 \le C z^{-12}\sqrt{\log z}
$$
by the successive term ratio for $z\ge4$. The allocation sum is
at most $2(1+1+\sum_{j\ge0}2^{-j-1})=6$. The fixed bounds in
(27) are therefore independent of $J$. The main coefficient can
grow as $\eta^{-1/2}$, but the **actual** product $\lambda d=\tau$
is uniformly bounded on every root. The root partition need not
change with $J$.

Apply (27) at each finite $J$. Passing from $F-P$ back to $f_x$
costs at most $\sqrt m(e_J+C\gamma\sqrt r)$ in the normalized
signed sum and $C\sqrt{k_T}(e_J+C\gamma\sqrt r)$ in its initial
error estimate. Both tend to zero at fixed $m,r,q,\eta$. There
is no infinite-dimensional width assertion here. The logarithmic
costs are all $O(r^{1/4})$ after absolute constants. Conditional
on the matched vertices, Jensen permits independent signs on
unused coordinates for each list separately. Their bounds add,
giving the factor $2\sqrt m/l$ against (30). Multiplication by $r$,
integration of $(1-t)^{-1/2}$, and the geometric sum of restrictions
give $O(r^{5/4}Q/\sqrt s)$ as claimed.

### Additional checks of the inputs to (27)

I checked the coupling and the shifted use of the exponential
estimate as supporting steps. In (24) a fixed earlier child $B$
determines the entire ancestral sequence of covariance increments,
including any zero variances. The joint measure on this path and
the increments is dominated by the product Gaussian measure for
that fixed path. Every conditional transition factor is at most
one. Dividing by $\Pr(B)$ suffices because the intervening ordinary
transitions and the next cell draw carry no further information
about the old increments given $B$. Convolution then preserves the
density bound. The random excess beyond $(2C_*+2)k_u$ in the log
density bound has expected positive part at most $e^{-2k_u}$.
Cauchy–Schwarz against $2\sqrt{a_t}$ costs at most
$2\sqrt U e^{-k_u}$. The terminal exponential bound uses that each
new covariance is known **before** its fresh draw. Choosing a child
after that draw preserves the expectation of the already evaluated
exponential.

In (28) the column divergence is charged by the decrease of
$\mathbb E\mathrm{KL}(Z\Vert\rho)$ still unresolved at the parent,
with each one-step decrease used at most twice. The rank
telescoping depends only on one-step refinements and one terminal
squared mass. Shifting the contiguous range of levels therefore
preserves the bound. Extra codes leave the centering and conditional
Jensen identities intact. This checks the use of the exponential
estimate, treating that estimate as a premise. Keeping the
$\lambda_j$ and their bounds fixed across roots in (27), as the
revision does, is important. A random coefficient inside an
unconditional deterministic right side would be ambiguous.

### Finite checks for the appendix

The expanded draft's command reproduced 19,600 cases of the two
maxima, including 3,600 good cases, and 320 recurrence checks.
On the revised draft with the same environment as above, the
following exact checks gave 10,000 pairs of two-action score and
scale arrays, 2,704 satisfying (34), 3,456 allowed pairs of winners
there, including 1,224 with a raw tie, and 25 binomial corrections.
They test the algebra of (34)–(35) and the recurrence independently
of the probabilistic estimates. No data, splits or random draws
are used.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as Q
from itertools import product
from math import comb

counts = [0,0,0,0]
# Score units 1/64, e=1/64 and gamma=1/8.
for g0,g1,a0,a1,s0,s1 in product(*([range(-2,3)]*4+[range(4)]*2)):
    g, G, s = [g0,g1], [a0,a1], [s0,s1]
    u = [x-8*(1+y) for x,y in zip(g,s)]
    v = [x-8*(1+y) for x,y in zip(G,s)]
    P = max(0,max(y-x-1 for x,y in zip(u,v)))
    F = max(max(v),max(u)+P-1)
    distributed = v + [x-1 for x in u] + [x+y-z-2 for x in u for y,z in zip(v,u)]
    assert F == max(distributed) and abs(F-P-max(u))<=1
    assert abs(F-P-max(g))<=1+8*(1+max(s))
    counts[0] += 1
    if max(abs(y-x) for x,y in zip(g,G))>1:
        continue
    assert P==0 and F==max(v)
    counts[1] += 1
    for i,a in product(range(2),repeat=2):
        if g[i]==max(g) and v[a]==max(v):
            assert 8*(s[a]-s[i])<=2
            counts[2] += 1
            counts[3] += g[0]==g[1]
print("all, good, winner pairs, pairs with raw tie",*counts)

checks=0
for m in [5,6,8,11,16]:
    for p in [Q(0),Q(1,2*m*m),Q(1,m*m),Q(1,2),Q(1)]:
        mass=[comb(m,j)*p**j*(1-p)**(m-j) for j in range(m+1)]
        main=sum(Q(min(j,4),4)*w for j,w in enumerate(mass))
        tail=sum(Q(max(0,j-4),m)*w for j,w in enumerate(mass))
        assert p==Q(4,m)*main+tail and tail<=m**4*p**5
        assert p>Q(1,m*m) or tail<=Q(1,m**6)
        checks+=1
print("binomial corrections",checks)
PY
~~~
