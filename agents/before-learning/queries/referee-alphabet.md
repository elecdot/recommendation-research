# Referee report on sampling with a growing alphabet

## Second review of the logarithmic width bound

25 December 2026. This update supersedes the first verdict below. I reviewed [the revised draft](alphabet.md) at SHA-256 `2b1f497b082d35641545ffa519c936cd42a8545f9b89888b83d75e0aa4dcf447` on base `a654dde`. The update uses the revised equation and section numbers.

**Verdict.** I find no blocking gap in (1)–(23) or the fixed-population extension. Width $O(\log(2uv))$ is sharp for $u=v$. The scalar sampling size is $O(r^5\log^2(2q)/\varepsilon^2)$, capped at $n$. For $n\ge C_0 r^2$, the all-estimators lower bound is $\Omega(\min(n,r\log^2 q/\varepsilon^2))$ under the stated restrictions on information and accuracy. The arity exponents still differ. The median or a different statistic of the sample is covered by §9, which uses a different construction from §8.

**One source correction matters.** In the version checked, §8 incorrectly identifies Barak et al.'s sample denominator as $s(s-1)$. Their exact normalization is given below. The contradiction survives. I checked the [arXiv v2 TeX source](https://arxiv.org/src/0911.5526v2) directly because PDF text extraction can drop the expectation symbol.

### What the earlier CSP statements actually say

In [Barak et al., §3 and Theorem 4.1](https://arxiv.org/pdf/0911.5526#page=10), retained predicates are multiplied by $\delta^{-k}$ and the sum is divided by the **original** total predicate norm. Their conclusion concerns $|\mathbb E\,\mathrm{opt}(\mathcal P_U)-\mathrm{opt}(\mathcal P)|$. See `propsdp.tex` lines 1129–1132 and 1175–1185. [Definition 8.1 and Theorem 8.2](https://arxiv.org/pdf/0911.5526#page=20) give the slot condition and the same sample rate. The latter writes $\beta$-dense where the parameter is otherwise $\Delta$. Take $\beta=\Delta$. The proof fixes the arity and mentions sampling with replacement, while both theorem statements specify a uniform subset. The example applies to both conventions. [The author's copy](https://www.dsteurer.org/paper/subsample.pdf#page=10) uses the same normalization.

For (19) every predicate depends on both vertices and has norm one. Each fixed vertex in either slot has precisely $n-1$ completions, so $\Delta=n-1$ works with density constant one. If $V_s$ denotes the optimum divided by $s(s-1)$, their restricted optimum is exactly
$$
 \mathrm{opt}(\mathcal P_U)
 =\frac{\delta^{-2}s(s-1)}{n(n-1)}V_s
 =\frac{1-1/s}{1-1/n}V_s,\qquad \delta=s/n .
$$
There is a direct finite contradiction using this formula. Let $P_S$ count unordered pairs of sampled rows in the same $(l,k)$ cell. The number of minority rows is at most $P_S$. All other rows can succeed on every column. Equal cell populations give
$$
 \mathbb E P_S=\binom s2\frac{n/h^2-1}{n-1}\le\binom s2/h^2 .
$$
The full off-diagonal sum is at most $3n^2/4$. Hence
$$
 \mathbb E\,\mathrm{opt}(\mathcal P_U)-\mathrm{opt}(\mathcal P)
 \ \ge\ \frac{(1-1/s)(1-(s-1)/(2h^2))-3/4}{1-1/n}.
$$
Fix $\varepsilon=1/16$. For **any** proposed absolute $C$, take $n=2h^2 2^h$, $q=2^{2h}$ and $s=\lceil\varepsilon^{-C} n\log(q)/(n-1)\rceil$. Then $s/n$ satisfies the printed inequality, $s\le n$ eventually, and the displayed lower bound tends to $1/4$. With replacement the probability of any repeated vertex is $O(s^2/n)=o(1)$, with nonnegative scores even on the exceptional event. The conclusion therefore fails uniformly in growing $q$ in the versions checked. This does not address fixed alphabets, arbitrary polylogarithmic rates or the separate relaxation results.

The missing logarithm can be localized. The stated [Lemma 8.5](https://arxiv.org/pdf/0911.5526#page=20) uses $\delta_0=\varepsilon^{-c_0}\log(q)/\Delta$. The [greedy algorithm after Lemma 8.11](https://arxiv.org/pdf/0911.5526#page=25) specifies $\alpha=\varepsilon^{c_1}/\log(q)$ and wants $\alpha |U|/m\ge\delta_0 n$. Substitution requires
$$
 |U|\ge m\varepsilon^{-c_0-c_1}\log^2(q)n/\Delta.
$$
See `propsdp.tex` lines 2672–2679 and 3085–3097. Treating $\alpha/m$ as a polynomial in $\varepsilon$ alone discards its dependence on $q$. Restoring that factor alone does not validate all the remaining proof steps.

Indeed the same example contradicts the [fixed family conclusion in Lemma 8.6](https://arxiv.org/pdf/0911.5526#page=21) directly. Each fixed assignment has mean restricted score at most $\mathrm{opt}(\mathcal P)$, since the finite-population multiplier above is at most one. Replacing one sampled vertex changes its restricted score by at most $2/s$. Reveal the $s$ draws without replacement, coupling completions by a transposition. The conditional range length per draw is at most $2/s$, so the centered moment generating function is bounded by $\exp(\lambda^2/(2s))$. It follows by the exponential maximum inequality that a fixed family $\Psi$ gains in expectation at most $\sqrt{2\log|\Psi|/s}$ over the full optimum. Use the lemma's $c=4$ and $\varepsilon=1/16$. A family of size $\exp(\varepsilon^4 s)$ plus the allowed additive $\varepsilon$ cannot cover the limiting gap $1/4$. If exact integer sample size is required in that lemma, for any positive proposed exponent $C$ round $s$ up as above and set $\varepsilon_h=(n\log(q)/(s\Delta))^{1/C}$, tending to $1/16$.

### Width proof with moving row and column laws

* **Filtration and tilt.** The local minimization, two-sided bracket and unconditional sign-maximum argument survive the change from $K_t$ to $k_t$. No base spectral filtration is now needed. Each competing partition still costs only $\exp(C k_t)$ indices per parent. For $p'_t$ in (6), conditional entropy can drop at most as far as at $p_{t+1}$ even though the individual replacements do not form a filtration. The entropy inequality in §2.2 holds separately on every realization, so the new row law may depend on the scores. Cauchy–Schwarz over levels and paths bounds (5) by $C\sqrt{\log(2v)L}$. Equation (8) needs the recorded bin and the flag. In (9), $R$ is known at conditioning time, and the centered error divided by two is the midpoint of the error and the negative of its conditional mean. On zero-weight coordinates the equalities need hold only on the support of $R$.
* **Moving spectra.** Write $a=\|\sqrt{R'}-\sqrt R\|_2$ and $b=\|\sqrt{\rho'}-\sqrt\rho\|_2$. Conditional on the parent, the two single-factor changes in $\langle B'-B,Q\rangle_F$ have expected sum at least $-\mathbb E(a^2+b^2)/2$ by the row and column truncation identities. The mixed change costs at most $ab$ pathwise by Cauchy–Schwarz. The variational bound thus proves (11) with constant two. No independence of the refinements is assumed. For shift $j$, telescope the old positive term $F_{k_{t+j}}$ against the next negative term at precisely the same rank. The outer terms cost at most one in total and the intervening losses at most $2(\log u+\log v)$. The second part of (10) follows from $k_\ell s_{t,k_\ell+1}^2\le2W_{t,\ell}$. It is convenient to declare $W_{t,\ell}=0$ for negative indices.
* **Packing.** For (12) and (13) pack separately within each dyadic bin $h$, using the common radius $C\sqrt{h/k}$ until the final comparison to $1+\mathrm{KL}$. The laws of the empirical and Gaussian reconstructions used for packing can be pushed through any fixed linear maps. Their prior is fixed on the parent atom, even though the set of possible descendant targets may be large. The target laws have relative entropy $O(k)$, so every required translate has prior mass at least $\exp(-C k)$. Maximal disjoint packing gives centers among actual targets. This last choice preserves the unit bounds used for multiplier rounding.
* **All retained ranks.** In (17) the same Gaussian input is sent to every rank. Each row's variance after undoing its weight is at most one by the squared row-length bound and $v_\ell\le1$. With $0<c\le1/4$, $(1-2c v)^{-1/2}-1\le C v$ on $0\le v\le1$. A single convex packing set controls the weighted sum over all ranks, including the geometrically weighted repetitions after full rank. Its threshold depends only on the parent. Doubling the radius divides the exponent by four, independent of $\eta$. Summing in $t$ gives
$$
 \sum_t\mathbb E H_{t,j}
 \le C L\left(\sum_{a<0}2^a+j+1\right).
$$
  Hence the cost of selecting a particular $j$ in (17) is at most $C 2^{\eta j}L\sum_{a\ge0}2^{-\eta a}(2+a)$. Taking $\eta$ small at the end is legitimate.
* **Large ratios.** For $g\ge1$ the $\delta_g$ have nonnegative entries and disjoint supports. In §6.1 the fourth power of the scale is bounded by $C m^2(1+\log(1/m))^2\le C' m$. Choosing $c_2$ so that twice the scaled argument coefficient is at most one permits the quartic contraction of $\Psi$. The summable rounding term follows from the pointwise unit bound. For §6.2 the high-block errors add by Minkowski with weights $2^{-3g/2}$. In the low blocks the mean contribution to the Gaussian divergence is bounded by $C k\sum_g2^{-5g}$, the variance contribution by $C k\sum_g(10g+1)2^{-4g}$. Independent Gaussian coordinates for each pair $(g,\ell)$ justify adding variances even when two groups share a singular direction.
* **Middle blocks.** The left singular projections give exactly $J_t$ by the Frobenius identity. The number of shifts per group is $8g$, so their total weighted cost is finite. If $S>0$ then $J_t>0$. Restricting the prior to all possible descendant bins of the parent can only lower the divergence. Expanding $\log(\theta/\eta)$ and using $d\log(1/d)\le1$ gives $S\kappa\le C B+J_t$. Thus $S^2(1+\kappa)/b^2\le C(B+J_t)$ since $S\le C B$ and $B\le b^2$. This controls the error for the sum of groups with a single code.
* **Combining two errors.** Both high-ratio approximants must be included in the same partition. The quadratic estimate with $j=0$ controls the exponential excess below unit squared error. For $j\ge1$, the first and third terms in the tail split have denominators $\exp(c_1j/36)-1$ and $\Psi(c_2\sqrt j/6)$ after (9), respectively. The reciprocal of each is at most an absolute constant times a decaying exponential. The remaining term costs $O(2^{-j}L/j)$. Choosing $\eta$ as in §7 makes the sum of these tails exponentially small in $j$ after summing over levels. No factor equal to the number of levels survives.

The argument in §1 now gives $r^{3/2}\log(4d q^r)$ in (2). For $d=1$ this is $O(r^{5/2}\log(2q))$. The previous review's conversion to Bernoulli retention works with $\lambda=C r^5\log^2(2q)/\varepsilon^2$ as well. The extra §10 transfers also check out. The independent question sets in a free game allow conditioning on the other strategies' domains and then enlarging the class to all column laws. A repeated question can use a common best response at all its copies. The convex extension uses a conditional affine minorant, whose intercept is a martingale. The rounding argument uses the martingale square identity up to at most $mq$ support reductions, with each two-entry row displacement having squared $\ell_1$ norm twice its squared Euclidean norm.

### Lower examples and quantifiers

For (19), averaging over all columns with diagonal pairs temporarily included is legitimate for every fixed assignment. If two paired first tests pass, the two different words disagree on half the linear tests, and both compare against the same bit of $b_j$. Removing diagonal pairs perturbs the value by at most $1/n$ under either convention. The conditional sample calculation uses independent draws of **positions** including their independent $w$'s. One may first optimize over this artificial set of positions, then couple to distinct original vertices. Conditional on no repeated vertex the models agree. The second and fourth moments in (20) are correct, with fourth moment $x+3s(s-1)/h^4$. Bounded differences has exponent $-s x^2/2$ at deviation $x$. The claimed high-probability limit requires $\min(s,h^2)\to\infty$ and $s^2/n\to0$ in this coupling proof. Tiny fixed $s$ under $s^2$ normalization can behave differently. For instance $s=4$ gives value $3/4$ on collision-free cells. The all-one table alone rules out any bounded $s$ at vanishing error in that normalization. The width example has an attainable score of one on positive signs and exactly $1/2$ on negative signs, yielding $h/4$ in expectation.

The free game calculation admits an exact argument for each first-question subset. For every complete opposite-bit pair the loss is at least half a success, and the majority construction attains all these bounds simultaneously. The expected number of complete pairs is $s(s-1)/(2(2h^2-1))$. This proves (21). In [Aaronson, Impagliazzo and Moshkovitz, Theorem 45](https://arxiv.org/pdf/1401.6848#page=33) and [the author's Theorem 42](https://www.scottaaronson.com/papers/ammm.pdf#page=33), the size is proportional to $\log(|A|+|B|)$ at fixed accuracy. Here $|A|=|B|=2^h$, and sizes of order $h$ meet both question-set caps eventually. If exact integrality is wanted, round up $s$ and lower $\varepsilon$ continuously to realize that integer. Sampling the second set independently cannot decrease the expected value for the fixed optimal strategy on the first restriction. Thus [Corollary 46](https://arxiv.org/pdf/1401.6848#page=35) fails too, for example at $\varepsilon=1/16$. This addresses quantitative subsampling only. [Bernasconi et al., §1.1](https://arxiv.org/pdf/2608.00203#page=4) discuss a separate arity issue and a polynomial-size bound adequate for the complexity application.

For (22), conditional on exactly one first-kind vertex the two tested vertices are uniform and independent across the kinds. The extra $r-2$ slots only contribute multiplicity. In the exact-frequency alternative, the conditional optimum equals $3/4+\delta/4$. Pair every minority bit with one majority bit at its $(x,y)$, leaving fraction $\delta$ unpaired. The paired rows average at most $3/4$ and the rest at most one. This matches the strategy in the draft. Since $\alpha_{n,r}\ge1/3$, the stated separation is at least $8\varepsilon/3$.

Under a random permutation, even an adaptive rule observing types can be supplied an ordered list without replacement and private coins. An early stop can be padded. The scope of “arbitrary feedback” here is feedback computable from those data. Index advice or an oracle revealing uninspected types could change the problem. For the binary matrix mixture the same hidden matrix must govern **all** first-kind draws. Expanding the product for two independent matrices gives (23), including the $1/r$ factor. For $d=\operatorname{rank}G$,
$$
 \Pr(Gy=0)=\frac{2^{h-d}-1}{2^h-1}\le 2^{-d}.
$$
Negative correlations can occur but $1+\delta^2 c_G$ stays positive. Factoring low-rank matrices through the indicated space gives the claimed count. As a uniform numerical choice, $s\delta^2\le r h^2/1024$ makes the two displayed excess terms sum to less than $0.023$, using $\sup_{h\ge1}h^2 2^{-h/4}<20$. The total variation before coupling is then below $0.076$. This leaves ample room for the two coupling costs at large $n$ and for truncation under a worst-case expected budget.

**Fixed $n$.** The free-game comparison used here follows from the width proof above, independently of the lower examples. It holds for arbitrary finite iid laws via two-sample symmetrization. At fixed $F$ the two empirical question lists are independent. Even if identical questions are repeated, assigning a common best response to all copies in each list preserves a maximum. Markov transfers the population gap to a gap of at least $(8-1/2)\varepsilon_0/3>2\varepsilon$ except for probability $0.01$ under each law. The number of first-kind observations in a padded strategy is hypergeometric. For the moment bound, first replace the possibly negative $c_G$ by $2^{-d}$ and only then apply the nonnegative factorial-moment expansion. This yields the same total variation upper bound with $s\delta^2/r$ in the exponent. The two test errors would be at most $1/3+0.01$ each, impossible at total variation below $1/4$.

Lastly,
$$
 rh^2/\varepsilon_0^2=\min(rh^2/\varepsilon^2,n/A^2).
$$
When the width of the word is capped by population size, $h\ge\sqrt{n/r}/(128A)$ for large enough $C_0$, so the first term is at least $n/(4A^2)$. Otherwise $h\ge(\log_2 q)/2$. This proves the asserted order uniformly for the stated $n,r,q,\varepsilon$. It costs an absolute constant depending on the absolute choice of $A$.

### Independent exact check of (23)

I reproduced the two §11 checks in the revised draft with the stated root lock and one thread. I also enumerated all three-observation transcripts at $\delta=1/2$ for $h=1,2$ and $r=2,5$. All types of the second kind can be collapsed into a single state because their likelihood ratio is one. The direct mixture second moments were $67/64$, $403/400$, $10423/10368$ and $20267/20250$ in loop order. Each agreed exactly with the correlation expression. CPython 3.12.16, root lock as in the first review, no external data, split or random draws.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as Q
from itertools import product
from math import prod

def dot(x, y):
    return (x & y).bit_count() % 2

for h, r in product((1, 2), (2, 5)):
    V = range(1 << h)
    matrices = list(product(V, repeat=h))
    XY = list(product(V[1:], repeat=2))
    def parity(F, x, y):
        return sum(dot(y, row) for i, row in enumerate(F) if (x >> i & 1)) % 2
    c = [Q(sum((-1)**parity(F, x, y) for x, y in XY), len(XY))
         for F in matrices]
    # Each state stores its null probability numerator and twice its
    # likelihood ratio under each F. Collapse all second-kind types.
    states = [((r-1)*2*len(XY), [2]*len(matrices))]
    for x, y in XY:
        for bit in (0, 1):
            states.append((1, [2 + (-1)**(bit + parity(F, x, y))
                               for F in matrices]))
    num = 0
    for sample in product(states, repeat=3):
        weights, vectors = zip(*sample)
        num += prod(weights)*sum(map(prod, zip(*vectors)))**2
    direct = Q(num, (r*2*len(XY))**3 * (8*len(matrices))**2)
    assert direct == sum((1 + z/(4*r))**3 for z in c)/len(c)
    print(h, r, direct)
PY
~~~

## First review of the earlier proof

25 December 2026. I reviewed §§1–7 of [the width and sampling argument](alphabet.md) at SHA-256 prefix `574401f4cfee`, an uncommitted file on base `b41bfaa`. Equation numbers below refer to that draft. This is an independent internal proof check.

**Verdict.** I find the width bound (1) and the finite-population estimate (2) valid as stated for finite sets, positive integer dimensions and $1\le s\le n$. The width costs $\log^{3/2}(2uv)$. Squaring the resulting accuracy bound gives $O(r^6\log^3(2q)/\varepsilon^2)$ vertices for the scalar optimum. I found no implicit dependence on the row count, column count, minimum nonzero atom mass or $\log(1/\varepsilon)$. The argument proves coexistence of the three desired dependencies. Sharp joint powers of arity and alphabet remain open on this evidence.

I would make three details explicit before circulation.

* The filtration competes against a different partition at **one** level at a time. All errors for these competitors are bounded using the same original minimizer. The changed partitions need never be nested with one another.
* In §3 the innermost radius bin for $z_s$ still needs a relative net of the ball of radius $2^{-t}$. In §6 take $N_t(0)=0$ on the zero error space when $m_t=0$.
* Include the conversion to unordered tables and independent retention below. It prevents an unnoticed factorial or a random normalization from entering the comparison with Bei and Wu.

### Scope of the open question

[Bei and Wu, §8](https://arxiv.org/pdf/2611.03468#page=32) ask in particular if one can keep the optimal accuracy exponent with polynomial arity dependence and polylogarithmic alphabet dependence. Their [model and Theorem 3](https://arxiv.org/pdf/2611.03468#page=5) count one table per unordered $r$-set and use independent retention. Their [Corollary A.5](https://arxiv.org/pdf/2611.03468#page=35) gives the inverse-square worst-case lower bound on examined variables for fixed $r\ge2$, already with two labels, for small enough error and large enough populations. The draft answers the coexistence question.

[Bernasconi et al., Definition 2.1](https://arxiv.org/pdf/2608.00203#page=7) use distinct ordered tuples and normalize by $n^r$. Their [Theorem 3.3](https://arxiv.org/pdf/2608.00203#page=9) bounds $|\mathbb E\,\mathrm{OPT}(S)-\mathrm{OPT}|$ for a uniform fixed-size subset, using order $r^{12}\varepsilon^{-6}\log^2(qr^2/\varepsilon)$ vertices under a population lower bound of order $r^{24}\varepsilon^{-13}\log^4(qr^2/\varepsilon)$. The draft controls the expectation of the absolute error, with a larger exponent on the alphabet logarithm. These comparisons check the stated question and two source theorems. They do not establish priority.

For Bei and Wu's convention, put $g_e/r!$ on each ordering of $e$ after permuting the input labels accordingly. Then the normalized ordered optimum on **every** nonempty $U$ equals $\mathrm{Opt}_g(U)/|U|^r$ exactly. A vertex with a smaller alphabet can duplicate any one allowed label as often as necessary. None of this requires increasing the entry bound.

To obtain their sampling convention too, take $0<\varepsilon<1$, $\lambda=C r^6\log^3(2q)/\varepsilon^2$ and retain independently with probability $p=\min(1,\lambda/n)$. The case $p=1$ is exact. Otherwise $M=|S|$ satisfies $|M-\lambda|\le4\sqrt\lambda$ except with probability at most $1/16$ by Chebyshev. On this event $\lambda/2\le M\le2\lambda$ and
$$
 |(M/\lambda)^r-1|\le \exp(4r/\sqrt\lambda)-1\le\varepsilon/2
$$
for large enough absolute $C$. Conditional on any such size, (2) gives expected absolute error at most $\varepsilon/8$ for the normalized optimum, by increasing $C$ if needed. Markov bounds the probability of error above $\varepsilon/2$ by $1/4$. The normalized optimum has magnitude at most one. Replacing denominator $M^r$ by $\lambda^r$ costs at most another $\varepsilon/2$. Since $n^r/\lambda^r=p^{-r}$, the total failure probability for the requested rescaling and size cap is at most $5/16<1/3$.

### Audit of the reduction

The differentiated row can be summed before taking an absolute value because every term for a fixed slot and remaining tuple contracts with **the same** product of the other rows along the segment. Missing and repeated tuples have zero coefficients. The sum of entries in each other row is at most $1/l$, giving $l^{1-r}$ after contraction. The two sets whose support functions are compared are $BZ_w$ and $BZ_{w'}$. They are compact convex, which is essential. This provides a pointwise match for the original, possibly nonconvex, payoff sets in both directions by the segment bound.

For each block the dual ball is the convex hull of $2d q^{r-1}$ signed basis vectors scaled by $l^{1-r}$. Uniformly averaging over the $rm^{r-1}$ blocks leaves a prefactor $r(m/l)^{r-1}$. Opposite signs in equal proportions realize zero simultaneously. This last fact permits the factor two for absolute values even though the general width lemma is one-sided. The support class is fixed before drawing the sample pair. After conditioning on their intersection and union, uniform matching followed by fair orientations gives the uniform balanced split by permutation symmetry. Each of the two lists separately has independent signs. Their dependence on one another costs only the triangle inequality. With $k$ pairs,
$$
 \mathbb E\sqrt{k}/l\le\sqrt{\mathbb E k}/l=\sqrt{1/l-1/m}.
$$

For $l\ge r$, the ratio of consecutive sizes is at most $1+2/r$ and, up to the last truncation, at least $1+1/r$. Below $2s$ total size, Cauchy–Schwarz over $O(r)$ steps gives the required correction. When $n\ge2s$, the geometric-series factor $[1-(1+1/r)^{-1/2}]^{-1}$ is $O(r)$, multiplying $\sqrt{2/(rs)}$. For $s<r$ and $s<n$ the reciprocal gap is at least $1/(s(s+1))$. Thus the small and exact sample cases are covered. A scalar maximum admits deterministic labels by multiaffinity. The multi-coordinate set comparison in (2) is for fractional assignments only.

### Audit of the width argument

#### The variational step and the sign process

All partitions are partitions of one finite sign space. Fix the map $\xi\mapsto Z$ and the terminal tie-breaking rule once. The base filtration is admissible for a universal $C_*$. For a competitor changing level $t$, the previous partition and the next partition stay fixed, even though the old and new level $t$ can be incomparable. The join with $\mathcal F_t$ is allowed since $\mathcal F_t\subseteq\mathcal F_{t+1}\subseteq\mathcal G_{t+1}$. If the codes and base cost at most $C_1 K_t$ in log cardinality on any parent, the new total log cardinality is at most $(C_*/2+C_1)K_t$, with an even smaller bound at $t=0$. The coding estimates below have no dependence on $C_*$. One absolute choice works throughout.

Write $c=1/\sqrt2$. The only changes in (4) are the terms $D_{t-1},D_t,v_t$, with the first absent at zero. Inserting the original two increments and the reverse new one into the path from $M_{t-1}$ to $M'_t$ justifies the triangle inequality for the **images under $f$**. With (5), summation gives explicitly
$$
 (1-c)\sum_t\sqrt{K_t}D_t
 +(15-9\sqrt2)\sum_t\sqrt{K_t}v_t
 \le (18+\sqrt2)\sum_t\sqrt{K_t}E_t .
$$
Both coefficients are positive. The shift loses no terminal term because $v_N=0$.

For an increment $g$ chosen using the signs, take the deterministic list of all its possible nonzero $H$-normalized values. Every list entry has a Rademacher sum with variance proxy one since $\mu_i=c_i^2$. If $W$ is the maximum absolute sum on this list, taken to be zero for an empty list, then for $a>0$
$$
 \mathbb E\big|\textstyle\sum_i c_i\xi_i g_i\big|
 \le a\,\mathbb E\|g\|_H+2\mathbb E(W-a)_+ .
$$
The second term is at most $4\exp(C_0K-a^2/2)/a$ by a union bound and tail integration. Taking $a=\sqrt{2(C_0+2)K}$ suffices. For differences use $K=K_t$ and $C_0=2C_*$, as they are measurable one level later. The excesses sum to an absolute constant. This avoids conditioning the signs on the partition that selected $g$.

#### Spectral estimates and entropy

In orthonormal coordinates $T$ has entries $\sqrt{\mu_i\nu_j}\,A_{iajb}$. For $s\ge2$, $k_s\lambda_s^2$ is at most four times the squared singular mass in the preceding block. The first two maxima together cost at most three times the first squared singular value. Thus $\sum_s k_s\lambda_s^2\le4D$. For a fixed block $z_s$, the total of all weighted errors from omitting it at levels $t<s$ and approximating it at levels $t\ge s$ is at most
$$
 C\sqrt{k_s}\lambda_s(\|z_s\|_X+2^{-s}).
$$
The two series have geometric decay $2^{-|s-t|/2}$. Binning the radius and coding the innermost ball to accuracy $O(2^{s-2t})$ suffices. The cumulative log cardinality including earlier codes stays $O(k_t)$, since $\sum_{s\le t}2^s(1+t-s)=O(2^t)$ and $(t+1)\log(t+2)=O(2^t)$. Revealing all signs at $N$ costs $O(k_N)$. For any such reconstruction $h_t$ of $TZ$ the estimate
$$
 \mathbb E\|T(Z-M_t)\|_Y\le 2\mathbb E\|TZ-h_t\|_Y
$$
holds on every refinement by conditional Jensen. This validates the use of (6) after minimization.

The expected KL divergence between two nested means of a simplex vector equals the difference of their expected entropies. A zero coordinate on a parent vanishes on every child. The two-step intervals charge each entropy drop at most twice. Thus $\sum_t\mathbb E B_t\le 2\log v$, $\sum_t\mathbb E r_t^2\le4\log v$ and $\sum_t\mathbb E A_t^2\le4\log u$, including the initial unconditional mean. Applying Cauchy–Schwarz to the tail singular values costs $O(\sqrt{L\log v}\sqrt D\,2^{-L/2})$ in (8). The relative-net term costs $O(\sqrt{LD}\,2^{-L})$ by shifting (6) one step either way, including $M_{-1}$ separately. The additive floors cost $O(\sqrt L)$. The rank-$O(k_t)$ codes can afford $O(L)$ bits per dimension and the extra radius-bin index. No factor counting the levels enters.

#### Covers and the predictable projections in §5

When $0<b<K$, $\lfloor K/b\rfloor\ge K/(2b)$. Symmetrizing the empirical mean and using the scalar sign moment bound pointwise costs at most $C d\sqrt{pb/K}$ in expected $L^p$ norm. For a ball attaining probability at least $1/2$ under the target product law, binary data processing implies prior probability at least $\exp(-2K-2\log 2)$. The **same** prior product law works for each center in a packing at fixed $b,d,K$. Union over radius bins follows this packing argument. For $b\ge K$, zero is within distance $d$ of the target mean. The other cover uses a Gaussian of covariance $I/K$. For a symmetric ball $B$ in the induced seminorm, averaging the two translations gives the density multiplier
$$
  e^{-K\|x\|^2/2}\cosh(K\langle g,x\rangle)\ge e^{-K/2}
  \qquad(\|x\|\le1).
$$
It applies also if the seminorm has a kernel. These are existence arguments for finite covers. They impose no requirement to draw from the posterior laws in the sampling algorithm.

For the projection most susceptible to a dependence error, fix $j,b$ and set $h=P_{Y^*}A_{\cdot\cdot jb}$. It has norm at most one pathwise. The nested subspaces give $\dim U_{t-L}\le\sum_{s=0}^{t-L}2^{s+L}<2k_t$ when $t\ge L$. Each orthogonal increment of the subspaces occurs in at most $L$ windows. Crucially, $Q_t$ is known on $\mathcal G_{t-1}$. Hence with $W_t=W_{t,jb}$,
$$
 W_t\le \mathbb E[\|Q_t h\|_H^2\mid\mathcal G_{t-1}],\qquad
 \mathbb E[\textstyle\sum_{t\ge s}W_t\mid\mathcal G_{s-1}]\le L .
$$
Choosing a projection after seeing $h$ could invalidate even the first inequality. For example, take $h$ uniformly one of two orthogonal unit vectors and project onto its orthogonal complement.

For ordered indices $t_1\le\cdots\le t_{m-1}$ their product of $W$'s is measurable at $\mathcal G_{t_{m-1}-1}$. Summing the last factor starting at $t_{m-1}$ thus costs at most $L$, **including repeated indices**. Recursion and the $m!$ possible orderings give the exponential moment at $1/(2L)$ bounded by two. Maximizing over the $v$ labels for each fixed $j$ now costs at most $2L\log(2v)$ in expectation. One may replace $M_{t+1,jb}$ by $Z_{jb}$ inside the expectation against $W_t$ by the tower property. Only after this replacement is it valid to use one maximum for all levels. Averaging over $j$ proves (12) without any independence between $Z$ and the winners. Cauchy–Schwarz then costs $O(\sqrt{L\log(2v)}\sqrt L)$ in (10).

#### Changes of winner and the last conditioning step

The large-$\sigma$ code estimates the **whole** score on those coordinates. Projected individual columns need not have entries bounded by one. On small-$\sigma$ coordinates, $TR_t x_t$ is an orthogonal projection of $Tx_t$ in $Y$ by singular decomposition. Masking the error after projection is contractive. The middle vectors are divided by their lengths only on the positive-weight support. The two normalized restricted measures combine by taking the weighted average of the $p$th powers. This proves (14) for the deterministic weight profile, irrespective of the filtration.

To track the powers in (15), set $z_{ia}=\|\alpha_i\|_1|\alpha_{ia}|$. Then $0\le z\le4$ and $\mathbb E_i\sum_a z_{ia}=A^2$. Weighted Hölder gives
$$
 \|P_\alpha e\|_H^2
 \le m_t^{2/p} N_t(e)^2
   \left(\mathbb E_i\sum_a w_{ia,t}z_{ia}^{p/(p-2)}\right)^{1-2/p}
 \le 4^{2/p}m_t^{2/p}N_t(e)^2 A^{2-4/p}.
$$
The small-mass scaling is exact for a single active coordinate on a row of probability $\delta$, with $w=e=\alpha=1$ there and all other entries zero. Both sides of (15) before the constant scale as $\sqrt\delta$.

The tower property gives $M'_t=\mathbb E'_t M_{t+1}$ and $p'_t=\mathbb E'_t p_{t+1}$. The centered product identity in §7 follows by bilinearity. The covariance term can have either sign, so the proof rightly bounds its norm. Subtracting $P_{a_t}TU$ from both ends of the displayed bracket in §7 leaves the two signed terms and the two nonnegative gaps. This proves $D'_t\le E_t+v'_t+v_{t+1}$. Only $(1-\mathbb E'_t)e_t$ is estimated by conditional Jensen in $N_t$, before applying the random row arrays. In particular $\mathbb E N_t((1-\mathbb E'_t)e_t)^2\le4\mathbb E N_t(e_t)^2$. On counting measure over levels times sign probability, the three Hölder exponents sum reciprocally to one. The resulting bound is
$$
 O\big(\sqrt{pL}\,(LD)^{1/p}(\log u)^{1/2-1/p}\big)
 = O(L^{3/2}).
$$
Here $p=\max(4,L)$ and $\log(LD)=O(L)$. If $u=1$ the changed-winner terms vanish. This closes (5) without moving a random multiplier through a conditional expectation.

### Counterexamples to tempting extensions

1. **Row-dependent column laws.** For $I=J=[m]$, $\nu_i=\delta_i$, $u=1,v=2$ and entries equal to the column label $\pm1$, each row can match its sign independently. Weighting by $1/\sqrt m$ gives width $\sqrt m$. The common $\nu$ in (1) matters.
2. **Integral maximizers in (1).** For one row and one column take the two scores $2x-1$ and $1-2x$, where $x$ is the probability of the first label. With negative sign the unique maximizing $x$ is $1/2$. The fractional selector in §2 is necessary even though the scalar CSP has integral maximizers.
3. **Dropping alphabet dependence.** For $u=1$, a single column with $v=2^m$ labels encoding all sign vectors gives width $\sqrt m$ on $m$ equally weighted rows with $c_i=1/\sqrt m$. There is also an obstruction for $v=2$. Take $J=\{0,1\}^m$ uniform and use the orthogonal functions $\chi_s(j)=(-1)^{s\cdot j}$ indexed by binary vectors $s$. Give row $i$ one action per $s$ with $s_i=1$, so $u=2^{m-1}$, and entries $b\chi_s(j)$ for $b=\pm1$. For a realized sign vector choose the column labels $\chi_{s^*}(j)$ where $s^*_i=\mathbf1_{\xi_i=1}$. The maximum score on row $i$ is precisely $s^*_i$. With $c_i=1/\sqrt m$ this gives width at least $\sqrt m/2$. These examples force a square-root logarithm in each parameter separately. They do not prove the $3/2$ exponent optimal.

### Finite check of the conditional product identity

I enumerated all multisets of four equiprobable terminal two-action score pairs in $\{-1,0,1\}^2$, all fine partitions of the four positions and all coarsenings. Permuting positions adds no cases. Within each row the second score can be subtracted from both actions, so the stored variables are the mean score difference, the probability that the first action wins including ties, and $V$. The code uses exact fractions. Across 29,700 partition chains and 58,905 coarse blocks, the identity and both bracket inequalities held. The covariance was negative on 171 blocks and positive on 12,391. This tests signs and conditioning independently of optimizer selection. It does not test asymptotic covering constants.

Run from the repository root with the checked code below, CPython 3.12.16 and `uv.lock` SHA-256 prefix `fbc425c3b208`. There is no external dataset, split or random seed.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from sys import version

def partitions(items):
    if not items:
        yield ()
        return
    first, *rest = items
    for groups in partitions(rest):
        yield ((first,),) + groups
        for k, group in enumerate(groups):
            yield groups[:k] + ((first,) + group,) + groups[k+1:]

def gap(scores, B):
    def avg(fn):
        return Fraction(sum(fn(*scores[i]) for i in B), len(B))
    d = avg(lambda x, y: x-y)
    p = avg(lambda x, y: x >= y)
    V = avg(lambda x, y: max(x-y, 0)) - p*d
    assert 0 <= max(d, 0)-p*d <= V
    return d, p, V

chains = blocks = negative = positive = 0
for scores in combinations_with_replacement(product((-1,0,1), repeat=2), 4):
    states = {B: gap(scores, B) for k in range(1, 5)
              for B in combinations(range(4), k)}
    for fine in partitions(range(4)):
        for coarse in partitions(fine):
            chains += 1
            for group in coarse:
                A = tuple(sorted(sum(group, ())))
                d, p, V = states[A]
                total = covariance = 0
                for B in group:
                    e, q, W = states[B]
                    step = max(e, 0)-max(d, 0)
                    assert p*(e-d)-V <= step <= q*(e-d)+W
                    total += len(B)*W
                    covariance += len(B)*(e-d)*(q-p)
                assert len(A)*V == total + covariance
                blocks += 1
                negative += covariance < 0
                positive += covariance > 0
print(version.split()[0], chains, blocks, negative, positive)
PY
~~~
