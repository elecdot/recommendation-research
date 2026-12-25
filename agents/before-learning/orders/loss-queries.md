# Counting logistic probes for a balanced split

25 December 2026, UTC+8 · [Balanced objective](setting.tex) · [Moment approximation](precision-upper.tex) · [Small support argument](small.tex)

This note considers a mathematical oracle on synthetic fixed binary tables. All statements use the uniform measure on each dimension, even numbers of rows $N$ and items $M$, and unlimited computation. Query one named item $j$ with arbitrary real $w$ obeying $w_j=0$, $\|w\|_1\le 1$. The response is within $\delta$ of
$$
 L_j(w)=\mathbb E_i\left[\log(1+\exp(w^\top X_i))-X_{ij}w^\top X_i\right].
$$
A query counts one averaged loss evaluation, however many entries that might require. There is no sampling assumption on the errors. The list of row sizes is given. In fact their histogram suffices. An item split $y$ has score $F(y)$ after optimizing the users, and $\Delta=\max_y F(y)$. For a balanced sign vector $y$,
$$
 F(y)=\min_{c\in[-1/2,1/2]}\mathbb E_i|M^{-1}X_i^\top y-c|.
$$
Indeed put the top half of the row scores in the first group and subtract a median. Alternatively write $z=2X_i-\mathbf 1$ and $S_y=\sum_l y_l z_l$, so $F(y)=(2M)^{-1}\min_c\mathbb E|S_y-c|$. A minimizing $c$ can be an even integer between $-M$ and $M$.

## Results

1. **Bounded precision.** For $\delta\le\exp(-C/\varepsilon)$, a randomized, nonadaptive procedure estimates $\Delta$ to absolute error $\varepsilon$ with at most $\exp(C'/\varepsilon)$ probes, independent of $N,M$. It can alternatively return an item split within $\varepsilon$ of optimal with at most $M\exp(C'/\varepsilon)$ probes. These are worst expected loss guarantees. Changing constants gives any fixed success probability below one. Conversely delivering the split for small constant error requires at least order $M/\log(2/\delta)$ probes when $0<\delta\le1$. The exact lower bounds below also apply at positive error. These bounds leave a precision-dependent gap.
2. **Exact real responses.** Over all finite dimensions, the optimal randomized count for worst expected loss $\varepsilon$ is $\Theta(\varepsilon^{-1/2})$ for each task. For deterministic methods the count is $\Theta(\varepsilon^{-2/3})$. The upper bounds use nonadaptive probes, and the lower bounds allow arbitrary adaptation. The distinction concerns exact values with unlimited precision, even in the query vectors. An exact real response can convey an entire marginal. The count is strongly model-dependent.
3. In both results the upper bounds for the item decision need no side information beyond dimensions and row sizes. The lower bounds for the **decision** survive disclosure of the full joint distribution of all user responses on a uniform item, with the names of users retained. This gives the column multiset, hence the optimal value but potentially no correspondence to item names. The value lower bounds use only the row-size information. Supplying the full distribution of response rows on named items would directly give both tasks.

The constants above are absolute. Worst-case query bounds count a maximum number of queries, not an expected budget. The rates concern small positive $\varepsilon$ over unrestricted input sizes.

## 1. A stable finite difference on every proper set

Take any nonempty proper set $S$ of $k$ distinct items. Choose $j\notin S$. Let $K=k$ for even $k$ and $K=k+1$ otherwise. Write the $K$ indices $a_1,\ldots,a_K$ using the elements of $S$ once, duplicating one when $k$ is odd. Take signs $b_l$ half positive and half negative. Use the mixed difference
$$
 D_S=\sum_{A\subseteq[K]}(-1)^{K-|A|}L_j\left(K^{-1}\sum_{l\in A}b_l e_{a_l}\right).
$$
All queries obey the radius bound and $K\ge2$. The linear part cancels. On any row missing one required bit the remaining terms cancel in pairs. Hence $D_S=d_K\,\Pr(X_S=\mathbf 1)$, where $d_K$ is the same difference of $f(x)=\log\cosh(x/2)$ on the all-positive row.

In fact $|d_K|\ge e^{-9K}$. For even $n$,
$$
 \frac{(1+x/(2n))^n+(1-x/(2n))^n}{2}
   =\prod_{l=1}^{n/2}\left(1+x^2/u_l^2\right),
 \qquad u_l=2n\tan\frac{(2l-1)\pi}{2n}.
$$
The two polynomials have the same roots and constant term. The left converges to $\cosh(x/2)$. Each logarithm on the right is
$$
 2\int_0^\infty e^{-u_l s}(1-\cos(sx))\,ds/s,
$$
as seen by differentiating in $x$ and using the value at zero. In the mixed difference the exponential of the imaginary phase contributes $\prod_{h=1}^K(e^{\mathrm i s b_h/K}-1)=(2\sin(s/(2K)))^K$. Thus every log term has nonpositive difference. Keep just $l=1$ and integrate over $K\le s\le 2K$. Since $u_1\le4$, the magnitude is at least $2\log(2)e^{-8K}(2\sin(1/2))^K\ge e^{-9K}$, uniformly before passing to the limit.

Consequently at most $2^K$ probes give the all-ones probability to additive error $e^{10K}\delta$. Repeated probes with opposite coefficients may be combined. If the required set is all items, its all-ones frequency follows directly from the number of rows of size $M$.

## 2. Finitely many probes at bounded precision

### One-sided subsampling

For the value problem use $m$ independent uniform item draws with replacement, $m$ even. Keep all rows. A duplicated item is a separate column in this auxiliary optimization. For every balanced row labeling $x$, put $g_x(j)=N^{-1}\sum_i x_i X_{ij}$. The optimum is $\max_x\min_{|c|\le1/2}\mathbb E_j |g_x(j)-c|$, with the empirical version on the new $m$ columns. The expected absolute difference of the optima is at most $6/\sqrt m$.

For detail take the supremum of the difference of the two means uniformly over $(x,c)$. Replacing the population mean by an independent sample via Jensen and randomly interchanging matched pairs bounds the expected absolute supremum by twice the expected absolute Rademacher supremum for the empirical sample. Include the additional pair $g=0,c=0$. Splitting the sign of the sum costs at most two. The contraction $u\mapsto |u|$ can then be removed, coordinate by coordinate. For an arbitrary previously accumulated score $A_h$ at test $h$ and a coordinate $u_h$, the average over its sign after maximizing equals
$$
 \tfrac12\sup_{h,h'}(A_h+A_{h'}+|u_h|-|u_{h'}|).
$$
Replacing the last two terms by $|u_h-u_{h'}|$ can only increase this, and exchanging the two tests realizes the larger value with the uncontracted signed coordinate. The uncontracted supremum divided by $m$ is at most
$$
 \frac1{mN}\sum_i\left|\sum_l \sigma_l X_{ij_l}\right|
             +\frac1{2m}\left|\sum_l\sigma_l\right|.
$$
Its expected value is at most $3/(2\sqrt m)$ by second moments. This proves the assertion without any assumption of independent table entries.

### Evaluating every sampled assignment with a shared random list of monomials

Use $m$ of order $\varepsilon^{-2}$ sufficiently large for estimating the value. For choosing the actual items use the original $m=M$ columns directly. Write $Z=m^{-1}\sum_l y_l X_{j_l}$ on one row. On $[-1,1]$ there is a polynomial $P(x)=\sum_{k=0}^t a_k x^k$ with error $O(1/t)$ for absolute value and
$$
 W=\sum_k |a_k|(3/2)^k\le 2\cdot 4^t.
$$
This follows from the [cosine series](precision-upper.tex) and the recurrence for $T_k$ with the weighted coefficient norm. Choose $t$ of order $1/\varepsilon$. Use a grid for $c$ of mesh $O(\varepsilon)$, since the exact deviation function is one-Lipschitz in $c$.

Select $k$ proportionally to $|a_k|(3/2)^k$. Make $k$ independent draws, each a uniform position among the $m$ columns with probability $2/3$, or a special symbol with probability $1/3$. For a position multiply by its item label $y_l$, and for the special symbol multiply by $-2c$. Multiply the result by $W\operatorname{sgn} a_k$ and by the all-positive frequency on the distinct item names drawn, taking this frequency as one on the empty set. Its expectation over these draws is exactly $\mathbb E P(Z-c)$. Indeed the row factor represented by each draw has expectation $(2/3)(Z-c)$, and the binary products implement arbitrary repetitions.

One list of these draws serves **every** labeling and grid point. With exact frequencies the summands have magnitude at most $W$. By the bounded-variable exponential moment bound and a union bound over at most $2^m O(1/\varepsilon)$ choices, the expected uniform error of $B$ independent summands is $O(W\sqrt{(m+\log(2/\varepsilon))/B})$. This follows also directly by bounding each centered moment generating function by $\exp(s^2 W^2/2)$ and optimizing the exponential maximum bound over both signs. Substituting the finite-difference frequencies changes each summand by at most $W e^{10(t+1)}\delta$ even for dependent adversarial errors. Thus $B=C W^2(m+\log(2/\varepsilon))/\varepsilon^2$ suffices with the stated precision. Each summand costs at most $2^{t+1}$ probes. Minimize over grid centers and maximize over assignments. Optimizing the approximate objective costs at most twice the uniform error in decision regret. These estimates prove both bounded-precision upper bounds. Repeated column positions require no additional information about the users.

### Output length obstruction

For even $M$, use two complementary response rows with a uniform balanced sign vector $z$ in the first row, and $-z$ in the second. Both row sizes, the entire user-side joint histogram and the optimum are fixed. A balanced item vector $y$ scores $|y^\top z|/(2M)$. Its regret is the Hamming distance to the nearer of $z,-z$ divided by $M$. With worst expected regret at most $1/16$, the probability of distance at most $M/8$ is at least $1/2$. Quantize each loss to an allowed grid of size at most $C/\delta$ in its bounded range. For any fixed random tape $B$ probes have at most $(C/\delta)^B$ transcripts. Each output can cover at most $2\sum_{i\le M/8}\binom Mi\le 2\exp(M H(1/8))$ possible $z$, where $H(p)=-p\log p-(1-p)\log(1-p)$, by expanding $(p+1-p)^M$. Average over the random tape and compare with $\binom M{M/2}\ge2^M/(M+1)$. This gives $B\gtrsim M/\log(2/\delta)$ for sufficiently large $M$.

## 3. Exact real evaluations act as omitted-coordinate marginals

One exact query with target $j$ can separate every two tables with distinct empirical distributions on the remaining $M-1$ named items. Choose positive powers of two at the other positions, normalized to sum one, as the coordinates of $v$. Write $w=\lambda v$ with $0<\lambda<1$. The projections of the $2^{M-1}$ patterns are distinct nonnegative numbers $c$. For different input tables the query difference is
$$
 A\lambda+\sum_c d_c\log(1+e^{-\lambda c})
$$
for some coefficient $A$, where $d_c$ are the differences of the pattern probabilities. If this analytic function vanishes on $(0,1)$, it vanishes on the entire positive ray. Taking $\lambda\to\infty$ forces first $A=0$, then $d_0=0$. If any $d_c$ remains, multiply by $e^{\lambda c}$ at the least such positive $c$ and take the limit, a contradiction. The use of the ray here proves linear independence and never requires an illegal query.

There are only finitely many candidate tables at the given dimensions. A single generic $\lambda$ avoids the zero sets of all such nontrivial differences. For a purely finite implementation one can dovetail rational choices of $\lambda$ and progressively tighter interval evaluations for the finitely many comparisons with different marginals until all required separations have been certified for a candidate. This argument gives no useful uniform precision lower bound for the separation. The query count prices neither arithmetic nor the number of bits.

Let $p$ denote the probability density of the response signs $z=2X_i-\mathbf1$ relative to the uniform cube law $U$. Let $\chi(z)=\prod_i z_i$. At a queried coordinate $j$, knowing the marginal without $j$ gives
$$
            p(z)+p(z^{(j)})
$$
for each $z$, where $z^{(j)}$ flips that coordinate. Hence we know the difference of $\chi p$ across each edge parallel to the queried axis. In particular, after querying a nonempty set $Q$ of size $k$ we know $\chi p$ up to one additive constant on every subcube with the remaining coordinates fixed. For $Q=[M]$ the last constant is known since $\mathbb E_U\chi p$ follows from the row sizes. If three or more distinct coordinates have been queried, even the linear target terms of every logistic query are known from these marginals. Our upper procedures do not use these additional terms.

**Exception for fixed row sizes.** If the positive mass of the row-size histogram is confined to a set with longest run of consecutive sizes $d$, then $d$ distinct targets already suffice for exact recovery, using all targets if $d>M$. Indeed every subcube on $d$ free coordinates realizes $d+1$ consecutive sizes. One known-zero pattern on each subcube fixes its otherwise missing constant. In particular a common fixed top-$k$ row size makes one exact real query sufficient. The complexity lower bounds below allow general row-size lists.

### A deterministic error bound

For $k\ge2$ let
$$
                    m_Q(z)=\min_{z'_{Q^c}=z_{Q^c},\ \chi(z')=1}p(z').
$$
Then $\chi p-m_Q$ is known, since the minimum is over a nonempty set where $\chi p=p$. We have $m_Q\ge0$ and $\overline m_Q=\mathbb E_U m_Q\le2$, by replacing each minimum by the uniform mean on that parity class. The mean $\overline m_Q$ is also known by subtracting the mean of the known difference from $\mathbb E_U \chi p$. Use
$$
                 \widehat p=p-\chi(m_Q-\overline m_Q)
$$
as a signed density estimate. The right side is computable. Nonnegativity of this estimate is unnecessary.

For balanced $y$ and an even threshold $c$, put
$$
 G_Q(z)=\mathbb E_{U,Q}\chi(z)|S_y-c|,
$$
where only the coordinates of $Q$ are integrated. With $T=\sum_{i\notin Q}y_i z_i$, we have
$$
 G_Q(z)=(-1)^{(M-c)/2-1}\left(\prod_i y_i\right)
                     \Pr(S_{k-2}=c-T).                                      \tag{1}
$$
Here $S_r$ on the right is a sum of $r$ independent fair signs. To verify it, absorb the $y_i$ into the coordinates. Averaging two of the queried signs against their product weight replaces absolute value by the indicator of a zero remaining argument, since $(|u+2|+|u-2|-2|u|)/4=\mathbf1_{u=0}$ for even $u$. On this event the product of all remaining $M-2$ transformed signs is determined by their sum $c$. This proves (1). In particular $\|G_Q\|_\infty\le C/\sqrt k$ by the central binomial bound. For any $i\notin Q$,
$$
                     |G_Q(z)-G_Q(z^{(i)})|\le C/k .                         \tag{2}
$$
Indeed adjacent binomial masses differ by at most $C/k$. One quick proof integrates their Fourier expressions. For $k-2$ signs the relevant difference has absolute value at most $\pi^{-1}\int_{-\pi}^{\pi}|\sin t| |\cos t|^{k-2}\,dt=4/(\pi(k-1))$.

The error of any score at threshold $c$ is therefore at most
$$
 \frac{1}{2M}|\operatorname{Cov}_U(m_Q,G_Q)|\lesssim \frac{1}{M\sqrt k}.
$$
This holds simultaneously for every item split and threshold. For $M\le q$ query every coordinate. Otherwise query any $q\ge2$ coordinates. Worst expected or deterministic loss is $O(q^{-3/2})$ since $M>q$, allowing a factor two for selecting the split.

### Randomization improves the exponent

Under independent fair signs, a function $g$ changing by at most $L$ on each edge satisfies
$$
 |\operatorname{Cov}_U(h,g)|\le
          \frac L4 \sum_i\mathbb E_U|h(z)-h(z^{(i)})| .                    \tag{3}
$$
Reveal coordinates in any fixed order and use the martingale differences of the two conditional expectations. Different times are orthogonal. The increments for $g$ are bounded by $L/2$, and those for $h$ have absolute expectation at most half the corresponding expected edge difference by conditional Jensen. This proves (3).

The particular minimum used in $m_Q$ has a telescoping property. For $i\notin Q$,
$$
 m_{Q\cup\{i\}}(z)=\min\{m_Q(z),m_Q(z^{(i)})\},
 \qquad
 \mathbb E_U|m_Q(z)-m_Q(z^{(i)})|
       = 2(\overline m_Q-\overline m_{Q\cup\{i\}}).
$$
Hence if $Q_k$ is the prefix set of a uniform permutation of all item names, then
$$
 \mathbb E\sum_i\mathbb E_U |m_{Q_k}(z)-m_{Q_k}(z^{(i)})|
     = 2(M-k)\mathbb E(\overline m_{Q_k}-\overline m_{Q_{k+1}}).             \tag{4}
$$
Choose $k$ uniformly from $\lceil q/2\rceil,\ldots,q-1$, independently, and query $Q_k$, with $4\le q<M$. Equations (2)–(4) bound the expected **uniform** error of the score estimate at every threshold and split by
$$
 \frac{C}{M q^2}
 \sum_{k=\lceil q/2\rceil}^{q-1}(M-k)
               \mathbb E(\overline m_{Q_k}-\overline m_{Q_{k+1}})
            \le \frac{C'}{q^2}.                                         \tag{5}
$$
The last inequality uses $0\le\overline m_Q\le2$ and monotonicity. This argument bounds the expectation of the supremum over actions, since the edge-variation charge is independent of $y,c$. If $M\le q$, the full-query rule is exact. This proves the randomized upper bound.

## 4. Matching lower bounds for adaptive exact probes

These constructions use finite rational laws, realized as uniform finite lists by replication and ordered to have the same row-size list. The only part of a query that can depend on its target bit is linear in $w$ and involves moments of degree at most two. All perturbations below preserve every such moment. At a target where the omitted-coordinate marginal also agrees, every possible response is therefore identical, with no precision restriction.

### Deterministic methods

Choose an integer $k$ divisible by four, sufficiently large, and $M=2k$. The base law is the uniform cube law. Feed a deterministic procedure its base responses for at most $k$ queries and complete the set of queried names to a set $Q$ of size $k$. On $Q$ choose two identical balanced sign vectors. On $Q^c$ choose two balanced and mutually orthogonal sign vectors, for instance using four equal blocks. Call the resulting two full balanced vectors $y,y'$ and put
$$
 T=\sum_{i\notin Q} y_i z_i,\qquad
 T'=\sum_{i\notin Q} y'_i z_i,\qquad
 g(t)=\Pr(S_{k-2}=t),\qquad
 h(z)=\frac{g(T)-g(T')}{g(0)} .
$$
The two alternatives have densities $1\pm\chi h$ with respect to $U$. They are nonnegative and integrate to one, since $h$ is independent of $Q$ under $U$. They have the base law's row sizes in distribution because a permutation of the last $k$ positions swaps $y,y'$, changing the sign of $h$ while preserving Hamming weight. Every target in $Q$ gives the same omitted-coordinate law as the base. Their low-degree moments agree too because $k>2$. All three inputs can use the same $N$ chosen before running the procedure. The law's denominators and row sizes are independent of the names in $Q$.

Each law is invariant under global sign reversal, so zero is a median for every $S_v$. The base gives the same value $D_0$ at every balanced labeling. Applying (1) to $y,c=0$ and using exchangeability of $T,T'$ gives
$$
 \left|F_+(y)-D_0\right|
      =\frac{\mathbb E_U(g(T)-g(T'))^2}{4M g(0)}
      \gtrsim\frac{1}{M\sqrt k}.
$$
For the last step write $T=U_1+U_2$, $T'=U_1-U_2$ with independent sums of $k/2$ signs. With probability bounded below, $|T|\le\sqrt k/4$ and $\sqrt k\le T'\le 2\sqrt k$, by the ordinary central limit theorem. On these two ranges the ratio $g(t)/g(0)$ for even $t$ is $\exp(-t^2/(2k)+o(1))$ uniformly, by expanding the logarithm of the ratio of binomial coefficients. Also $g(0)\asymp k^{-1/2}$.

The score change at $y'$ is the negative of the one at $y$. Thus **each** of the two alternatives has optimum at least $D_0+c k^{-3/2}$. The base and either alternative give the value lower bound. For the item decision, a fixed output has average score exactly $D_0$ across the two alternatives, so one regret is at least $c k^{-3/2}$. Taking $k$ a multiple of four just above the allowed query count proves the deterministic necessity.

The two alternatives are item permutations of each other. Indeed all the alternative pairs over every permitted $Q,y,y'$ are obtained from one canonical alternative by permuting items. When proving only the item decision lower bound one may give the procedure the canonical alternative's full user-side histogram, while simulating the base loss answers. The pair used after the simulation can be realized with that same user labeling by the indicated permutations. Every prefix is consistent with some alternative. The true base need not have this additional histogram.

### Randomized methods

The next construction hides a pair of names chosen before the random tape. Take $M$ a sufficiently large multiple of four, let $A$ consist of the first $M/4$ names and write $B=A^c$. Let $u$ be an even integer within one of $\sqrt M$. Put
$$
 H=\Pr(S_M<u)+\tfrac12\Pr(S_M=u),\qquad \lambda=1/4,\quad \eta=1/8 .
$$
Define a population with ordinary mass $\lambda$, negative-anchor mass $1/2-\lambda H$ and positive-anchor mass $1/2-\lambda(1-H)$. The positive anchor is the sign vector positive on $A$ and negative on $B$. The negative anchor is its opposite. Ordinary rows are uniform under the base. The alternative ordinary density, for two distinct names $a,b$ in $B$ and a sign $\theta$, is
$$
    1+\theta\eta\left(\prod_{i\ne a}z_i-\prod_{i\ne b}z_i\right).
$$
This is positive. Swapping $a,b$ preserves row weights and negates the perturbation, so every row-size count agrees with the base. All targets outside $\{a,b\}$ retain the entire omitted-coordinate distribution and all target-linear terms.

Under the base the optimum is attained by taking every label on $A$ positive. Indeed the ordinary field has the same distribution for all balanced $y$. The anchor fields are $\pm d$, $d=2\sum_{i\in A}y_i$. The absolute-deviation value as a function of $d$ is even and convex, since it is the infimum over $c$ of a jointly convex function of $(c,d)$, and the ordinary component is symmetric. Thus it is maximized at $d=M/2$. Denote the base optimum by $D_0$ for this construction.

At $d=M/2$ the number $u$ is a median under all three laws. Under the base it splits the ordinary atom at $u$ exactly in half by the choice of anchor masses. To check the perturbation, put $l=(M-u)/2$. After absorbing $y$ into the signs, for any omitted coordinate $a$ the absolute signed tail above or at $u$ is
$$
 \left|\mathbb E_U\mathbf1_{S_y\ge u}\prod_{i\ne a}z_i\right|
     =2^{-M}\left|\binom{M-2}{l}-\binom{M-2}{l-1}\right|
     \le \Pr(S_M=u).
$$
Condition on the omitted sign and sum the two alternating binomial prefixes. For a strict upper tail use $l-1$, whose bound is no larger since $u>0$. The two signed changes therefore contribute at most $2\eta<1/2$ times the mass of the central atom, as required.

The change in absolute deviation is nontrivial. With $s_i=y_i z_i$, average any two of the signs other than $a$ against their product, as in (1). The remaining signs have to sum to $u$. Their full product is then fixed, and the omitted sign has conditional mean $u/(M-2)$. Thus
$$
 \mathbb E_U |S_y-u|\prod_{i\ne a}z_i
     =\left(\prod_i y_i\right)y_a (-1)^{(M-2-u)/2}
                      \frac{u}{M-2}\Pr(S_{M-2}=u).
$$
The magnitude is at least $c/M$ by the central binomial estimate at a distance $O(\sqrt M)$ from the mean. Within the family $d=M/2$, both choices $y_a=-y_b=\pm1$ are feasible. The product of all $y_i$ is fixed by balance. Each alternative can therefore choose its favorable assignment and has optimum at least $D_0+c'/M^2$, including division by $2M$ and the fixed mass factors.

Choose $a,b$ uniformly without replacement from $B$, with $\theta$ a fair sign. Couple the response process to the base until either name is queried. For any random tape issuing at most $q$ queries, the probability of a hit is at most $2q/|B|$, even under adaptive choices, since all targets on the base path are independent of the hidden pair. On a miss the scalar estimates from the base and the alternative are identical. Giving the two experiments prior weight $1/2$ each forces average value error at least $(1-2q/|B|)c'/(2M^2)$. For the item lower bound use only alternatives. On a miss the action is independent of $\theta$, and its average score over $\theta$ is at most its base score by concavity of the minimum over centers in the input law. This is at most $D_0$. Hence the average regret is at least $(1-2q/|B|)c'/M^2$. All alternatives are permutations of a common table on $B$, preserving the anchors, so the full user-side histogram can again be disclosed for that decision lower bound.

Taking $M$ a multiple of four comparable to $q$ with $2q/|B|\le1/2$ gives worst-case error at least $c''/q^2$. With (5) this proves the sharp randomized exact-real rate. All comparisons in Sections 3 and 4 allow classes with arbitrary row sizes. The randomized example uses unequal row sizes, and its anchor masses need not produce column means one half.


## 5. Finite checks and limitations

These are new mathematical derivations for internal review. I have made no separate priority assessment. In particular the exponents in Section 4 apply to the exact-real model alone. A generic probe able to distinguish all finite marginals can have a vanishingly small response gap. At the stated finite precision the gap between the upper and lower query bounds for the value remains open. The bounds on query counts are silent about the effort to evaluate a loss, store a response or find the optimizing signs.

I used the root project with CPython 3.12.16 and lock-file SHA-256 prefix fbc425c3b208. The following synthetic check has source SHA-256 prefix 69ab6c27b862 counting its final newline. No external data, split, random seed or training is involved. Run at the repository root. The finite-difference check uses 100 decimal digits at 20 even orders through 40. The remaining checks use exact integers and rational arithmetic. On 6 coordinates and three distinct laws, including one with zero-density cells, all 23,940 projection and covariance checks and all 558 minimum-edge recurrences passed. In the deterministic 8-column example the gain gap from the base to either alternative is $1/256$. In the randomized examples for 8 and 12 items the gaps are $5/16384$ and $1/8192$ respectively. All 70 or 924 balanced item choices were checked at these sizes. The asymptotic orders rely on the proofs above.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 2,3 uv run --locked --offline python -B -u -W error - <<'PY'
from fractions import Fraction as F
from math import comb
from itertools import combinations, product
from collections import Counter
from decimal import Decimal as D, getcontext

def zero(n,k):
    return comb(n,k) if 0<=k<=n else 0
def pm(n,t):
    return F(0) if (n-t)%2 else F(zero(n,(n-t)//2),2**n)
def sign(i): return -1 if i%2 else 1

# Stable differences. Group the two sublists by their sizes.
getcontext().prec=100
for k in range(2,42,2):
    value=D(0)
    for l in range(k+1):
        z=D(l-k//2)/k
        value+=sign(l-k//2)*comb(k,l)*((1+z.exp()).ln()-z/2)
    assert -value > D(-9*k).exp()
print("difference tests",20)

# All subsets, thresholds and balanced actions on three distinct populations.
m=6
v=list(range(2**m))
bit=[1<<i for i in range(m)]
chi=[sign(x.bit_count()) for x in v]
def avg(x):return F(sum(x),len(x))
actions=[y for y in v if y.bit_count()==m//2]
checks=edges=0
for p in [[(z**2+7*z+1)%37 for z in v],
          [int(z%3==0)*8 for z in v],
          [1+(1 if z%4 else -1)*chi[z] for z in v]]:
    yfull=sum(a*b for a,b in zip(p,chi))
    mins={}
    for q in v[1:]:
        t=q.bit_count()
        u=[0]*len(v)
        for a in v:
            if a&q:continue
            cube=[x for x in v if (x&~q)==a]
            # From omitted-coordinate marginals alone reconstruct chi*p up to a shift.
            H={a:0}
            for x in cube:
                if x!=a:
                    i=((x^a)&-(x^a))
                    b=x^i
                    H[x]=H[b]+chi[x]*(p[x]+p[b])
            mu=min(H[x] for x in cube if chi[x]==1)
            for x in cube:u[x]=H[x]-mu
        h=[chi[x]*p[x]-u[x] for x in v]
        mins[q]=h
        assert sum(h)==yfull-sum(u)
        assert min(h)>=0 and sum(h)<=2*sum(p)
        if t<2:continue
        for y in actions:
            for c in range(-m,m+1,2):
                vals=[abs(m-2*(x^y).bit_count()-c) for x in v]
                projected=[sign(1+c//2)*pm(t-2,c-m+t+2*((x^y)&~q).bit_count()) for x in v]
                bins=Counter()
                for x in v:bins[x&~q]+=chi[x]*vals[x]
                assert all(bins[x&~q]==2**t*projected[x] for x in v)
                gamma=avg(h)
                error=sum((h[x]-gamma)*chi[x]*vals[x] for x in v)
                assert error==sum((h[x]-gamma)*projected[x] for x in v)
                edge_max=max(abs(projected[x]-projected[x^i]) for i in bit for x in v)
                total=sum(abs(h[x]-h[x^i]) for i in bit for x in v)
                assert 4*abs(error)<=edge_max*total
                checks+=1
    for q in v[1:]:
        for i in bit:
            if i&q:continue
            h=mins[q]
            assert mins[q|i]==[min(h[x],h[x^i]) for x in v]
            assert 2*(sum(h)-sum(mins[q|i]))==sum(abs(h[x]-h[x^i]) for x in v)
            edges+=1
print("projection and covariance",checks,"edge identities",edges)

# Exhaustive finite versions of both lower bounds.
def check(m,base,plus,minus,q):
    v=range(1<<m)
    def h(z):return Counter({k:sum(z[x] for x in v if x.bit_count()==k) for k in range(m+1)})
    assert min(plus)>=0 and min(minus)>=0 and h(base)==h(plus)==h(minus)
    assert sum(base)==sum(plus)==sum(minus)
    for i in q:
        for x in v:
            if x>>i&1:continue
            b=x^(1<<i)
            assert base[x]+base[b]==plus[x]+plus[b]==minus[x]+minus[b]
    for i,j in combinations(range(m),2):
        assert sum((plus[x]-base[x]) for x in v if x>>i&1 and x>>j&1)==0
    scores=[]
    for y in v:
        if y.bit_count()!=m//2:continue
        f=[m-2*(x^y).bit_count() for x in v]
        def score(p):
            weights=Counter()
            for x in v:weights[f[x]]+=p[x]
            s=0
            for c in sorted(weights):
                s+=weights[c]
                if 2*s>=sum(base):break
            return F(sum(w*abs(z-c) for z,w in weights.items()),2*m*sum(base))
        a,b,c=map(score,(base,plus,minus))
        assert b+c<=2*a
        scores.append((a,b,c))
    o,l,r=map(max,zip(*scores))
    assert l==r and l>o
    return l-o,len(scores)

m=8;k=m//2
v=range(1<<m)
diff=[]
for x in v:
    t=lambda y:k-2*(((x^y)>>k).bit_count())
    g=lambda y:zero(k-2,(k-2-t(y))//2)
    diff.append(sign(x.bit_count())*(g(0x33)-g(0x53)))
scale=comb(k-2,(k-2)//2)
a,n=check(m,[scale]*len(v),[scale+d for d in diff],[scale-d for d in diff],range(k))
print("deterministic",m,n,a)
for m in (8,12):
    u=2*round(m**.5/2)
    v=range(1<<m)
    b=[8]*len(v)
    h=sum(2 if m-2*x.bit_count()<u else int(m-2*x.bit_count()==u) for x in v)
    anchor=(1<<(m//4))-1
    b[anchor]+=8*2**m+4*h
    b[((1<<m)-1)^anchor]+=16*2**m-4*h
    diff=[sign(x.bit_count())*(sign(x>>(m-1))-sign(x>>(m-2))) for x in v]
    a,n=check(m,b,[x+y for x,y in zip(b,diff)],[x-y for x,y in zip(b,diff)],range(m-2))
    assert a==F(u,32*m*(m-2))*pm(m-2,u)
    print("randomized",m,n,a)
PY
~~~
