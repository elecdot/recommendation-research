# Review of the growing-alphabet lower bounds and free games

25 December 2026 · [Draft](alphabet.md), §§8–11, SHA-256
`2b1f497b082d35641545ffa519c936cd42a8545f9b89888b83d75e0aa4dcf447`
on base `a654dde`. Internal review. Two cross-references below were corrected
after the algorithmic audit. The finite formula check now uses the
correct factor of four from [the final review](../sampling/referee-final.md).

**Verdict.** The lower bounds survive independent checking, including the claim for adaptive vertex estimators. Correct the subsample normalization in the Barak et al. comparison. Their extra factor tends to one, so the contradiction survives too. The free game contradicts a further displayed estimate in Aaronson et al., Theorem 52 at two players. The separate finite-population proof below removes dependence on the width lemma. The same construction gives a lower bound for distinguishing satisfiability from distance at least $\varepsilon$, with $\varepsilon^{-1}$ replacing $\varepsilon^{-2}$.

## Comparisons with the primary texts

**Dense CSP.** I checked [arXiv v2, §§3–4](https://arxiv.org/pdf/0911.5526#page=10), [§8](https://arxiv.org/pdf/0911.5526#page=20), the [2013 author copy](https://www.dsteurer.org/paper/subsample.pdf#page=10), and the [v2 source](https://arxiv.org/src/0911.5526v2) of Barak, Hardt, Holenstein and Steurer. The critical lines of `propsdp.tex` are 1110–1132, 1175–1185 and 2600–2646. Theorems 4.1 and 8.2 compare the expectation of the sampled optimum to the original optimum. They stipulate a uniform subset and an absolute exponent $C$. The subsequent proof mentions sampling with replacement and fixes the arity. The density letter in Theorem 8.2 switches to $\beta$. Taking $\beta=\Delta$ agrees with Definition 8.1 and Theorem 4.1.

Each directed predicate in (19) depends on both variables, has norm one and has distinct slots. Both slot degrees are $\Delta=n-1$. Write $V_s$ for the optimum with denominator $s(s-1)$. For $\rho=s/n$, their definition multiplies each retained predicate by $\rho^{-2}$ and divides by the original $n(n-1)$. Hence
$$
\operatorname{opt}(\mathcal P_U)=\frac{1-1/s}{1-1/n} V_s.
$$
This also means that a fixed assignment's restricted score is biased by that factor under uniform subsets. The constant assignment on equality predicates illustrates the finite-population correction to the unbiasedness step in Lemma 8.4 under that convention.

Fix $\varepsilon=1/16$, take $q=2^{2h}, n=2h^2 2^h$ and $s=\lceil \varepsilon^{-C}\log(q)n/(n-1)\rceil$. For every proposed $C$, eventually $2\le s\le n$. The expected number of unordered row collisions in $(l,k)$ cells is
$\binom{s}{2}(n/h^2-1)/(n-1)\le\binom{s}{2}/h^2$.
The number of minority rows is bounded by this collision count pointwise. Every other row can earn one everywhere. Thus
$$
\mathbb E\operatorname{opt}(\mathcal P_U)-\operatorname{opt}(\mathcal P)
\ge\frac{(1-1/s)(1-(s-1)/(2h^2))-3/4}{1-1/n}
\longrightarrow 1/4 .
$$
The upper bound on the full score used here follows by including diagonals, pairing opposite rows and then discarding nonnegative diagonal terms. Repeated indices have probability at most $\binom{s}{2}/n=o(1)$ under independent sampling. The argument also survives that convention.

**A proof-level check.** The [greedy procedure in §8.2](https://arxiv.org/pdf/0911.5526#page=25) requires $|S_\ell|=\alpha|U|/m\ge\delta_0 n$, with $\alpha=\varepsilon^{c_1}/\log q$ and [Lemma 8.5](https://arxiv.org/pdf/0911.5526#page=20) using $\delta_0=\varepsilon^{-c_0}\log(q)/\Delta$. Substitution requires $|U|\ge m\varepsilon^{-c_0-c_1}(\log q)^2 n/\Delta$ (source lines 2672–2679 and 3085–3097). This identifies a dropped logarithm without assuming that replacing it would suffice throughout the proof.

The example directly rules out the [fixed-family conclusion in Lemma 8.6](https://arxiv.org/pdf/0911.5526#page=21). For any fixed assignment the restricted score changes by at most $2/s$ on exchanging one vertex. Expose the $s$ vertices in order, coupling completions by a transposition. Each conditional range is at most $2/s$, giving upper tail $\exp(-st^2/2)$ about a mean at most the full optimum. With $c=2,\ \varepsilon=1/16,\ t=1/8$, the union bound over $\exp(\varepsilon^c s)$ assignments tends to zero. Their expected maximum plus $\varepsilon$ falls strictly short of one. If equality in the size prescription is required, take the indicated ceiling and replace $\varepsilon$ by $(n\log(q)/(s\Delta))^{1/C}$ for $C>0$. This tends to $1/16$. This check agrees with the [other review](referee-alphabet.md).

**Free games.** Use $2h^2$ distinct row questions and $2^h$ distinct column questions. The two answer sets can be disjoint copies of the binary words of length $h$. Each opposite-sign pair forces at least half a unit of lost success, summed over the two rows and averaged over columns. The choices of the $h$ words $u_l$ simultaneously attain the pair bounds and satisfy all unpaired rows. Thus, for any nonempty subset of $s$ row questions the value is $1-C_S/(2s)$ and
$$
\mathbb E C_S=h^2\frac{s(s-1)}{2h^2(2h^2-1)},\qquad
\mathbb E\omega(G_S)=1-\frac{s-1}{4(2h^2-1)} .
$$
This reproduces (21) exactly. For independent restriction of columns, a fixed optimal strategy of the first restriction keeps its value in expectation. The second optimization can only increase that expectation.

[Aaronson, Impagliazzo and Moshkovitz, arXiv v1, Theorem 45](https://arxiv.org/pdf/1401.6848#page=33) and [the author copy, Theorem 42](https://www.scottaaronson.com/papers/ammm.pdf#page=33) choose $\kappa=2\varepsilon^{-\Lambda}\log(|A|+|B|)$. At $\varepsilon=1/16$ this is $O_\varepsilon(h)$, within both question-set caps for large $h$. For literal integrality and $\Lambda>0$, take $s=\lceil\kappa\rceil$ and $\varepsilon_h=(2\log(|A|+|B|)/s)^{1/\Lambda}$. This gives the prescribed integer sample and $\varepsilon_h\to1/16$. The expected excess approaches $1/4$, above both $\varepsilon$ and $2\varepsilon$. This also contradicts [Corollary 46](https://arxiv.org/pdf/1401.6848#page=35) and [author Corollary 43](https://www.scottaaronson.com/papers/ammm.pdf#page=35).

The same obstruction applies to [arXiv Theorem 52, equation (125)](https://arxiv.org/pdf/1401.6848#page=41). At $k=2$ its sample size is $\varepsilon^{-\Lambda}\log(|B_1||B_2|)=O_\varepsilon(h)$ and its allowed excess is $\varepsilon$. Even the logarithm of the full explicit table size is $O(h)$ here. This is a statement about the subsampling estimates. In particular, the [proof of Corollary 54](https://arxiv.org/pdf/1401.6848#page=43) uses a logarithmic subgame size in its runtime calculation, so a quadratic replacement alone would require a new runtime argument. This observation supplies no runtime or communication lower bound. The polynomial overhead needed for $\mathsf{AM}(\mathrm{poly})=\mathsf{AM}$ is compatible with quadratic logarithms. [Bernasconi et al., §1.1](https://arxiv.org/pdf/2608.00203#page=4) address a separate issue of arity dependence and give a [polynomial sample bound in Theorem 6.1](https://arxiv.org/pdf/2608.00203#page=25).

**Search scope.** I checked the [Barak et al. version history](https://arxiv.org/abs/0911.5526), [Aaronson et al. version history](https://arxiv.org/abs/1401.6848), author copies, [Bernasconi et al., Definition 2.1](https://arxiv.org/pdf/2608.00203#page=7), and [Bei and Wu, §8](https://arxiv.org/pdf/2611.03468#page=32). Searches by title, free games, growing alphabets, dense CSP subsampling, corrections and satisfiability testing located no separate correction or matching lower bound. The ECCC report page was temporarily unavailable. These checks give no assurance of priority or of the wording of every proceedings version.

## Checks of the draft's arguments

* In §8, condition on the row types of independent draw positions. Each minority row succeeds on half the independent column types. Its own column is excluded under the off-diagonal average. The gain of the displayed strategy is exactly $\sum_{lk}|D_{lk}|/(4s)$ in conditional expectation. The fourth moment is $x+3s(s-1)/h^4$ for $x=s/h^2$, giving (20) by interpolation. Under either denominator replacing one draw affects at most $2/s$ of the score. Bounded differences at a small fraction of (20) has exponent of order $\min(s,h^2)$. The stated limit requires both $s,h\to\infty$ with $s^2/n\to0$ in this coupling. Bounded $s$ under the $s^2$ convention needs separate care, since for $s=4$ the largest possible score is exactly $3/4$. Equality predicates alone force an error near $1/s$ for such bounded $s$ as $n\to\infty$. The width example gives expected signed sum $h/4$ with a Euclidean unit vector of coefficients.
* In §9 the two selected positions are uniform across their respective kinds and independent conditional on contributing. Under an exact-frequency alternative, pair every minority with a majority of the same $(x,y)$. A fraction $\delta$ is left unpaired. The pair bound gives the exact conditional optimum $3/4+\delta/4$. Multiplication by $\alpha_{n,r}\ge1/3$ leaves a separation at least $8\varepsilon/3$.
* The hidden matrix is shared by all rows. The independent experiment's mixture second moment is (23). Given rank $d$, the exact correlation is
$$
 c_G=\frac{2^h(2^{h-d}-1)}{(2^h-1)^2}-\frac1{2^h-1}
 \le 2^{-d}.
$$
  It can be negative. Bounding by the positive upper envelope before exponentiating or taking the hypergeometric generating function is sound. The count by factorization includes every rank strictly below $h/4$, also for $h<4$. The two without-replacement couplings in the exact-frequency experiment each cost at most $\binom{s}{2}/n$. In the fixed-size random experiment no coupling is needed. The hypergeometric factorial-moment bound is valid with $m/n\le1/r$.
* Under arbitrary adaptive choices of unused names the permutation argument is valid even for randomized stopping rules by padding the list and conditioning on the private tape. The phrase “arbitrary feedback” must mean feedback determined by inspected types and independent randomness. For example, revealing the entire first-kind index set at the outset could remove the factor $r$. A full list of incident constraints involving unseen vertices is outside this model. Fixed success above $1/2$ and expected budget work by truncation, increasing the concentration constants to make any unpromised mass smaller than the desired advantage.
* The draft's fixed-$n$ proof is valid conditional on (1). The two empirical question laws can be nonuniform. Given the other players' strategies, changing one question law changes the best response by a single maximum-of-linear-forms empirical process. Taking the supremum over strategies, enlarging to product-of-simplex columns, then symmetrizing with independent pairs yields §10's bound. A repeated question always admits a common best response on all its copies. For a lower bound with one question set free, permute the other names and expose only that side as an ordered list. The second set is independent of the alternative. The one-vertex tail in §10 uses range $2r/s$ for signed scores, so its exponent checks out. These conclusions concern the application of (1), without a separate audit of its proof.

## A direct finite-population lower bound independent of (1)

Here is an alternative proof from the same predicates. As in §9 the estimator has access only to information determined by the inspected types, public parameters and private randomness. Restrict $x$ in (22) to a uniform basis vector $e_\ell$ with $\ell\in[h]$. Keep $y$ uniform over nonzero words, and $w$ uniform over all words. There are $m$ first-kind rows and $N=n-m$ second-kind columns. Choose the $m$ names uniformly and draw the types independently conditional on their kinds and the hypothesis. Given a uniform hidden binary $h\times h$ matrix $F$ with rows $f_\ell$, a row satisfies $\sigma=f_\ell\cdot y$ with probability $(1+\delta)/2$. The null uses independent fair bits. Each player answers with one $h$-bit word. The payoff tests $a\cdot y=\sigma$ and $a\cdot w=b[\ell]$.

### A deterministic value formula

For **any** two lists of types, including repeats, write $V$ for their complete bipartite value,
$$
 D=\frac1m\sum_{\ell=1}^h\max_{u\in\mathbb F_2^h}
       \sum_{i:\ell_i=\ell}(-1)^{\sigma_i+u\cdot y_i},
 \qquad
 \eta=\max_{d\ne0}\left|\frac1N\sum_j\mathbf1_{d\cdot w_j=0}-\frac12\right|.
$$
Every group maximum is nonnegative by averaging $u$, since $y_i\ne0$. Then
$$
                  \left|V-\frac{3+D}{4}\right|\le\frac{\eta}{2}. \tag{A}
$$
For the lower bound take the maximizing words $u_\ell$ and $b_j[\ell]=u_\ell\cdot w_j$. A fraction $(1+D)/2$ of rows get full credit. On the rest, flip a coordinate where $y_i$ is one, earning at least $1/2-\eta$. This proves the lower bound since $D\ge0$.

For the upper bound, fix any column answers. In group $\ell$ let $p(a)$ be the fraction of columns passing the second test. For distinct $a,a'$, the two tests disagree on at least $1/2-\eta$ of columns, so $p(a)+p(a')\le 3/2+\eta=2P$ with $P=3/4+\eta/2$. Choose $a_*$ maximizing $p$. If $p(a_*)\le P$, every row in this group scores at most $P$. Otherwise a row scores at most
$$
       P+(p(a_*)-P)(-1)^{\sigma_i+a_*\cdot y_i}.
$$
Indeed, when $a_*$ fails the first test the best possible score is bounded by $2P-p(a_*)$. Summing within the group and using its nonnegative maximum, the excess over the group baseline is at most $(1-P)$ times that maximum. Consequently $V\le P+(1-P)D$, proving (A). When the list of columns has exactly uniform frequencies, $\eta=0$ and the formula is exact.

### Concentration and indistinguishability

Under the null, a union bound over the $2^{h^2}$ lists of words gives
$\Pr(D>t)\le 2^{h^2}\exp(-mt^2/2)$.
Under the alternative the planted list gives
$\Pr(D<\delta-t)\le\exp(-mt^2/2)$.
Under either law $\Pr(\eta>t)\le 2^{h+1}\exp(-2Nt^2)$.
For $N\ge m$ and $t=4h/\sqrt m$, the relevant row and column failures together have probability below $0.001$ for every $h\ge1$. Thus (A) bounds the null value above by $3/4+3t/4$ and the alternative below by $3/4+\delta/4-3t/4$, each with this confidence.

In (23), the number $K$ of zero rows of $G=F+F'$ is $\mathrm{Bin}(h,2^{-h})$. Average the signs over nonzero $y$ for each row. This gives
$$
 c_G=\frac{2^h K-h}{h(2^h-1)}\le K/h .
$$
Let $M$ count first-kind names in a list of $s$ observations, padding if needed. Conditional on the kind indicators the observed types are independent for each fixed hypothesis. By squaring the mixture likelihood and then applying the hypergeometric bound from §9,
$$
 1+\chi^2=\mathbb E_{G,M}(1+\delta^2 c_G)^M
 \le\mathbb E_K(1+(m/n)\delta^2 K/h)^s
 \le \exp\!\left[h2^{-h}(e^{c h}-1)\right]
 \quad\text{if}\quad s(m/n)\delta^2\le c h^2 .
$$
The last step uses the binomial moment generating function. Its exponent is at most $c h^2 e^{-(\log 2-c)h}$, uniformly $O(c)$ for small $c$. The total variation of any adaptive transcript is bounded by $\tfrac12\sqrt{\chi^2}$, which can be made smaller than $1/4$. This proof uses no rank counting.

### Estimation

Let $r,q\ge2$, $n\ge 65536r^2$, $0<\varepsilon\le1/64$, $m=\lfloor n/r\rfloor$, and
$$
 h=\min\{\lfloor\log_2 q\rfloor,\lfloor\sqrt m/256\rfloor\},
 \qquad e=\max(\varepsilon,4h/\sqrt m),\qquad \delta=32e.
$$
Map excess labels to existing words. Use the ordered tuples from §9. The contributing fraction $\alpha=(rm/n)[n-m]_{r-1}/n^{r-1}$ is at least $1/3$ by the draft's product estimate. We have $h\ge1$ and $e\le1/64$. On the good events, the separation in the full value is at least
$$
 \alpha(\delta/4-3t/2)\ \ge\ (13/6)e>2\varepsilon .
$$
An estimator succeeding on every instance with probability $2/3$ would give a test with both error probabilities at most $1/3+0.001$, impossible for variation below $1/4$. This proves the lower bound $\Omega((n/m)h^2/e^2)=\Omega(\min(n,r\varepsilon^{-2}\log^2 q))$. Indeed $h^2$ is comparable up to absolute constants to $\min(m,\log^2 q)$ and $h^2/e^2=\min(h^2/\varepsilon^2,m/16)$. For a two-player game with $m$ row questions and $N\ge m$ column questions, even giving away all columns leaves the row lower bound $\Omega(\min(m,\varepsilon^{-2}\log^2 q))$. Replace $m/n$ by one in the likelihood calculation for that experiment.

### Satisfiability testing

A second consequence under the same vertex access is
$$
             \Omega\!\left(\min(n,r\varepsilon^{-1}\log^2 q)\right)
$$
for distinguishing satisfiable instances from those requiring deletion of at least $\varepsilon n^r$ constraints, even with two-sided error. This is the ordered-tuple convention of [Bernasconi et al., Definition 1.3](https://arxiv.org/pdf/2608.00203#page=5) and [§6.2](https://arxiv.org/pdf/2608.00203#page=27). Their discussion reports a lack of known alphabet lower bounds. Compare [Blais and Seth](https://arxiv.org/abs/2403.18777) for a tester with near-linear dependence on inverse accuracy and polynomial alphabet dependence.

Keep the same parameter range on $n,r,q,\varepsilon$. Make every **inactive distinct tuple** accept identically. Count only distinct tuples as constraints. Set
$$
 m=\max\{4096,\lceil 8\varepsilon n/r\rceil\},\qquad
 h=\min\{\lfloor\log_2 q\rfloor,\lfloor\sqrt m/64\rfloor\},\qquad
 \delta=1 .
$$
The planted instances satisfy every constraint. For the null, $t\le1/16$ gives conditional failure fraction at least $13/64$ on the good event. Here $rm/n\ge8\varepsilon$ and $rm/n\le1/7$. The product bound gives
$$
 \alpha\ge (rm/n)\big(1-(r-1)m/n-(r-1)(r-2)/(2n)\big)
        \ge6\varepsilon .
$$
Thus the number of violations under every assignment exceeds $\varepsilon n^r$ with probability at least $0.999$ under the null. Charge the exceptional mass to the test error and use the same variation bound. This forces $\Omega(nh^2/m)$ vertices. When $m=4096$ this is $\Omega(n)$, otherwise $m\le9\varepsilon n/r$ and $h^2$ is comparable to $\min(m,\log^2 q)$ as before. For a tester only defined on the promise, cap the inspection tree and define arbitrary behavior off the promise before applying total variation. The distributions themselves remain unconditioned. This lower bound alone leaves the joint upper dependence for testing open.

## Reproduction

On the stated base and draft, root lock and CPython 3.12.16, I reran both §11 code blocks with their displayed commands and Python's `-B` option. They produced 4 and 100 row-score vectors, 2, 16 and 512 matrices and 500 passing refinements. These runs reproduce the draft's finite checks. I separately verified (A) and the new overlap formula below. No external inputs or train/test split are involved. The first loop enumerates all three-row multisets and four-column multisets at $h=1,2$, permits separate answers at repeated column positions, and maximizes over all column answers. It tests (A) multiplied by twelve. The second loop enumerates overlap matrices. The runs printed `payoff 1 20`, `payoff 2 12740`, then `overlap` counts 2, 16, 512 and 65536.

```bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked --offline python -B - <<'PY'
from itertools import combinations_with_replacement as multisets, product
from collections import Counter
from math import comb
from fractions import Fraction as Q

def dot(a,b):
    return (a & b).bit_count() % 2

for h in (1,2):
    D = range(2**h)
    R = list(product(range(h),D[1:],(0,1)))
    rowsets = list(multisets(range(len(R)),3))
    T = [max(sum((-1)**(dot(f[R[i][0]], R[i][1]) ^ R[i][2]) for i in I)
             for f in product(D,repeat=h)) for I in rowsets]
    checks = 0
    for W in multisets(D,4):
        e2 = max(abs(2*sum(dot(w,a) for w in W)-4) for a in D[1:])
        scores = {tuple(max(sum(dot(w,a)==(b>>l&1) for w,b in zip(W,B))
                     for a in D if dot(a,y)==z) for l,y,z in R)
                     for B in product(D,repeat=len(W))}
        for I,t in zip(rowsets,T):
            opt = max(sum(v[i] for i in I) for v in scores)
            assert 4*abs(opt-(9+t)) <= 3*e2
            checks += 1
    print('payoff', h, checks)
for h in range(1,5):
    D = range(2**h)
    hist = Counter()
    for g in product(D,repeat=h):
        k = g.count(0)
        c = Q(sum((-1)**dot(row, y) for row in g for y in D[1:]),h*(len(D)-1))
        assert c==Q(len(D)*k-h,h*(len(D)-1)) and c<=Q(k,h)
        hist[k]+=1
    assert all(hist[k]==comb(h,k)*(len(D)-1)**(h-k) for k in range(h+1))
    print('overlap',h,sum(hist.values()))
PY
```
