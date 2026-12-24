# Referee report on the affirmative gate and the common policy

25 December 2026. I read [gate.tex](gate.tex) and [calibration.tex](calibration.tex) against [geometry](geometry.tex), [policy](policy.tex), [replacement](invariance.tex), [inversion](inversion.tex), [local estimation](local.tex) and [allocation](allocation.tex). I also checked the population and precision claims in [the introduction](paper.tex), [the binary analysis](precision.tex) and [the finite example](finite.tex). This is an internal mathematical review. I did not assess priority or the realism of the outcome model for any particular market.

**Verdict.** The two new theorems survive my checks at fixed $m$ and sufficiently large $n$. I found one literal failure of the inherited clipping rule, a short repair to make the adaptive information proof explicit, and several scope ambiguities. None changes the claimed rates. The clipping issue is visible even for binary reports and arbitrarily large odd $n$.

## Repairs for the gated proof

### Normalize before applying the local construction

In [gate.tex, lines 39–70 and 165–181](gate.tex), put $d'=\binom{n-1}m$ and $a'_c=g'_c/\sqrt{A'}$. On the complement of $j$, $c_j$ remains a $p$-cycle because all terms involving a repeated $j$ vanish. The covariance calculation gives
$$
 \mathbb E_t^{(-j)}q_{c,j}^2
   =\frac{A'}{m d'}\|c_j\|_2^2,\qquad
 a'_c\le\frac12\sqrt{d/d'}.
$$
The factor in the upper bound matters for [the extension clipped at $1/2$](local.tex). For $m=2$, odd $n$, $s_1=2$, take the regular circle. Given an affirmative $j$, the only other affirmative item has coefficient $\pm1/d$, so $a'_c=\tfrac12\sqrt{n/(n-2)}>1/2$. Clipping changes the target at an actual histogram.

Use the local construction on $g'_c\sqrt{d'/d}$, then multiply its estimate by $\sqrt{d/d'}$. Equivalently enlarge the clipping interval to $[0,\tfrac12\sqrt{d/d'}]$ and retain this bounded factor in the envelopes. The first repair preserves the exact constants required by the original extension. The coupling modulus acquires the same factor $\sqrt{d/d'}$ before rescaling. For the replacement lemma the input array on the complement has entries $d\,c_j$ bounded by one. Its normalizing factor differs from that lemma's by $\sqrt{n/(n-1)}$, as claimed.

For the lower scale, the projected sign coefficient at an affirmative $j$ has squared length $(1-1/s_1)A/A'=1$. Discarding a probability at most $n^{-4}$ loses at most $n^{-2}$ in its absolute first moment. Averaging gives a common cycle for the whole population, with
$$
 \frac{\sqrt n}{d}\mathbb E[v\sqrt{A'}]
   =\sqrt{\frac{n-1}{n}}\frac{\mathbb E[s_1 f']}{d}.
$$
Here existence for each population suffices. A simultaneous statement for all populations would follow by rerunning the variance argument with Lipschitz constant $1/(2\sqrt{d'})$.

### Keep the mixture label hidden in the learning lower bound

The sparse construction in [gate.tex, lines 79–161](gate.tex) works. Fix a paired terminal item $i$ with $X_i=1$. The remaining $p$ marks occur once each. Conditional on a specified prefix, a tuple containing a pair with neither member queried cancels by exchanging those members. To survive, the prefix must pick one member per probe group and the tuple must consist of their pairs. If two observed probes are zero, exchanging their mates cancels the remaining determinant. A repetition of any nonzero mark is impossible. For a distinct prefix, there is **exactly one** assignment with nonzero determinant for this surviving tuple. When zero is omitted all marks are on the probes. Otherwise the missing mark goes to the mate of the sole zero probe. Its unconditional mass in the signal law is $2/(n)_m$.

Thus in the uncentered determinant calculation there are $p!$ terms of matching sign, giving $2p!/[4(n)_m]$ times the requested orientations and sign. The fair eligible reference has zero contrast by report matching. The noisy components raise every potentially informative word probability to at least order $n^{-m/2}$. Their contributions to $\mathbb E[s_1f']$ are bounded, including when $m=2$ and one component duplicates the signal histogram. The upper bound also checks out directly from
$$
 \frac{A}{s_1 f'}=
 \sqrt{\frac{(n-1)\prod_{a\ne1}s_a}{s_1-1}}\le n^{m/2}.
$$

For interleaving, I recommend adding the following argument. At a fixed parameter and learner tape, the likelihood of a compatible global history factors over people. Consequently the conditional bias of the sole terminal outcome depends only on that person's local prefix and terminal report. To bound the **expected** contribution of this person to the KL chain rule, freeze the other people's full tables under the true parameter. This leaves a deterministic local decision tree. Each leaf ending in an outcome contributes at most four times the squared signed joint mass divided by the full word probability. There are at most $O_m(1)$ leaves, and early stopping only removes contributions. Average back over the other tables and sum over people. This yields $O_m(N n^{m/2}/d^2)$. The fixed tables here serve only to average the conditional divergences. Revealing the mixture indicator, as permitted in the original [ungated proof](policy.tex), would remove the dilution and spoil this argument.

The number of independent signs is of order $d$, yielding the claimed $d^3/n^{m/2}$ threshold. For shallower observations the common bit is important. Whenever a queried eligible paired member exposes it, an entire probe group is absent. Swapping that group leaves eligibility and the observed reports intact and flips the tilt. This preserves the joint law even when several queried outcomes share the bit.

### Check the estimation rates

* The positive first draw gives a size weight $v$ and a uniform complement with counts $t$. The envelope means use $\mu'=\mathbb E[v\sqrt{A'}]\gtrsim n^{-1/2}$. Dividing the two envelope sums by this lower bound gives powers $(m+1)/2$ and $m/2$ respectively. The extra power in the second term is absorbed using weights $m/(m+1)$ and $1/(m+1)$.
* On the one-dimensional hard family $s_1f'\asymp_m n\sqrt z$ uniformly on the stated interval. Equal moments of $z$ give equal report moments. The contraction gives a sample lower bound proportional to $n^{-p/2}\exp(cn/k)$ where needed. The full-record lower bound $n^{(m+1)/2}$ more than offsets this polynomial loss by taking a geometric mean. The common-depth argument also handles a randomized depth chosen before data.
* Multiplying the preassigned group sizes by $n$ offsets the drop from a lower bound proportional to $\sqrt n$ for $\mu$ to one proportional to $1/\sqrt n$ for $\mu'$. The lower pair with weight $n^{-m/2}$ and $s_0=1,D$ has component scale $n^{m/2}\sqrt{s_0}$ and admits alignment with $O_m(D)$ changed entries. Preassignment must bind slots to people before screening.
* Acceptance is proportional to $s_1 f'$, with denominator $n(n-1)^{p/2}$. Even for $p=1$ the expected cost term $v f'\sqrt n$ is at most $s_1 f'$. The unit screening cost is covered since $s_1 f'\gtrsim_m1$. The original stopping and truncation proof applies. Independent fair coins on eligible items, zeros elsewhere, keep all observation lower bounds valid even with outcomes.

## Calibration and quantifiers

The covariance identity gives $n^{-1}\sum_j \mathbb E_s W_j^2=d\|c\|^2$. Conditional on the rare sets, the fixed-to-independent second moment ratio in the direction used in [calibration.tex](calibration.tex) is $(N_0)_\ell/N_0^\ell$. Multilinearity preserves this moment for the Gaussian replacement. With at least two frequent colors there is a retained column, and every monomial contains it exactly once. Conditional on the other independent Gaussian columns the polynomial is a centered normal, possibly zero. Jensen and the per-slice replacement error give the stated upper constant.

For the common construction, removing the constant direction from each exterior factor is exactly the orthogonal cycle projection. The projected color columns have Gram determinant $A/n$ and the last column has squared residual $1-1/s_{X_j}$. The sign variance argument is valid for the convex extension to the full Euclidean space. The squared positive differences at one vertex sum to at most four times the squared norm of a single subgradient. Thus the variance is $O(1/d)$, and $O_m(n^{m-1})$ histograms at tolerance $n^{-1/6}$ give failure $O_m(n^{-2/3})$. This yields one choice for all histograms simultaneously. For the sharp lower endpoint the vector sampled twice includes a zero at $j$ and still sums to zero. The bound $|u+v|\le1+uv$ follows by squaring, with slack $(1-u^2)(1-v^2)$. For the upper endpoint projection moves the singleton basis wedge by $O_m(n^{-1/2})$ in Euclidean norm, which controls the first-moment error by the root second moment. Both endpoints are asymptotic for the optimized histogram objective. They do not establish sharpness of the common policy's approximation ratio.

I recommend the following scope edits.

1. In [the abstract](paper.tex), specify active, exchangeable **report** tables with arbitrary conditional outcomes. Joint item exchangeability makes learning the actual improvement trivial. Allowing arbitrarily rare active tables removes the uniform finite relative guarantee. Explicitly say that the binary circle maximizes **terminal TV**, or equivalently improvement optimized over outcome laws. For example taking $Y_j=\mathbf1\{q_{c,j}<0\}$ gives the circle $c$ improvement $-\Phi$ and its reverse $+\Phi$ whenever the radius is positive. The same circle maximizes the gated binary objective by the identical vertex argument conditional on $X_j=1$.
2. In [the introduction](paper.tex) and the end of [gate.tex](gate.tex), say **at least** a common positive fraction. In [the common-component argument](inversion.tex) the two actual optima are equal to $\theta\Phi_{\rm hi}$. Their ratios to their respective radii differ. All policy improvements coincide across worlds, so even their disclosure leaves the testing pair intact. A fixed *equality* $V=c\Phi$ with known $c$ would defeat the separation.
3. Specify that the second-largest count grows on the contributing **tables**. Population frequencies can be balanced even if each table has exactly one minority report. In that example the normalized binary optimum tends to $1/2$. The relevant mixture distribution is $dP^\dagger=\sqrt A\,dP/\mu$. The Gaussian conclusion follows if the second-largest count diverges in $P^\dagger$-probability, by splitting at fixed $K$ and then sending $K$ to infinity.
4. In [precision.tex, lines 3–7 and 138–143](precision.tex), replace “far from” by “at least order $\min(n,1/\epsilon)$ copies of each answer.” These can be vanishing proportions. On the stricter range $s/n\in[\rho,1-\rho]$ for fixed $\rho>0$, Stirling gives relative error $O_\rho(1/n)$ and the power series of $\sqrt{1-(1-2s/n)^2}$ gives exponentially decreasing truncation error in the degree. A claim of the same obstruction at fractions bounded away from zero would therefore fail for $\epsilon\gg1/n$. For even $n$ the exact plateaus are smoothed. The proof uses the alternating increments near the ends.
5. In [finite.tex](finite.tex), the square root of a table entry is the minimax factor **uniformly over possible exact marginal laws**. For a particular given marginal law it can be smaller. At $n=31$, depth two and $\mathbb E z=30$, the folded count must be one and the value is identified exactly. In the reproduction paragraph say to average each law with its reflection. When an alternation error is zero, assign formal signs from the weights until the next insertion. The script's docstring points to a nonexistent `finite.md` and should refer to `finite.tex`.

## Reproducibility of my checks

I used the working files at base commit `4d582539dd41`. Their SHA-256 prefixes were `f5417f0f4c13` for the gate, `012be0d68a89` for calibration, `f65862ce4892` for the introduction, `ded202b1ab7c` for precision, `dc2993973d36` for the finite section and `1f62f1596b55` for the script. The checks use deterministic exact arithmetic on synthetic tables, with rounding only for display and no train/test split. From the repository root, `UV_CACHE_DIR=/tmp/lightgcn-uv-cache taskset -c 0,1 uv run --locked --offline python -B agents/before-learning/radius/exact_binary.py` reproduced `finite.json` byte for byte, SHA-256 `b0d6c3c27e354ddca0e07de2f2f5f822dc88f924082395c40464ac6f2a9974bc`. All 32 displayed rounded ratios agree. Independently summing $|i-j|\binom{15}i\binom{15}j$ over $s-i-j\in\{0,1\}$ and dividing by $\binom{31}s$ verifies the plotted points and both inequalities for all 30 active counts. The folded contacts are $1,3$ on the high side and $2$ on the low side.

For a separate exhaustive check of the signal cancellation, I used the following code with the same command replacing the script path by `-` and passing the code on standard input. The terminal is the final item, fixed affirmative. The first probe group contains two pairs, every other one contains one pair, and the remaining item is the terminal's mate. The table lists nonzero determinant assignments, ordered prefixes of item identities, and nonzero signed word masses across both tuples. This finite check tests cancellations and permutation signs, without estimating the asymptotic rates.

| $m$ | $n$ | Assignments | Prefixes | Nonzero masses |
|---:|---:|---:|---:|---:|
| 2 | 6 | 4 | 5 | 8 |
| 3 | 8 | 16 | 42 | 96 |
| 4 | 10 | 96 | 504 | 2304 |
| 5 | 12 | 768 | 7920 | 92160 |

```python
from collections import defaultdict
from itertools import permutations, combinations
from math import prod, factorial

for m in (2,3,4,5):
    p=m-1
    n=2*m+2
    colors=tuple(range(1,m))
    perms=list(permutations(colors))
    def sign(x):
        return (-1)**sum(a>b for a,b in combinations(x,2))
    probes=[(0,*range(2,m)),(1,*range(2,m))]
    indices=list(range(n-1))
    marked=[]
    for pos in permutations(indices,p):
        X=[0]*n
        X[-1]=1
        for i,a in zip(pos,colors): X[i]=a
        u=[sum(sign(c)*prod((X[2*j]==a)-(X[2*j+1]==a) for j,a in zip(H,c))
               for c in perms) for H in probes]
        assert sum(map(abs,u))<=1
        if any(u): marked.append((X,u.index(next(v for v in u if v)),sum(u)))
    paths=nonzero=0
    for A in permutations(indices,p):
        masses=defaultdict(int)
        coeff=[0,0]
        for X,h,u in marked:
            word=tuple(X[i] for i in A)
            masses[h,word]+=u
            if set(word)==set(colors): coeff[h]+=sign(word)*u
        for h,H in enumerate(probes):
            trans=set(i//2 for i in A)==set(H)
            actual={w:v for (k,w),v in masses.items() if h==k and v}
            assert set(actual)==(set(permutations(range(m),p)) if trans else set())
            assert all(abs(v)==1 for v in actual.values())
            direction=sign([i//2 for i in A])*(-1)**sum(i%2 for i in A)
            assert coeff[h]==trans*factorial(p)*direction
            nonzero+=len(actual)
        paths+=1
    print(m,n,len(marked),paths,nonzero)
```
