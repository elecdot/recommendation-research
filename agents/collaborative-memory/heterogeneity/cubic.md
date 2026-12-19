# Three observable factors below the sampling scale

19 December 2026 · New derivations for the [heterogeneous-market study](README.md), prompted by the zero-budget exception in [the matrix calculation](sharp-linear.md) and the [fixed-frequency question](../anchors/README.md). These are candidates for independent review. The algebraic checks at the end concern the finite graph identities. They do not independently verify the minimax argument.

## Findings

The [general theorem](#a-general-criterion-for-a-moment-budget-at-least-1n) at the end derives the controlling Taylor degree for arbitrary finite integer designs when the displacement radius is at least $1/n$ and the budget controls a sufficiently high moment. The cubic examples also give results under the ordinary variance constraint.

Use [the single-table model](collapse.tex). Assume the row alphabet is finite, the feature map is integer valued and $\mathcal K$ is compact, convex and has interior in the full mass-one hyperplane. The statistic $f$ has **least polynomial degree three in the observed features**. Put $a=\mathbb E_\Pi Ap$. Write $R_r(n,B,h)$ for the minimax expected absolute error for $p_* f$ under $\|Ap-a\|_{L^r(\Pi)}\le h$, with Euclidean norm inside the expectation. There is one table per market, all of size $n$, and $B$ independent markets. Use $r=\infty$ for an almost sure radius. We also give bounds for the exact law of one table, denoted below by $B=\infty$. All comparisons are up to constants for fixed features, alphabet, $f$ and $\mathcal K$, uniformly in sufficiently large $n$, $B\ge1$ and $h\ge0$ in the stated regimes.

* **Ordinary variance budget.** For every design of this kind and $B\le n^2$,
  $$
  R_2(n,B,h)\asymp 1\wedge(\sqrt{n/B}+nh).
  $$
  The same conclusion holds at every $B$ if $h\le1/\sqrt B$. For $\phi(x)=x$ on $\{0,1,2,3\}$ and $f=x^3$ it holds for **all** $B,h$, including exact table laws. Thus even within $nh^2\to0$ a cubic contrast can have a second transition.
* **Complete binary singles and pairs.** For the full cube and all its singletons and pairs the ordinary variance-budget risk stays of constant order if $h\ge1/n$ and $B\le n^3$. At $h=0$ it is of order $1\wedge\sqrt{n/B}$. The exact-law risk stays of constant order for $h\ge n^{-4/5}$. There is a gap between these conclusions, detailed below.
* **A fifth-moment or bounded-displacement condition.** For the complete binary design, every $5\le r\le\infty$ and $h\ge1/n$,
  $$
  R_r(n,B,h)\asymp 1\wedge\left(n^{3/2}/\sqrt B+n^4h^5\right).
  $$
  The radius $n^{-4/5}$ is sharp for consistency here. This stronger moment assumption has real content when rare markets are allowed. It does not follow from a variance bound at the same radius.

The same rates hold for regret uniformly over known prices. The upper bound uses the sign of the estimated net value. Each two-point lower bound uses its midpoint price. For a pure sign parity on the full cube, the constructions are centered at the uniform row law and give fixed price zero. A sign prediction comparison can use four or five context signs to predict the next sign by their product versus its negative.

## Bounds with an ordinary variance budget

For arbitrary integer features and least degree three, the following lower bounds hold simultaneously up to constants.

$$
R_2\ \gtrsim\
\max\left\{
1\wedge\sqrt{n/B},\
1\wedge(nh)\wedge(n/\sqrt B),\
1\wedge(n^{3/2}h^2)
\right\}. \tag{1}
$$

The binary design also gives

$$
R_2\ \gtrsim\
\max\left\{
1\wedge(nh)^2\wedge(n^{3/2}/\sqrt B),\
1\wedge(n^{8/5}h^2)
\right\}. \tag{2}
$$

For every design the upper bound is $R_2\lesssim1\wedge(\sqrt{n/B}+nh)$. Thus (1) matches it for $B\le n^2$ or $h\le1/\sqrt B$. The same upper bound holds for the other classes here. For the binary design and $B=\infty$ there is also an upper bound $C n^4h^2$. In particular the exact-law result for $r\ge5$ does not settle the whole range of $R_2$.

### Estimating cubic contrasts

It suffices to work with $B\ge n$ and $nh\le1$. Split the markets equally up to rounding, estimate $a$ by the average $\widehat a$ of the first half of the table means, and expand the target as a polynomial in $\phi-\widehat a$. The coefficients remain bounded. For each degree $1\le l\le3$, use the average in the other half of

$$
n^{-1}(Y_i-n\widehat a)^{\otimes l}.
$$

To see why this works, write $G_i=Y_i-n\mu_i$ and $\eta_i=\mu_i-\widehat a$, where $\mu_i=Ap_i$. Uniformly, $\mathbb E\|\eta_i\|^2\le C(h^2+1/(nB))$. Conditional on $p_i$, $\mathbb E\|G_i\|^{2l}\le C n^l$ by expanding a sum of bounded independent centered rows. For $l\le3$, $\mathbb E[G_i^{\otimes l}/n\mid p_i]$ is exactly the corresponding row moment about $\mu_i$, since a row occurring only once gives zero. The error in averaging these pure terms is $O(\sqrt{n/B})$. Shifting the row center from $\mu_i$ to $\widehat a$ costs $O(\mathbb E\|\eta_i\|)$ in mean. The three mixed or pure shift contributions at degree three have expected norms at most

$$
C\left(n\mathbb E\|\eta_i\|+
       n^{3/2}\mathbb E\|\eta_i\|^2+n^2\mathbb E\|\eta_i\|^3\right).
$$

The first two degrees cost no more. Boundedness and the two regime assumptions make the display $O(nh+\sqrt{n/B})$. Clipping the final answer to the utility range extends the guarantee to all regimes. For the exact law, use $a=\mathbb E Y/n$ directly and replace averaging by expectation.

### From a vanishing polynomial to a score bound

Here and below the degree of a zero means its order of vanishing at the all-ones point in Laurent coordinates. Put $Z_x=z^{\phi(x)}$, $F=\sum p_x Z_x$, $H_v=\sum v_x Z_x$. We need a variant of the algebra in [the higher-order paper](orders.tex). Let $P(p,z)$ be a fixed polynomial combination of products of exactly $q$ atom monomials $Z_x$, with polynomial coefficients in $p$. Assume it has a zero of order at least $d$ for every $p$. For a finite $R\ge d,q$ and every $n\ge R$,

$$
n F^{n-q}P(p,z)=\sum_{j=d}^R \frac{n}{(n)_j}
  \sum_\lambda c_{j,\lambda}(p)
  \partial_{u_1}\cdots\partial_{u_j} F^n . \tag{3}
$$

Directions on the right are fixed atom differences, and no derivative acts on a coefficient. Here is the extension to $q$ rows. In the finite-dimensional space of products of $q$ monomials expand $P$ in a fixed basis of its subspace vanishing to order $d$. The new coefficients are polynomial in $p$. For each basis element $P_0$ and anchor $b$, divide by $Z_b^q$ and work in lattice coordinates generated by the differences of the row features. In the Laurent ring the quotient belongs to the $d$th power of the ideal generated by $Z_x/Z_b-1$. In the algebra generated by the $Z_x/Z_b$, clear inverse factors with a monomial $M$ and multiply by $\sum_{i=0}^{d-1}(1-M)^i$. The leftover factor $(1-M)^d$ is already in that ideal power. Padding with the anchor gives a common length $L$ for $Z_b^{L-q}P_0$, written using $d$ differences and $L-d$ free atoms. Expand $F^{R-q}P_0$ for $R$ large enough that every multiset of $R-q$ rows contains some anchor at least $L-q$ times. Replace each remaining free atom by $F+\sum_y p_y(Z_x-Z_y)$ and multiply by $n F^{n-R}$. This proves (3), including at the boundary of possible table outcomes. The finite $R$ can be large.

On a compact subset of the row-law interior the coefficients of the left side of (3), divided by the corresponding conditional table probabilities, have $L^2$ norm at most $C n^{1-d/2}$. Indeed the $j$th raw-data derivative score is a sum over distinct ordered row indices of products of bounded centered scores. In its square only pairs with the same set of indices survive, giving squared norm $O((n)_j)$. Conditioning on the table only decreases this norm. The bound follows by summing the finitely many terms. This argument also gives the first term in (1) using two point masses at $p_0\pm t v$ for $t=c(1\wedge\sqrt{n/B})$, where $v$ annihilates all degrees through two and $vf\ne0$. Apply (3) with $P=H_v,d=3$, integrate the square-root likelihood derivative along the segment and tensorize over markets. The two priors satisfy $h=0$.

### A perturbation at width $h$

Choose such a $v$. Reduce the affine span of $\phi$ if needed as in [the matrix proof](matrix.tex), and take mass-zero directions $u_i$ with $Au_i=e_i$. Set $w_i(x)=\phi_i(x)v_x$ in these coordinates. Each $w_i$ has zero mass and zero feature mean. Define

$$
L_3=\partial_v-\frac{1}{3(n-1)}
                   \sum_i\partial_{u_i}\partial_{w_i}.
$$

Then $L_3F^n=n F^{n-2}(F H_v-\sum_i H_{u_i}H_{w_i}/3)$. In exponential coordinates $z=e^t$, the leading term of $H_v$ is $\sum v_x(t^\top\phi(x))^3/6$, and $H_{u_i}$ starts with $t_i$. The cubic term cancels by the definition of $w_i$. With a reduced basis, use the corresponding linear coordinates on feature differences and factor out the common monomial from the shift. Thus (3) applies with $q=2,d=4$. The conditional $L^2$ norm of this score is $O(n^{-1})$.

For clarity, here is the testing step used twice below. Around an interior $p_0$ take coordinates $(u,\mu)$ along the kernel of $A$ on mass-zero vectors and transverse to it. Take a smooth probability density $b_s$ with fixed compact width in $u$ and width $s$ in $\mu$, where $s$ is sufficiently small. Take a centered, slightly larger product density $g_s$ dominating the scaled bump and its rescaled derivatives through all required orders. Both have support in $\|\mu-Ap_0\|\le s$. For $L_3$,

$$
|L_3^* b_s|\le C[1+(ns)^{-1}]\,g_s. \tag{4}
$$

Only $u_i$ can differentiate across the fiber in the second-order term. Both $L_3$ and its later replacement kill constants and act on affine functions exactly as $\partial_v$. Hence $g_s\pm\delta L_3^*b_s$ are probability densities between $g_s/2$ and $3g_s/2$ for $\delta\le c(1\wedge ns)$. They share $Ap_0$ as their mean feature vector and their targets differ by $2\delta vf$.

Let $Q_g$ denote the table law under $g_s$ and $\Delta(y)=\int b_s(p)L_3 Q_p(y)\,dp$. Conditional Cauchy–Schwarz gives

$$
\sum_{Q_g(y)>0} \frac{\Delta(y)^2}{Q_g(y)}
\le \int\frac{b_s(p)^2}{g_s(p)}
       \sum_{Q_p(y)>0}\frac{(L_3 Q_p(y))^2}{Q_p(y)}\,dp
\le C n^{-2}.
$$

Set $s=\min(h,s_0)$ for small fixed $s_0$ and $\delta=c(1\wedge nh\wedge n/\sqrt B)$. The two release laws are $Q_g\pm\delta\Delta$ by integration by parts. Their KL divergence over $B$ markets is bounded by $C B \delta^2/n^2$. Choosing the constant small proves the second term in (1), even for an almost sure radius. At $h=0$ this term is zero.

For the third term, subtract the **exact** right-hand operator of (3) from $L_3$. The result annihilates every conditional table probability. In (4) the extra cost relative to $g_s$ is bounded by $C\sum_{j=4}^R n^{1-j}s^{-j}$, since the coefficients and all needed derivatives are bounded. Take $s=n^{-3/4}$ to bound this by a constant. This gives strictly equal table laws and a target gap bounded below by a constant. Mixing both priors with a common point mass at $p_0$ and retaining the fraction $1\wedge(h/s)^2$ gives the third term in (1) for the variance class. This dilution uses the weaker moment condition.

### Exact cancellation on four scalar levels

For $\phi(x)=x$ on $\{0,1,2,3\}$, take $v=(-1,3,-3,1)$. Put $u_a=e_{a+1}-e_a$, $w_b=e_{b+2}-2e_{b+1}+e_b$. For every $j=0,\ldots,3$, fix $a_j+b_j=j$ with $0\le a_j\le2$, $0\le b_j\le1$. Then

$$
L=\partial_v-\frac1{n-1}\sum_{j=0}^3p_j
            \partial_{u_{a_j}}\partial_{w_{b_j}}
$$

annihilates $F^n$ exactly for every $n\ge2$. Indeed $H_v=(z-1)^3$ and $H_{u_{a_j}}H_{w_{b_j}}=z^j(z-1)^3$. Since $Aw_b=0$, (4) applies, including derivatives hitting the coefficient $p_j$. The target derivative is $vx^3=6$. The two-point construction gives $1\wedge nh$ even with the exact table law and almost sure radius. Together with the other terms this proves the unrestricted statement for the four scalar levels.

## Complete binary tables

Use $k\ge5$ signs and attach a fixed sign $X_0=1$. The observed features are all edges $\phi_e=X_iX_j$ on the $k+1$ vertices. Replacing binary singleton and pair counts by these sign sums is invertible for known $n$ and changes fixed-dimensional displacement norms by at most constant factors. Each Walsh character has a unique label $A$ of even size, including vertex zero exactly when necessary. Write $\chi_A=\prod_{i\in A}X_i$ and $\theta_A=p\chi_A$. The observed labels are the edges. Those of sizes four and six have polynomial degrees two and three in the features. Choose a six-set $S$ with nonzero coefficient in the cubic contrast.

The change of variables $y_e=(z_e-z_e^{-1})/(z_e+z_e^{-1})$ and division by the common nonvanishing factor $\prod_e[(z_e+z_e^{-1})/2]$ per row give row polynomials

$$
H_A(y)=2^{-k}\sum_x\chi_A(x)\prod_e(1+y_e\phi_e(x))
      =\sum_{G:\partial G=A} y_G,\qquad
F=H_\varnothing+\sum_{A\ne\varnothing}\theta_A H_A .
$$

Here $G$ ranges over simple edge subsets, $y_G$ is their squarefree monomial and $\partial G$ lists odd-degree vertices. The factor is a product of the individual edge factors $(z_e+z_e^{-1})/2$. The change preserves orders of vanishing. Each $H_A$ with $A\ne\varnothing$ represents a mass-zero direction $v_A(x)=2^{-k}\chi_A(x)$. Only $|A|=2$ is transverse to the feature kernel.

### Lower bounds from canceling two consecutive orders

Define
$$
P_2=\frac13\sum_{e\subset S,\ |e|=2}H_e H_{S\setminus e},
\qquad
P_3=-\frac49\sum_{\{i,j\}\subset S}\sum_{l\in S\setminus\{i,j\}}
                   H_{il}H_{jl}H_{S\setminus\{i,j\}} .
$$

The polynomial
$$
P=F^2 H_S-(2F-H_\varnothing)P_2-P_3 \tag{5}
$$
has order at least five. For degree three, $H_S$ consists of the fifteen matchings of $S$ into three edges, and $P_2$ counts each three times before dividing by three. At degree four the terms involving $F-H_\varnothing$ cancel because of this matching. Since $H_\varnothing=1+O(\|y\|^3)$, it remains to count $H_S-P_2-P_3$. A repeated edge could be erased twice without changing the boundary, leaving at most two edges, which cannot have boundary $S$. There are just two types of graph.

* A star with three leaves and a disjoint edge in $S$. Choosing a single edge for $H_e$ gives four decompositions in $P_2$ before scaling. Choosing a path of length two for $H_e$ gives three. There are three eligible paths in $P_3$. The coefficient of $P_2+P_3$ is $7/3-3(4/9)=1$.
* A two-edge path with center outside $S$ plus two disjoint edges in $S$. There are two single-edge choices and one two-edge choice for $P_2$, and none for $P_3$. This gives one again. Such paths must be counted when more than five signs are available.

Restore the common factor of three row monomials to apply (3) to (5). The operator with symbol $n F^{n-3}P$ has first-order term $\partial_{v_S}$. To see the remaining orders write $2F-H_\varnothing=F+\sum_{A\ne\varnothing}\theta_A H_A$. Replace each product of $j$ nonempty directions times $nF^{n-j}$ by the corresponding derivative times $n/(n)_j$. All terms other than the first have $j=2$ or $3$ and include a direction preserving the feature mean. Thus on a bump of width $s$, the adjoint is bounded relative to $g_s$ by
$$
C[1+(ns)^{-1}+(ns)^{-2}].
$$
The derivative on the table probabilities has $L^2$ score norm $O(n^{-3/2})$ by (3) with $d=5$. The previous testing argument gives the first term of (2), even for an almost sure radius.

Subtract the right side of (3) from this operator for exact cancellation. The additional adjoint bound is $C\sum_{j=5}^R n^{1-j}s^{-j}$. For $s\ge1/n$ this is at most $C'n^{-4}s^{-5}$ by the finite number of terms. On taking $s=\min(h,s_0)$, the exact-law gap is at least a constant times $1\wedge n^4h^5$ whenever $h\ge1/n$, even for an almost sure radius. Alternatively set $s=n^{-4/5}$ and retain fraction $1\wedge(h/s)^2$ via common dilution. This gives the second term in (2) for the variance class.

### A matching estimator with a fifth-moment bound

The observed generating polynomial in the new variables is
$$
\Phi_n(y)=\prod_e (1+y_e)^{(n+Y_e)/2}(1-y_e)^{(n-Y_e)/2},
\qquad \mathbb E[\Phi_n\mid p]=F^n .
$$

For a polynomial or formal series let $M,D,W$ average its coefficients on, respectively, the fifteen perfect matchings of $S$, the sixty three-leaf stars plus an independent edge covering $S$, and the six five-leaf stars on $S$. Define
$$
\Lambda=(25M-30D+9W)/4.
$$
Then $\Lambda(H_S)=1$. On any product of at least two nonempty $H_A$ with at least one hidden label $|A|\ge4$, it vanishes. The following verifies the whole cancellation.

For a forest, each prescribed boundary selects at most one edge subset. Two different choices would differ by a nonempty even subgraph. In a product, these edge subsets must be disjoint and cover the forest. Hence all labels must lie in $S$ and their symmetric difference must be $S$. A hidden factor needs at least two edges, and at least three edges on the five-leaf star. Consequently the only possible types are the following, with the coefficient averages in order $M,D,W$.

| Product | $M$ | $D$ | $W$ |
| --- | ---: | ---: | ---: |
| $H_{S\setminus e}H_e$ | $1/5$ | $7/15$ | $1$ |
| $H_{S\setminus\{i,j\}}H_{il}H_{jl}$ for distinct $i,j,l$ | $0$ | $1/20$ | $1/6$ |

For the first type both ends of $e$ have to lie in one connected component. In the second type the paths for $il$ and $jl$ must not reuse an edge. Thus $l$ must be the center and $i,j$ must be leaves of its star. In the middle column there are three eligible forests among sixty. On a matching none works. Two hidden factors alone cannot have symmetric difference $S$ within six vertices. With any extra factors two hidden factors already require five edges and cannot fit the five-leaf star. These observations also exclude three or more additional edge factors alongside a hidden factor. The weighted sums of both rows are zero. Factors $H_\varnothing$ can only contribute their constant term on forests.

For a chosen center $b$ of the feature means let $F_b=H_\varnothing+\sum_e b_e H_e$. Its constant term is one. Use the statistic
$$
K_b=\frac1n\,\Lambda\!\left[\Phi_n/F_b^{n-1}\right].
$$
Only a formal expansion to degree five is needed. Put $G=F-F_b$. Then
$$
\frac{F^n}{F_b^{n-1}}=F_b+nG+\sum_{j=2}^n\binom nj G^j/F_b^{j-1}.
$$
The first term contributes zero, the second gives $n\theta_S$. In the sum every product containing a hidden label vanishes after applying $\Lambda$, also after expanding the denominator. The leftover terms are pure visible factors, each $G$ contributing a factor $\mu-b$. For bounded $b$,
$$
|\mathbb E[K_b\mid p]-\theta_S|
       \le C\sum_{j=2}^5 n^{j-1}\|\mu-b\|^j. \tag{6}
$$
Taking $b=a$ and the exact table law gives the stated bound $C n^4 h^2$ for $r=2$. For $r\ge5$ and $nh\ge1$ the bound is $C n^4 h^5$.

For finite $B$, it suffices to consider $n^{-1}\le h\le n^{-4/5}$ and $B\ge n^3$ since the global utility range handles larger errors. Estimate $b$ on an independent half as before. In this range the row-table mean has sixth central moment at most $C n^{-3}$, since the bounded shift satisfies $\mathbb E\|\mu-a\|^6\le C h^5$ and sampling noise contributes $O(n^{-3})$. Expanding the independent centered average gives $\mathbb E\|b-a\|^6\le C(nB)^{-3}$. Thus (6) costs at most $C(n^4 h^5+n^{3/2}/\sqrt B)$ in expected absolute bias.

For the fluctuation bound, degree $l\le5$ coefficients of $\Phi_n/F_b^{n-1}$ are at most $C(\sqrt n+\|Y-n b\|)^l$ in absolute value. Indeed the logarithm has linear coefficient $Y-(n-1)b$ and coefficients of order two through five bounded by $C n$. Exponentiate the truncated series. Hence
$$
|K_b|\le C n^{-1}(\sqrt n+\|Y-n\mu\|+n\|\mu-b\|)^5.
$$
On $\|\mu-b\|\le n^{-1/2}$ this gives second moment $O(n^3)$ using the conditional tenth sampling moment. Outside, the conditional expected absolute value is at most $C n^4\|\mu-b\|^5$. Its integral is $O(n^4 h^5+n^{3/2}B^{-5/2})$. Split the centered empirical error using these two events only in the proof. Conditional independence given $b$ controls the first part by $O(n^{3/2}/\sqrt B)$ and the triangle inequality controls the second by twice its mean absolute contribution. No latent clipping is needed in the estimator.

For the degree-two components of the target use the variance-budget estimator from [the second-order proof](design.tex), costing $O(B^{-1/2}+nh^2)$. This is within the claimed rate when $nh\ge1$. Observable terms cost $O(B^{-1/2})$. The finite Walsh sum, followed by clipping to the utility range, now proves the matching bound. For $h<1/n$ the ordinary cubic estimator already gives consistency if $B/n\to\infty$. In particular with arbitrarily many markets the threshold at $n^{-4/5}$ follows for every $r\ge5$.

### Why the four-level scalar argument cannot simply be copied

Near the origin of the $y$ coordinates a direct second-order cancellation of $H_S$ by terms containing both a nonconstant factor and a hidden factor would put $H_S$ in the ideal generated by products $H_A H_B$, $A\ne\varnothing$ and $|B|\ge4$. The forest functional proves this fails even with arbitrary formal power series as coefficients. Indeed the edge series $H_e=y_e+O(\|y\|^2)$ are formal coordinates by recursive substitution. Thus a coefficient can be expanded to degree five as a polynomial in these edge series, and every term in the ideal is killed by $\Lambda$. This rules out extending the scalar proof by that specific algebraic identity. It does not establish a better exact-law upper bound for arbitrary variance-limited mixtures.

## Exact coefficient checks

The following independent enumeration uses bit sets for vertices, with $S$ the first six. It lists all edge partitions of each of the 81 forests and forms the class-weighted coefficient sum for every hidden product. Equal labels in a product would supply an additional factorial, immaterial for zero and absent for the surviving single label. It also checks the two possible shapes in (5) with up to two external vertices. Run in the root uv project as in the [matrix review](matrix-review.md) with the code below on standard input. The run used Python 3.12.16, a single CPU and no external data. A first trial counting overlapping paths as disjoint failed this test. The displayed weights include the correction.

~~~python
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import comb
def partitions(g):
    if not g:
        yield ()
        return
    e, *tail = g
    for parts in partitions(tail):
        yield (e,) + parts
        for j,p in enumerate(parts):
            yield parts[:j] + (e^p,) + parts[j+1:]
def edges(d):
    return [2**i + 2**j for i,j in combinations(range(d),2)]
def forests(d, degree):
    for g in combinations(edges(d),degree):
        odd = 0
        for e in g:
            odd ^= e
        if odd == 63:
            yield g
def star(g):
    return any(all(e & (1 << i) for e in g) for i in range(6))
L = defaultdict(Q)
for k,c in [(3,25),(4,-30),(5,9)]:
    examples = [g for g in forests(6,k) if k<5 or star(g)]
    print(k,len(examples))
    for g in examples:
        for masks in partitions(g):
            if any(x.bit_count()>2 for x in masks):
                L[tuple(sorted(masks))] += Q(c,4*len(examples))
assert {k:v for k,v in L.items() if v} == {(63,):1}
print("hidden products",len(L)-1)
for d in [6,7,8]:
    counts=Counter()
    for g in forests(d,4):
        inner=sum(e<64 for e in g)
        paths=[(x,y) for x,y in combinations(g,2) if (x^y).bit_count()==2 and (x^y)<64]
        forks=sum((x|y)<64 for x,y in paths)
        assert Q(inner+len(paths),3)-Q(4*forks,9)==1
        counts[(inner,len(paths),forks)] += 1
    print(d,dict(counts))
~~~

The output was

~~~text
3 15
4 60
5 6
hidden products 75
6 {(4, 3, 3): 60}
7 {(4, 3, 3): 60, (2, 1, 0): 45}
8 {(4, 3, 3): 60, (2, 1, 0): 90}
~~~

## Further checks

The most consequential unresolved case is the variance class with $1/n\le h\ll n^{-4/5}$ and $B\gg n^3$. The fifth-order statistic pays for rare displacements through its fifth moment. Replacing this moment by a power of the second moment without a tail assumption would invalidate the proof. Another point for review is the dependence of finite constants on the ambient feature count and the algebraic degree $R$ in (3). The results concern fixed dimension.

## A general criterion for a moment budget at least $1/n$

This section extends the preceding argument beyond cubic targets. It concerns a class that **allows** displacements in the reported means. The experiment in which every reported mean is fixed, discussed in [the anchor study](../anchors/README.md), has a different nuisance space.

Keep the finite alphabet, integer feature map, full-dimensional compact convex $\mathcal K$, exogenous common sample size and i.i.d. market assumptions. In this section $f$ is any fixed row utility outside $\operatorname{span}(1,\phi)$. It need not be representable as a polynomial in the features. Write
$$
\mathcal T=\{u:\sum_xu_x=0\},\qquad
\mathcal V=\{v\in\mathcal T:Av=0\}.
$$
First translate one row feature to zero and use a basis of the lattice of feature differences. This recodes each table reversibly and preserves orders of vanishing. The physical displacement norm can still be computed in the original features. In the arguments below use a fixed small constant multiple of each bump width to respect this norm. A change of basis changes only the constants. If the span is zero-dimensional then a nonconstant utility already has constant risk with a constant table. Assume positive dimension $d$.

In $\mathcal R=\mathbb R[z_1^{\pm1},\ldots,z_d^{\pm1}]$, put
$$
 I=(z_i-1:1\le i\le d),\qquad
 J=(H_v:v\in\mathcal V),\qquad
 H_v=\sum_x v_x z^{\phi(x)} .
$$
Here $J$ is the ideal generated by all directions invisible to the population means. In particular $J\subseteq I^2$. The order-$D$ jet is the Taylor polynomial through total degree $D$ at the all-ones point, equivalently the class in $\mathcal R/I^{D+1}$. Define $D$ to be the least integer for which a linear functional $\Lambda$ on these jets satisfies
$$
\Lambda(H_v)=vf\quad (v\in\mathcal V),\qquad
\Lambda(IJ)=0 . \tag{7}
$$
Set $D=\infty$ if no such integer exists. Since $f$ is nonaffine, any finite $D$ is at least two. The test in (7) is finite linear algebra at each proposed degree. Translation of features only multiplies the generators by a common monomial equal to one at the expansion point. It acts trivially on their classes modulo $IJ$.

**Theorem.** For $D<\infty$, $D\le r\le\infty$ and $h\ge1/n$,
$$
 R_r(n,B,h)\asymp
  1\wedge\left(n^{D/2-1}/\sqrt B+n^{D-1}h^D\right). \tag{8}
$$
For $D=\infty$, $h\ge1/n$ and any $r\ge1$, the risk has constant order even for the exact table law. The constants can depend on the fixed model and target. The results also apply to worst-known-price regret. For finite $D$ and $1\le r<D$, the exact-law lower bound
$$
R_r(n,\infty,h)\gtrsim 1\wedge (n^{1-1/D}h)^r \tag{9}
$$
holds for every $h\ge0$. We do not claim an upper bound matching (9) in general.

### Upper bound for finite $D$

For a bounded center $b$ in the feature mean space, choose $U:\mathbb R^d\to\mathcal T$ with $AU=\operatorname{Id}$. Choose an affine mass-one vector $p^b$ with $Ap^b=b$, using $U$ and any fixed reference row law. It may be signed. Put $F_b=\sum p^b_x z^{\phi(x)}$ and use its formal inverse at one, which exists because $F_b(1)=1$. For $y=Y_n/n$ define
$$
K_b=p^b f+[U(y-b)]f-\Lambda(H_{U(y-b)})
    +\frac1n\,\Lambda\left(\frac{z^{Y_n}}{F_b^{n-1}}-F_b\right). \tag{10}
$$

Given $p$, write $\mu=Ap$, $\Delta=\mu-b$, $v=p-p^b-U\Delta\in\mathcal V$, $G=H_v+H_{U\Delta}$. The expected numerator in (10) uses $F_p^n=(F_b+G)^n$. The linear term $nG$ in the expansion after dividing by $F_b^{n-1}$ gives $vf$ and the term in $U\Delta$ removed in (10). For $j\ge2$, every term of $G^j$ containing $H_v$ belongs to $IJ$, as its other factors include a mass-zero direction. Multiplying by the formal power $F_b^{1-j}$ preserves this property through degree $D$ because a truncated Taylor series has a polynomial representative. Terms with $j>D$ have zero jet. The inverse coefficients to any fixed order are uniformly bounded for bounded $b$. Thus
$$
|\mathbb E[K_b\mid p]-pf|
   \le C\sum_{j=2}^D n^{j-1}\|\mu-b\|^j . \tag{11}
$$
With $b=a$, the bound after averaging is $O(n^{D-1}h^D)$ since $nh\ge1$ and $r\ge D$. This covers the exact-law problem.

It suffices to treat $h\le n^{-1+1/D}$ and $B\ge\max(2,n^{D-2})$, since a constant suffices outside this range. From the first half of the markets take $b$ to be the average table mean. Each centered table mean has $L^D$ norm $O(n^{-1/2})$ by the displacement bound and bounded row sampling. Hence
$$
\|b-a\|_{L^D}\le C(nB)^{-1/2}.
$$
For instance, symmetrize by subtracting independent copies, insert independent fair signs, and condition on the differences. For a scalar coordinate the sign sum has conditional $D$th norm at most $C_D$ times the Euclidean norm of its coefficients, by expanding the next even moment. Minkowski in $L^{D/2}$ applied to the sum of squares gives the stated factor. The dimension is fixed. Thus (11), averaged over $p,b$, costs at most $C(n^{D-1}h^D+n^{D/2-1}/\sqrt B)$.

Average (10) on the other half. The linear coefficient in $\log(z^{Y_n}/F_b^{n-1})$ at one is $Y_n-(n-1)b$, and every coefficient of degrees two through $D$ is bounded by $C n$. Exponentiating shows
$$
|K_b|\le C\left[1+\frac{(\sqrt n+\|Y_n-n\mu\|+n\|\mu-b\|)^D}{n}\right].
$$
Split the statistic in the proof according to $\|\mu-b\|\le n^{-1/2}$. On this event its conditional second moment is $O(n^{D-2})$ by the bounded-row $2D$th sampling moment. Off this event its conditional first absolute moment is at most $C n^{D-1}\|\mu-b\|^D$. Given $b$, the first part averages with error $O(n^{D/2-1}/\sqrt B)$. The mean error of the second part costs at most twice its first absolute moment, of order $O(n^{D-1}h^D+n^{D/2-1}B^{-D/2})$ after averaging over $b$. The split uses no latent variables in the actual statistic. This proves the upper bound with only a $D$th displacement moment.

### Matching lower bound for finite $D$

Failure of (7) at $D-1$ means there is a $v\in\mathcal V$ with $vf\ne0$ and
$$
H_v\in IJ+I^D .
$$
Indeed otherwise the map $v\mapsto vf$ factors through the image of $v\mapsto H_v$ in the finite-dimensional quotient by $IJ+I^D$, and its extension gives the missing functional. Expand
$$
H_v=\sum_i g_i H_{w_i}+P,\qquad
g_i\in I,\quad w_i\in\mathcal V,\quad P\in I^D .
$$
Divide by $F=F_p$ and use local coordinates $y_l=H_{U e_l}/F$, where $e_l$ is a coordinate vector of $\mathbb R^d$. Their Jacobian at one is the identity. To any fixed order the inverse is obtained by solving each successive Taylor degree with that identity linear part. Its coefficients are polynomial in $p$, since $F(1)=1$ on the mass-one hyperplane. Expand each $g_i$ in these coordinates and retain degrees $1$ through $D-3$, omitting the sum if $D\le3$. Because $H_{w_i}/F$ vanishes to order at least two, we obtain
$$
\frac{H_v}{F}
-\sum_{i,\alpha} c_{i,\alpha}(p)
    \left(\prod_l (H_{Ue_l}/F)^{\alpha_l}\right)
      \frac{H_{w_i}}F
=O(\|z-\mathbf1\|^D). \tag{12}
$$

Multiplying by $F^q$ for $q=\max(1,D-2)$ gives a polynomial $P_D$ satisfying (3) with order $D$. Multiplying (12) instead by $nF^n$ gives an operator $L$ on $F^n$ with first term $\partial_v$ and all remaining terms of order $j=|\alpha|+1\ge2$, with coefficient $n c_{i,\alpha}(p)/(n)_j$ up to sign. At least one of the $j$ directions is in $\mathcal V$. Thus its adjoint on the bump of width $s$ used in (4) costs at most
$$
C\left[1+\sum_{j=2}^q(ns)^{1-j}\right]g_s
$$
in absolute value. This is $O(g_s)$ for $s=\min(h,s_0)$ and $h\ge1/n$. Equation (3) gives a conditional score bound $O(n^{1-D/2})$. Repeating the two-prior test following (4) with $\delta=c(1\wedge n^{D/2-1}/\sqrt B)$ proves the sampling term.

Now subtract the exact right side of (3) for $P_D$ from $L$. As before this annihilates all table probabilities and still acts on affine functions as $\partial_v$. The additional cost is at most $C\sum_{j=D}^R n^{1-j}s^{-j}g_s\le C' n^{1-D}s^{-D}g_s$ when $ns\ge1$. Taking $\delta=c(1\wedge n^{D-1}h^D)$ yields the exact-law term of (8). Both bounds used an almost sure radius. The two lower bounds together give (8). To prove (9), use the constant gap at $s=n^{-1+1/D}$ and mix with the common center, retaining mass $1\wedge(h/s)^r$.

### Infinite $D$

Here we give the algebraic step that turns failure at every finite order into one exact identity. For all large $N$,
$$
I^N\cap J\subseteq IJ .
$$
To see this take the graded ring $\mathcal A=\bigoplus_{l\ge0}I^l t^l$. It is generated by $z_i,z_i^{-1},(z_i-1)t$ and hence is Noetherian by the Hilbert basis theorem. Its graded ideal $\bigoplus_{l\ge0}(I^l\cap J)t^l$ has finitely many homogeneous generators, by taking homogeneous parts of any finite generating set. Above their largest degree each product contributing to the ideal includes a positive power of $I$ multiplying an element in $J$. This proves the inclusion.

For such an $N$, failure at degree $N-1$ gives $v$ with $vf\ne0$ and $H_v\in IJ+I^N$. Since $H_v\in J$ we get $H_v\in IJ$ exactly. It remains to avoid non-realizable row shifts in the corresponding table identity. Fix an anchor $b$, put $u_x=Z_x/Z_b$, and work in the smaller algebra generated by the $u_x$. Let $I'$ be generated by $u_x-1$ and $J'$ by $H_w/Z_b$ for $w\in\mathcal V$. Localizing at the $u_x$ gives the full Laurent ring, by lattice generation, and extends these ideals to $I,J$. Therefore some monomial $M$ in the $u_x$ has $M H_v/Z_b\in I'J'$. Since $(1-M)H_v/Z_b\in I'J'$ already, $H_v/Z_b\in I'J'$. Padding and taking a common length over anchors as in (3) represents $H_v F^{R-1}$ as a finite combination of terms with one factor $H_w$ for $w\in\mathcal V$, one row difference, and $R-2$ free atom factors. Expand the free factors as before. Multiplication by $nF^{n-R}$ yields an exact expression for $\partial_v F^n$ in derivatives of orders $2,\ldots,R$, each containing at least one direction in $\mathcal V$ and carrying the factor $n/(n)_j$. Subtracting these derivatives gives an exact null operator with bounded adjoint cost at width $1/n$. The previous two-prior construction now gives a constant gap.

### Examples and the zero-displacement boundary

* A quadratic target outside the affine span has $D=2$. The order-two derivatives detect it on $\mathcal V$ and $IJ\subseteq I^3$.
* In the four-level scalar example, $(z-1)^2\in J$ and $H_v=(z-1)^3\in IJ$ with $vf\ne0$. Thus $D=\infty$, although at $h=0$ the exact law identifies every cubic contrast.
* For full binary singles and pairs, a least-degree-three target has $D=5$. For any six-set with nonzero Walsh coefficient, (5) puts $H_S$ in $IJ+I^5$ after removing the unit translates. The functional $\Lambda$ on forests establishes (7) at degree five for that character. The common row factor removed in the graph coordinates is a unit with constant one and does not alter any hidden generator modulo $IJ$. Sum these functionals and the order-two ones for lower terms as needed.
* At $h=0$ all latent laws are confined to a common fiber. After centering at a point $p_0$ on that fiber, every displacement direction in the generating expansion is hidden. Only products of two or more **hidden** directions divided by the corresponding powers of $F_{p_0}$ occur. The annihilation condition for $IJ$ in (7) also includes products with visible directions. In the proof of (8) those mixed directions are paid for by a width of at least order $1/n$. A width of zero cannot justify that proof. In particular a cubic target at $h=0$ has rate $1\wedge \sqrt{n/B}$ by the first bound and estimator above, even when $D=5$ or $D=\infty$. The fixed-mean experiment merits separate analysis at higher degrees.
