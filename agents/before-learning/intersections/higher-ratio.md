# A power separation after every fixed order of overlap

25 December 2026, UTC+8 · Independent construction for the [split study](README.md) · Based on the gain and exactness arguments in [the sign lift](lift.tex)

## Statement

There exist absolute constants $c,C_1,C_2>0$ with the following property. For every integer $t\ge2$ and every positive rational $b\le c/t^2$, two finite binary tables $X,Y$ with every margin one half satisfy

$$
\Delta(Y)=b,\qquad C_1 t b^{3/2}\le \Delta(X)\le C_2 t b^{3/2}.
$$

Their labeled joint counts of every pattern on any at most $t$ rows coincide. The same is true on columns. In both tables the maximizing split is the same and is unique up to simultaneous reversal.

In particular if $t\sqrt b\to0$ the smaller gain can be $o(b)$. This example supplies no matching lower bound on the gain of every compatible table. At $t=2,3$ a stronger example is in the [split study](lift.tex).

## Two latent types with unequal first absolute moments

Let $d=\lfloor t/2\rfloor$, and choose a rational $0<\eta\le1/(100d)$. We first construct a rational law on $(s,\kappa)$ with $0<s\le1$, $\kappa\in\{-1,1\}$ satisfying

$$
\mathbb E \kappa s^{2a}=0\quad(0\le a\le d),\qquad
\mu_+=\mathbb E[s{\bf1}_{\kappa=+1}]\asymp\eta,\qquad
\mu_-=\mathbb E[s{\bf1}_{\kappa=-1}]\asymp d\eta^2 .
\tag{1}
$$

Use the two small nodes $\eta^2,\eta$ and the $d$ nodes $s_j=(2j-1)/(2d)$, $1\le j\le d$. Let $L_j$ be the Lagrange basis polynomials for $s_1^2,\ldots,s_d^2$. Assign signed weights $1$ at $\eta$,

$$
a_j=-\frac{\eta^2-\eta^4}{s_j^2-\eta^4}\,L_j(\eta^2)
$$

at $s_j$, and $a_*=-1-\sum_j a_j$ at $\eta^2$. Every polynomial $F$ of degree at most $d$ can be written as $F(z)=F(\eta^4)+(z-\eta^4)G(z)$, with $\deg G<d$. Interpolate $G$ at the $s_j^2$ to see that these signed weights annihilate $F(s^2)$. Take the normalized absolute weights for probabilities and their signs for $\kappa$.

For clarity the absolute constants can be checked as follows. We have

$$
|L_j(\eta^2)|\le |L_j(0)|
=\frac{4}{2j-1}
 \frac{(d!)^2}{(d-j)!(d+j-1)!}
 \prod_{\ell=1}^d(1-1/(2\ell))^2
 \le \frac{4}{2j-1}.
$$

The factorial ratio is at most $d$, and the product at most $1/(d+1)$ by comparison with $\prod_{\ell=1}^d\ell/(\ell+1)$. Consequently

$$
\sum_j|a_j|\le64d^2\eta^2,\qquad
\sum_j|a_j|s_j\le32d\eta^2 .
$$

Also $L_1(\eta^2)\ge1$, so $a_1<0$ and $|a_1|s_1\ge d\eta^2$. The weight $a_*$ is negative. The normalizer is in $[1,3]$, giving

$$
\eta/3\le\mu_+\le2\eta,\qquad d\eta^2/3\le\mu_-\le 34d\eta^2 .
$$

## Mean kernels

Draw independent latent types $(s,\kappa),(s',\kappa')$ on opposite sides. Use the means

$$
A=ss'\big[{\bf1}_{\kappa\ne\kappa'}+\eta{\bf1}_{\kappa=\kappa'}\big],
\qquad
B=ss'\big[{\bf1}_{\kappa=\kappa'}+\eta{\bf1}_{\kappa\ne\kappa'}\big].
$$

All entries are at least $\eta^5$. Write $D$ for the maximum expected kernel times one sign function on each side, with no balance constraints. Then the simultaneous constant signs are uniquely optimal up to reversal. The two maxima are

$$
D(A)=2\mu_+\mu_-+\eta(\mu_+^2+\mu_-^2)\asymp d\eta^3,\qquad
D(B)=\mu_+^2+\mu_-^2+2\eta\mu_+\mu_-\asymp\eta^2 .
\tag{2}
$$

The latent types alone do not yet give a binary example. The following lift enforces all the labeled overlap identities while preserving both optima exactly.

## A sign lift for the two means

Take a sign matrix $M(v,u)$ of order $h$ with every row and column mean $\eta$ and with $\|M-\eta\|\le\delta$ in probability-normalized operator norm. Such matrices exist by the regular sign block lemma of [the split study](lift.tex). Write $P(v,u)=(1-M(v,u))/2$.

Choose an integer $L$ with $(1+s)L/2$ integral for every type. Besides its latent type, a row has a uniform pair $(v,a)\in[h]\times[L]$ and, independently of this pair given the type, a word $z(u,b)$ indexed by $(u,b)\in[h]\times[L]$. For each $u$ independently the $L$ letters are uniformly ordered signs with mean $s$ exactly. A column has analogous independent coordinates $(u,b)$ and a word $w(v,a)$ of mean $s'$ on every block. All laws are finite and rational. Replicate to uniform finite populations. The construction uses every word with its prescribed multiplicity and draws no random matrix of observed entries.

For $e=-1,+1$ use the sign kernels

$$
T_e=z(u,b)w(v,a)(e\kappa\kappa')^{P(v,u)} .
\tag{3}
$$

Conditional on the latent types, the kernel has exact mean $A$ or $B$, respectively, even if one fixes an entire fine row or an entire fine column. Indeed averaging over the opposite word contributes its mean, averaging over the opposite fine index averages one's own word to its block mean, and the row or column sums of $M$ give the indicated coefficients.

### Every even product through order $t$

Fix an arbitrary list of $k\le t$ fine rows, $k$ even. At a fixed column index $(u,b)$, the product across these rows can differ between $T_-$ and $T_+$ only if $\sum_i P(v_i,u)$ is odd. In this case its dependence on the column's remaining variables $(s',\kappa',w)$ is a fixed scalar times

$$
\kappa'\prod_{i=1}^k w(v_i,a_i).
$$

For a block $v$ discard repeated letters in pairs. If $m$ indices remain in that block, their conditional product expectation is

$$
R_m(s')=\binom Lm^{-1}
\sum_{j=0}^m(-1)^j
 \binom{L(1-s')/2}{j}\binom{L(1+s')/2}{m-j}.
$$

This is a polynomial of degree at most $m$ with parity $m$. Independence across blocks therefore gives an even polynomial in $s'$ of degree at most $k$. Its product with $\kappa'$ has zero expectation by (1). This applies to arbitrary named rows including repeated indices and arbitrary coincidences of the fine names. The column calculation is identical.

### Small residuals

For either kernel subtract its corresponding mean kernel $C=A$ or $B$. Decompose the difference first into the two terms

$$
(z-s)w(e\kappa\kappa')^{P},\qquad s(w-s')(e\kappa\kappa')^{P},
$$

then the remaining mask fluctuation $ss'[(e\kappa\kappa')^P-\mathbb E_{u,v}(e\kappa\kappa')^P]$. Conditional on any pair of types this last term is zero or $ss'(M-\eta)$. Its norm on the full space is at most $\delta$ by Cauchy–Schwarz over the types.

For the first term apply its operator to any column function $g$ of $L^2$ norm one. Fix the row type and $(v,a)$. The result is

$$
(hL)^{-1}\sum_{u,b}(z(u,b)-s)\,q(u,b),\qquad
q(u,b)=\mathbb E[w(v,a)(e\kappa\kappa')^{P(v,u)}g\mid u,b].
$$

Here $(hL)^{-1}\sum_{u,b}|q(u,b)|^2\le1$. On each block the ordinary covariance of $z$ has zero constant eigenvalue and other eigenvalues $(1-s^2)L/(L-1)\le2$. Different blocks are independent. The second moment of the displayed output over the word, conditional on the type and indices, is at most $2/(hL)$. Bound the second term the same way after transposing, with the bounded scalar $s$ in place of $w$. Thus

$$
\|T_e-C\|\le\delta+2\sqrt{2/(hL)} .
\tag{4}
$$

### An arbitrary target and exact maximization

For $0<b\le(600t)^{-2}$ rational choose rational $5\sqrt b\le\eta\le6\sqrt b$. Then $\eta\le1/(100d)$. Since $\eta^2/9\le D(B)\le9\eta^2$ the rational number $\theta=2b/D(B)$ is in $[1/162,1]$. Multiply both sign kernels by the same independent regular sign block $J$ of mean $\theta$ with $\|J-\theta\|\le\delta$. This is a tensor product on fresh coordinates. The even product identities persist by factoring the expectation over the new name. The within-type means are now $\theta C$, still exact on each fine row and column. The new residual $R$ has norm at most $2\delta+2\sqrt{2/(hL)}$ by (4) and the unit bound on the sign kernel.

Choose $\delta$ sufficiently small and then $L$ sufficiently large to make this norm strictly below $\theta\eta^5$. For arbitrary fine signs $f,g$, let $f_0,g_0$ be their conditional means on latent types. The loss from the constant pair in the base part is

$$
\theta\mathbb E[C(1-f_0g_0)]
\ge\frac{\theta\eta^5}{2}
 \big(\|f-f_0\|_2^2+\|g-g_0\|_2^2\big).
$$

The exact margins imply the residual contributes only $\langle f-f_0,R(g-g_0)\rangle$. This cannot erase the loss when either variance is positive. Hence every optimal pair is type-constant, and positivity of $C$ forces exactly simultaneous constant signs.

Finally attach independent orientations $\sigma,\tau\in\{-1,1\}$, each uniform. Set the binary entries to $(1+\sigma\tau T_e J)/2$. This gives half margins and kills every odd product on either side. Expanding indicators of the specified patterns proves equality of the required joint counts. A sign test on the doubled spaces induces half-differences in the two unit boxes before doubling. Every such pair of box vectors is realizable as means of independent random sign functions on the two sides. Its optimality requires their product support to consist only of simultaneous constant signs. This forces the half-differences themselves to be simultaneous constant signs. The corresponding split is balanced on both sides. Thus the unique split up to reversal has gains $\theta D(A)/2,\theta D(B)/2$. By (2) these are $\asymp t b^{3/2}$ and exactly $b$.

The construction has no economical size claim. It is an exact feasibility result for finite tables of unrestricted size.

## Exact synthetic checks

Using the repository's root project and the source below at commit base 147127f, CPython 3.12.16 with the lock digest prefix fbc425c3b208, the code checks moment cancellation through order 24 at twelve parameter choices. It reconstructs the weights by direct divided differences. Repetitions in each block reduce to a partition of an even number of surviving letters. The check covers 10,239 such patterns. Separately it enumerates 148,610 fixed-word products for a ten-letter check of the hypergeometric formula. There are no external records, training, random draws or holdout split. These are checks of the exact identities, without instantiating the large lifted matrices.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache taskset -c 0,1 uv run --offline --locked python -W error -B - <<'PY'
from fractions import Fraction as Q
from math import prod, comb
from itertools import combinations

def partitions(n, k):
    if not n:
        yield ()
    for i in range(min(k,n),0,-1):
        for p in partitions(n-i, i):
            yield (i,)+p

def word(L,m,s):
    p = (1+s)*L/2
    assert p.denominator == 1
    p = int(p)
    return Q(sum((-1)**j*comb(L-p,j)*comb(p,m-j) for j in range(m+1)),comb(L,m))

checks=0
for d in range(1,13):
    eta = Q(1,100*d)
    s = [eta**2,eta]+[Q(2*j-1,2*d) for j in range(1,d+1)]
    # Direct divided-difference weights, independent of the two-node formula.
    a = [1/prod(x*x-y*y for y in s if y!=x) for x in s]
    a = [x/a[1] for x in a]
    for i in range(d+1):
        assert sum(x*y**(2*i) for x,y in zip(a,s))==0
    assert a[0]<0 and a[2]<0
    assert sum(map(abs,a[2:]))<=64*d*d*eta**2
    z = sum(map(abs,a))
    p = sum(max(0,x)*y for x,y in zip(a,s))/z
    m = sum(max(0,-x)*y for x,y in zip(a,s))/z
    assert eta/3<=p<=2*eta and d*eta**2/3<=m<=34*d*eta**2
    A = 2*p*m+eta*(p*p+m*m)
    B = p*p+m*m+2*eta*p*m
    assert eta**2/9<=B<=9*eta**2
    assert 2*d*eta**3/9<=A<=144*d*eta**3
    b = (eta/5)**2
    theta = 2*b/B
    assert Q(1,162)<=theta<=1
    L = 2*(100*d)**2
    R = {j:[word(L,j,y) for y in s] for j in range(2*d+1)}
    for l in range(0,2*d+1,2):
        for pattern in partitions(l,l):
            assert sum(x*prod(R[j][i] for j in pattern) for i,x in enumerate(a))==0
            checks+=1

# An independent exhaustive check of the letter correlations at four nodes.
L=10
s=[Q(2*j,L)-1 for j in range(6,10)]
a=[1/prod(x*x-y*y for y in s if x!=y) for x in s]
vectors=0
for m in range(5):
    for idx in combinations(range(L),m):
        for x in s:
            choices=list(combinations(range(L),int((1+x)*L/2)))
            r=Q(sum(prod(1 if k in row else -1 for k in idx) for row in choices),len(choices))
            assert r==word(L,m,x)
            vectors+=len(choices)
print("moment patterns",checks,"fixed-word products",vectors)
PY
~~~

---

# A chain of signed moment corrections approaches the quadratic exponent

The following independent construction improves the exponent of the preceding two-type example. We retain its simpler proof for the explicit dependence on $t$ and the common unique maximizing pair. The chain need not have a common maximizing pair. Its constants may depend on $t$.

**Theorem.** Fix $t\ge2$. For every sufficiently small positive rational $b$ there are finite half-regular binary tables $X,Y$ with equal labeled joint counts through order $t$ on both sides such that

$$
 \Delta(Y)=b,\qquad
 \Delta(X)\le C_t b^2
   \left(\frac{\log(1/b)}{\log\log(1/b)}\right)^6 .
\tag{5}
$$

In particular the lower envelope has quadratic exponent, in the sense of the logarithm of the gain divided by $\log b$, by the [two-Gram inequality](inequality.tex). This proof does not optimize the power of the logarithm.

## Why the coordinates run in opposite orders

Use an integer $n\ge8$ and a rational $a\in[1/(2n),2/n]$. Variables $x,y$ lie in $[-1,1]^n$. Write $\kappa,\kappa'\in\{-1,1\}$ for the signs of atoms of a signed measure on that cube. We will use

$$
K(x,y)=\sum_{i+j=n+1} x_i y_j
       - a\sum_{i+j=n+2} x_i y_j,\qquad
W=n+(n-1)a .
\tag{6}
$$

The indices run from 1 through $n$. Write $r_i=a^{-(n+1-i)}x_i$ and $s_j=a^{-(n+1-j)}y_j$, with $r_{n+1}=0$. Then

$$
K(x,y)=a^{n+1}\sum_{j=1}^n (r_{n+1-j}-r_{n+2-j}) s_j.
\tag{7}
$$

A positive initial atom has $r_i=1$ for every $i$, or $r_i=-1$ for every $i$. Give each weight $1/2$. Include a negative atom of mass one at the origin. These comprise layer zero. The initial atom paired with itself has kernel value $a^{n+1}$.

At layer $k=1,\ldots,n$ put $j=n+1-k$. The allowed additions have the form

$$
     x_i=a^{j-i}U\quad(i<j),\qquad x_j=z,\qquad
                (x_{j+1},\ldots,x_n)=y_{\rm tail}.
\tag{8}
$$

The value $U$ may depend on the addition, always with $|U|\le1/n$. Every **negative** addition must have $U=0$. The tail including $z$ is otherwise unrestricted in the unit cube. For a positive atom at layer $k$, the $r_i$ are constant on $i\le n-k$. At a negative atom at layer $\ell$, $s_j$ can be nonzero only for $j\ge n+1-\ell$. Consequently

$$
        K(x,y)=0
        \quad\text{for opposite signs at layers }k,\ell
        \text{ with }k+\ell<n.
\tag{9}
$$

Indeed in (7) the only contributing differences then use two indices in the constant prefix. At a negative layer zero the kernel already vanishes.

## Constructing the signed additions

All steps operate on finite rational measures. At a stage with active index $j$ the signed moments of total degree through $t$ accumulated so far will be represented by a small auxiliary signed measure $\mu_k$ on $(z,y_{\rm tail})$. To evaluate the moments, extend each auxiliary atom by $x_i=a^{j-i}z$ for $i<j$. Thus this measure describes moments only. The actual population consists of the initial layer and the additions, which are left in place even when an auxiliary measure is replaced. We require

$$
 \|\mu_k\|_{\rm TV}\le C_t n a^{2k},\qquad
 \int z^2\,d|\mu_k|\le C_t a^{2k}.
\tag{10}
$$

Here total variation of a signed measure means the sum of absolute masses.

**One-variable representation.** Write $\delta=1/\lceil\sqrt n\rceil$. Suppose a signed functional on polynomials of degree at most $t$ has moments $m_0=m_1=0$, $|m_2|\le(1+1/n)Q$ and $|m_i|\le4Q/n$ for $3\le i\le t$. Represent it first by

$$
 \frac{m_2}{\delta^2}
   \left(\tfrac12\delta_\delta+\tfrac12\delta_{-\delta}-\delta_0\right),
$$

where a subscript denotes an atom. This matches degrees zero, one and two, and leaves errors at most $6Q/n$ at other degrees by $\delta^2\le1/n$. Correct all errors together by inversion of the Vandermonde matrix on any fixed $t+1$ distinct rational points of $[-1,1]$. The resulting total variation is at most $C_t n Q$ and the absolute second moment at most $(1+C_t/n)Q$. These upper bounds hold before any cancellation between summands.

Apply this representation initially to $z=\pm a$ with signed masses $1/2$ and $z=0$ with mass $-1$. It has $Q=a^2$ and represents layer zero with $j=n$. This starts (10).

At any $j\ge2$, for each auxiliary atom $(z,y_{\rm tail})$ of signed mass $w\ne0$, make two **actual** additions of form (8) using the same $z,y_{\rm tail}$ as follows.

- $U=-\operatorname{sgn}(w)z/n$ with positive mass $n|w|$.
- $U=0$ with signed mass $-w-n|w|$.

All requirements of (8) hold. Keeping the tail $(z,y_{\rm tail})$ fixed, the previous representative and the two additions give for the next coordinate $x_{j-1}$ the signed measure

$$
 w\delta_{az}+n|w|\delta_{-a\,\operatorname{sgn}(w)z/n}
             -(w+n|w|)\delta_0 .
\tag{11}
$$

Its zeroth and first moments vanish. Its absolute second moment is $(1+1/n)Q$ with $Q=a^2|w|z^2$. The moments of degree at least three have magnitude at most $2aQ\le4Q/n$. Apply the one-variable representation separately for each such tail. The replacement preserves all required moments, since any preceding coordinate $x_i$, $i<j-1$, equals $a^{j-1-i}x_{j-1}$ in (11). The tails are fixed throughout that replacement.

The absolute second moment is therefore multiplied at each step by at most $a^2(1+C_t/n)$. Since $(1+C_t/n)^n\le e^{C_t}$, this proves the second bound in (10) and the total variation bound follows at the same step by summation. At $j=1$ there is no prefix left. Add $-\mu_n$ as the final actual layer with $U=0$. All signed moments through order $t$, including the constant, now vanish.

Keep coincident atoms with different signs as distinct labeled types. The sum of absolute masses at layer $k\ge1$ is at most $C_t n^2 a^{2k}$. Since $a\le2/n$, the overall sum lies between two and an upper constant depending only on $t$. Normalize these absolute masses to probabilities, retaining each sign $\kappa$ as part of the type. In particular

$$
        \mathbb E\kappa\,F(x)=0
       \quad\text{for every polynomial of total degree at most }t.
\tag{12}
$$

## Gains of the real kernels

Sample types independently on the two axes. Consider

$$
 A=\frac{K(x,y)}{W}{\bf1}_{\kappa\ne\kappa'},\qquad
 B=\frac{K(x,y)}{W}{\bf1}_{\kappa=\kappa'} .
$$

Both are bounded in magnitude by one. Test $B$ using the first, all-positive initial atom alone on both sides, extending the sign test to the unit boxes. This gives

$$
                         D(B)\ge c_t a^{n+1}/n.
\tag{13}
$$

For an addition put $q(x)=|z|+1/n+a/(1-a)$ and put $q=1$ at the initial layer. For $k\ge1$ the initial segment $i<j$ of $r$ has maximum absolute entry at most $a^{-k}/n$. Its tail from $j$ has sum of absolute entries at most $a^{-k}(|z|+a/(1-a))$. For layer zero take the entire vector as initial segment and the tail empty. In all cases $\|r\|_\infty\le a^{-k}q(x)$, and the absolute tail sum has the same bound. By Cauchy–Schwarz in (10),

$$
 \mathbb E[q(x){\bf1}_{\text{layer }k}]
 \le C_t n\left(\int |z|\,d|\mu_k|+\frac{1}{n}\|\mu_k\|_{\rm TV}\right)
 \le C'_t n^{3/2} a^{2k}\quad(k\ge1).
\tag{14}
$$

The final bound also holds for $k=0$. When $k+\ell\ge n$, neither sum in (6) uses two initial segments at once. One index must be in a tail. By the tail sum and maximum estimates,

$$
             |K(x,y)|\le4 a^{n+1-k-\ell} q(x)q(y).
$$

Apply (9), (14) and independence of the axes. With $W\ge n$,

$$
 D(A)\le\mathbb E |A|
 \le C_t n^2 a^{n+1}
       \sum_{\substack{0\le k,\ell\le n\\k+\ell\ge n}} a^{k+\ell}
 \le C'_t n^3 a^{2n+1}.
\tag{15}
$$

## Making both optima rigid enough for an exact sign lift

Append one new type to each axis, of the same rational mass $\rho>0$ on each, reducing the other probabilities by the common factor $1-\rho$. Give every entry incident to a new type value $+1$ in both tables. Write the extended tables as $A',B'$. For $\rho<a^{2n+2}$ we retain (13) and (15) with different constants. Choose $\rho$ to ensure that every row response to every pure column sign assignment is nonzero, and likewise in the other direction, in both tables. There are only finitely many forbidden values, since each response is affine in $\rho$ and equals a sign at $\rho=1$.

For any fixed $0<\theta\le1$ rational we now construct a pair of sign matrices with the prescribed moments and exactly the gains $D(\theta A')$ and $D(\theta B')$. This also explains why the nonzero margins were required. The optima need not be unique in this stronger construction.

### A finite collection of regular masks

Choose a finite label distribution. A label consists of a term $(i,j)$ of (6) with probability equal to the absolute coefficient divided by $W$, and an independent fair bit $P$. Let $c_{ij}\in\{-1,1\}$ denote the coefficient sign. Make a deterministic labeling of a square array of order $h$ with these exact proportions on each row and column. Require the probability-normalized operator norm of each indicator array minus its own mean to be at most $\gamma>0$, as small as desired.

To see existence take a common denominator $q$ and fix a map from $\mathbb Z/q\mathbb Z$ to labels with the required multiplicities. Use row and column names $(v_0,v_1),(u_0,u_1)$, where the subscript zero denotes a scalar and the subscript one a vector of dimension $m$ over this cyclic group. Evaluate the map at $v_0+u_0+\langle v_1,u_1\rangle$. Exact proportions follow by averaging either scalar. Expand each indicator in characters of this expression. The nonconstant frequencies $j$ map between distinct orthogonal modes of the scalar coordinates. For the vector part, the normalized matrix with entries $\exp(2\pi \mathrm{i}j\langle v_1,u_1\rangle/q)$ has norm $(\gcd(j,q)/q)^{m/2}\le2^{-m/2}$, since the row Gram averages over equality of $j v_1$ with the other row's $j v_1$. All Fourier coefficients have magnitude at most one. Thus $h=q^{m+1}$ works for $m$ sufficiently large.

### Words at the selected coordinates

As in (3), a row carries its latent type, uniform $(v,a_0)\in[h]\times[L]$, and independent words. Here $a_0$ is a fine index unrelated to the scale $a$. Use one fixed-sum word of mean $x_i$ for **each** $(u,i)$, independently, writing its letter at $b_0$ as $z_i(u,b_0)$. A column type similarly uses uniform $(u,b_0)$ and letters $w_j(v,a_0)$ with conditional mean $y_j$. Take the same $L$ sufficiently divisible to realize all means. For the label $((i,j),P)$ at $(v,u)$ put

$$
                 T_e=c_{ij}\,z_i(u,b_0)\,w_j(v,a_0)
                              (e\kappa\kappa')^P.
\tag{16}
$$

Here $e=-1,+1$ correspond to $A,B$. For any pair involving a new type put $T_e=1$ instead. As before, each full fine row or column at fixed opposite type averages exactly to the prescribed mean kernel. For products of up to $t$ fine rows at fixed column indices, factors incident to new types can be dropped. An odd sum of the remaining $P$ bits is necessary for a difference. Conditional on an ordinary column, its dependence on the type is $\kappa'$ times a polynomial of total degree at most $t$ in $y$. This follows by canceling repeated letters within each block and applying the formula for $R_m$ earlier in this note, now across separate blocks $(v,j)$. Equation (12) kills the difference at every order. The same holds with the sides reversed.

The operator error around $A'$ or $B'$ is at most $2\sqrt{2/(hL)}+2(2n-1)\gamma$. Indeed after fixing $(v,a_0)$ and the row type in the argument of (4), there is just one selected row word for each $u$. The second term follows by summing the errors of the label masks at each pair of types. The new types add no error. Multiply by an independent regular sign block of mean $\theta$ and arbitrarily small operator error as in the preceding construction. Products still match by independence. We obtain arbitrarily small residuals with zero margins within all type pairs around the scaled mean kernels.

### Why an arbitrarily small residual suffices

Let $C=\theta A'$ or $\theta B'$, and let $f_0,g_0$ lie in the two finite unit boxes of type functions. Every optimum of $\langle f_0,Cg_0\rangle$ on these boxes is a vertex. Indeed, first optimize $f_0$ at a vertex while holding $g_0$ fixed. This forces $g_0$ to be pure by the nonzero margins. Then the original $f_0$ is pure by the same argument. Around each optimal vertex $(u,v)$,

$$
 D(C)-\langle f_0,Cg_0\rangle
 \ \ge\ c_0(\|f_0-u\|_1+\|g_0-v\|_1)
       -\|f_0-u\|_1\|g_0-v\|_1 ,
$$

where $c_0>0$ is the smallest absolute best response margin. These are probability norms. Since $1-z^2\le2|z-u|$ for $|z|\le1$, $u=\pm1$, compactness away from this finite family of vertices gives some $c_C>0$ such that globally

$$
 D(C)-\langle f_0,Cg_0\rangle
 \ge c_C\big(\mathbb E[1-f_0^2]+\mathbb E[1-g_0^2]\big).
$$

Take $f_0,g_0$ to be conditional expectations of signs. The two expectations on the right are exactly the within-type variances. Apply the zero-margin residual argument following (4), with operator norm less than $2c_C$ for both choices of $C$. The optima are therefore preserved exactly. All laws and all replications in the lift are finite and rational.

## Selecting the target

Given sufficiently small positive rational $b$ choose $n$ maximal with $b\le n^{-n-1}$. Then $n\asymp\log(1/b)/\log\log(1/b)$. Fix a sufficiently large constant $K_t$ and choose rational $a$ with

$$
  \frac{1}{2n}\le a\le\frac2n,\qquad
  K_t n b\le a^{n+1}\le 2K_t n b .
$$

This is possible for all sufficiently large $n$ using $b>(n+1)^{-n-2}$. By (13) after adding the anchors, $D(B')\ge2b$ if $K_t$ is sufficiently large in terms of $t$. The finite optimum is rational. Apply the lift with $\theta=2b/D(B')$. Double both sides by uniform orientations and pass to binary entries exactly as for (3). The gains are $b$ and

$$
 b\,D(A')/D(B')
 \le C_t b n^4 a^n
 \le C'_t b^2 n^6
$$

by (13), (15) and the choice of $a$. This proves (5).

## Synthetic check of the correction chain

The following code uses the same base, package lock and interpreter as the first checks. It checks the algebraic identities for small dimensions $n=2,3,4$ only, where the estimates for large $n$ are unnecessary. It enumerates all 154 moments on three signed populations of 27, 741 and 533 listed atoms, counting the constant for each population. All 879 opposite-sign pairs with $k+\ell<n$ gave exactly zero in (6). The finite checks use rational arithmetic and include all intermediate replacements. They do not check the large-$n$ constants or instantiate the sign lift.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache taskset -c 0,1 uv run --offline --locked python -W error -B - <<'PY'
from fractions import Fraction as Q
from math import prod, isqrt
from itertools import combinations_with_replacement as cwr

def run(n, t):
    a=Q(1,n)
    delta=Q(1,isqrt(n-1)+1)
    grid=tuple(Q(2*i-t,t) for i in range(t+1))
    def add(m,x,w):
        m[x]=m.get(x,0)+w
        if not m[x]:
            del m[x]
    def represent(m):
        out={}
        for x,w in m.items():
            q=w*x*x/(2*delta*delta)
            add(out,delta,q)
            add(out,-delta,q)
            add(out,Q(0),-2*q)
        rem=m.copy()
        for x,w in out.items():
            add(rem,x,-w)
        for i in grid:
            add(out,i,sum(w*prod((x-j)/(i-j) for j in grid if j!=i)
                          for x,w in rem.items()))
        for k in range(t+1):
            assert sum(w*x**k for x,w in m.items())==sum(w*x**k for x,w in out.items())
        return out
    init={a:Q(1,2),-a:Q(1,2),Q(0):Q(-1)}
    pop=[(0,tuple(z*a**j for j in reversed(range(n))),w) for z,w in init.items()]
    aux={(z,):w for z,w in represent(init).items()}
    for k in range(1,n):
        fresh={}
        for tail,w in aux.items():
            if not w:
                continue
            z=tail[0]
            u=-int(w>0)*z/n+int(w<0)*z/n
            p=n*abs(w)
            pop.append((k,tuple(u*a**j for j in reversed(range(1,n-k+1)))+tail,p))
            pop.append((k,(Q(0),)*(n-k)+tail,-w-p))
            m={}
            add(m,a*z,w)
            add(m,a*u,p)
            add(m,Q(0),-w-p)
            assert sum(m.values())==sum(x*r for x,r in m.items())==0
            for x,r in represent(m).items():
                add(fresh,(x,)+tail,r)
        aux=fresh
    pop.extend((n,x,-w) for x,w in aux.items())
    assert all(len(x)==n and all(abs(u)<=1 for u in x) for _,x,w in pop)
    laws=0
    for degree in range(t+1):
        for M in cwr(range(n),degree):
            assert sum(w*prod(x[i] for i in M) for _,x,w in pop)==0
            laws+=1
    pairs=0
    for k,x,w in pop:
        if w<=0:
            continue
        for l,y,v in pop:
            if v>=0 or k+l>=n:
                continue
            assert sum(x[i]*y[n-1-i] for i in range(n))==a*sum(x[i]*y[n-i] for i in range(1,n))
            pairs+=1
    print(n,t,len(pop),laws,pairs)
for n,t in ((2,6),(3,5),(4,4)):
    run(n,t)
PY
~~~
