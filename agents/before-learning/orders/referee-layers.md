# Signed layers and binary realization

25 December 2026, UTC+8 · Independent internal mathematical review · [Fixed-order construction](layers.tex), SHA-256 prefix ffdb1d7d71fb · [Binary realization](binary.tex), cad041ba367e · [Variable order](variable-construction.md), 181a1bd50625

**Verdict.** I accept the three constructions as stated. The numerical order, exact rational target, uniformity in the length of the chain, and the separate uniform-in-$t$ example all survive review. This is a check of the upper examples. The [comparison inequality](../intersections/higher-inequality.md) is a separate ingredient. It is needed to call the examples sharp for each fixed $t\ge4$. For $t=2,3$ these examples give weaker separations than the [two-Gram construction](../intersections/lift.tex). The constants in the fixed-order proof need not be uniform in $t$. The uniform example does not settle the optimal dependence when both $t$ and $b$ vary.

I obtained a further conclusion for **fixed** $t$. The same $O_t(b^2\log^3(e/b))$ gain on the smaller table is attainable with **the same unique maximizing split up to reversal**, even when $\Delta$ of the larger table is prescribed to be exactly a sufficiently small positive rational $b$. The argument below uses two-sided anchors whose incident means are cubic polynomials of the old coordinates. It requires a different choice of the layer parameters. This is a new derivation for independent review. The side lengths in this extension can be bounded by a polynomial in the denominator of the requested gain at fixed order. I also give an optional argument that makes the required residual norm explicit in the unmodified construction.

## Checks of the original proofs

### Hidden moments

For the sparse grid, monomial coefficient extraction by setting variables outside the support to zero is exact. Each selected grid point has at most $t$ nonzero coordinates and the interpolation coefficients depend only on at most $t$ exponents in $[0,t]$. The operator bound is on the sum of absolute weights. The number of possible supports does not multiply the bound after charging each coefficient to its own moment.

A subtlety is that $z v^\gamma$ is not initially centered for even $|\gamma|$. The statements in the fixed-order proof use the two invariants in exactly the right parity. The constant part and the coefficient of $z$ in the first list have tail degrees even and odd respectively. The constant part of the second list already carries an exterior $z$ and has odd tail degree. Each survivor has an actual $z^2$ factor. Thus the pointwise sum after absolute values is bounded by $2z^2\sum_{h=0}^{t-2}\|x\|_1^h$. At the last step the first list alone suffices. Reflecting the entire atom at the end preserves even total degrees and sets every odd total degree to zero, including those with a single nonzero coordinate. The distinguished atom still has positive probability bounded below for fixed $t$.

At the transition every earlier point has next coordinate $az$, and each new point has next coordinate $au$. The positive signed mass $|h_w|/\tau_k$ adds exactly $a^2\tau_k|h_w|$ to the absolute second moment. The other point at that tail has zero head, even if its signed mass happens to be positive. This is why multiplication by $1+C_t\tau_k$ is sufficient. Replacing this factor by a constant bigger than one at every step would invalidate the rate. Before normalization the total absolute mass is at least two. The finite upper bound follows from $\sum k^2 a^{2k}<\infty$. All denominators can be cleared after the construction.

In the bilinear expression the nonzero differences from a layer $k$ occur only for $j\le k+1$. At $k+\ell=d-1$ this includes the last coordinate of the other head, which is still valid. At $k+\ell=d$ a tail may already contribute. The double sum on that side of the boundary costs $O_t(d^3 a^{2d})$ by a geometric tail. For $x^0$ all the differences vanish except $x^0_d=a$ multiplying $x_1^0=a^d$.

### Binary construction and optimization

For the cyclic array the two first-coordinate frequency spaces for different modes are orthogonal. In the other coordinates the normalized row Gram of mode $k$ is the kernel of the relation $kx=kx'$ in the cyclic group. Its norm is its constant normalized row sum. This gives the asserted decay even for composite moduli. The number of modes is immaterial. One may reduce the label count from $2^{d+1}$ to $2^{1+\lceil\log_2 d\rceil}$. Use a uniform row of a Walsh matrix on $2^{\lceil\log_2 d\rceil}$ coordinates restricted to $d$ columns, together with a separate fair bit. The proof only needs $\mathbb E\epsilon\epsilon^\top=I$ and independence of the bit. This saves names at this step, without an efficient final table length claim.

For a product on fixed rows, grouping all occurrences of the same name before canceling repeated letters is essential. Given the column name and index, all factors $z(j,c)$ are fixed. The remaining column word within a block is sampled without replacement. The polynomial in the manuscript is valid for any number of distinct surviving letters $l\le J$. Their number is bounded by $J$ even if $t>J$. The degree across blocks is at most the number of row factors. The same argument works on fixed columns. These mixed moments give the joint two-valued histograms by expanding indicators. One further property follows. Products using an arbitrary choice of plus and minus arrays in different positions have the same expectation after globally swapping plus and minus. In particular the two mixed Grams are symmetric. Symmetry of the mixed Grams alone would be weaker than the required high-order observations.

For the $(z-f)wD$ term, after fixing the row atom, $i,b$, the conditional expectation $u(j,c)$ is independent of the entire random row word. Its mean square on the uniform pair $(j,c)$ is at most one by conditional Jensen. The centered word covariance on the concatenated vector has largest ordinary eigenvalue at most two. The factor $(hJ)^{-2}$ in the output variance thus yields $2/(hJ)$ as claimed. The same check applies after transposing $f(w-g)D$. Exact conditional margins mean that at **each** fine row the average on **each** opposite atom equals the prescribed entry, with the reversed assertion at each fine column. These are the two identities needed when both test functions are centered within atoms.

The anchor perturbation may be chosen explicitly. Take one integer $Q>0$ clearing the denominators of all weighted coefficients of the two old kernels, on both axes, and of the probability masses themselves. Increase $Q$ by integer multiplication so $\rho=1/(2Q+1)$ is below the required threshold. For any pure signs on the other side, each signed response on the enlarged table is then $(2u\pm1)/(2Q+1)$ with $u$ integral, including the responses at the new types. Thus all absolute responses in $H_e$ are at least $m=\theta\rho$.

There is a short direct proof of the strict-margin bound. Fix $p,q$ in the two unit boxes. Write $q$ as the mean of random pure signs $Q'$. For each $Q'$,
$$
 D(H)-\langle p,H Q'\rangle
 \ \ge\ \mathbb E_i\big[ |(H Q')_i|-p_i (H Q')_i\big]
 \ \ge\ m\mathbb E_i(1-|p_i|).
$$
Average and repeat with the sides exchanged. Combining the two bounds gives
$$
 D(H)-\langle p,Hq\rangle
 \ \ge\ \frac m4(2-\|p\|_2^2-\|q\|_2^2).
$$
It suffices to take the final residual norm strictly below $m/2$. For the tensor product with a regular sign array $J'$ of mean $\theta$, the residual norm is at most the sum of the old norm and $\|J'-\theta\|$, by expanding the tensor product around one factor at a time. Both can be made arbitrarily small after fixing all coarse parameters. The gain is exactly half the sign optimum after orientation doubling, since the half-differences between the two copies attain every pure sign.

### Uniformity in the order

In [the variable-order proof](variable-construction.md), equation (2) uses only two derivative orders. The Lagrange weights at the exterior zero alternate because it is strictly below the smallest node. Their absolute sum at the proposed extrema is at most $\cosh 2<5$. Rational perturbations can be arbitrarily small for each fixed $t$, and the same bound of five works for all $t$. The odd and even quotients recover the first and second derivatives, including the factor two for the second derivative. Their weighted variation costs are at most $10t$ and $30t^2$. The corrected midpoint weights remain positive because every old node carries initial mass at least $1/(2(t+1)N)$ and the correction at the selected nodes is $O_t(N^{-2})$. The constants depending on $t$ here affect only the size of a positive quadrature of fixed total mass.

Before each update the old head has $|z|\le a/t$, including the first update, and both invariants now hold at **all** indicated degrees by starting the chain with the reflected pair. Subtracting the degree-zero and degree-one Taylor terms in the first correction and the degree-zero term before the exterior $z$ in the second is exact after summing. The predicted new tail $w=(qz+(r/2)s,v)$ has
$$
 F(w)\le (1+2a)F(v)(1+t|s|).
$$
Together with the quadrature masses this verifies (8). The new slack stays at least $r/3$ since the head costs at most $a\lambda/(1-a)\le r/6$. In the next energy, $r^{-2}$ accounts for this loss, and $\lambda=\tau_k r/t$ offsets the cost $t/r$ of the first derivative. The old contribution does not generate an additional constant per step since $F((z,v))\le F(v)$. Summing masses and multiplying energy factors therefore cost absolute constants.

With the scaled coordinates of (11), the head is constant and the tail $\ell_1$ sum is at most $a^{-k} F_k/t$. The variation bound follows by separating a terminally zero constant head and a vector supported on the tail, charging at most once the head height and twice the tail sum. The corresponding infinity bound on the other side gives (11) for every pair, including either empty head. The geometric factor in (12) is $a^{d+1}$ times $\sum_{k+\ell\ge d} O(d^2)a^{k+\ell}$, hence $O(d^3 a^{2d+1})$. The selected $d$ satisfies $a^{d+1}\asymp t^2 b$. The larger gain is exactly $b$, and the smaller one is $O(t^2 b^2\log^3(e/(t^2b)))$ with an absolute constant. No size bound or guarantee that the best splits coincide is needed for this argument.

## A common unique optimum at the sharp fixed-order scale

**Additional claim.** Given an integer $t\ge2$ and a sufficiently small positive rational $b$ depending on $t$, one can produce two finite square half-regular binary tables with all joint histograms through order $t$ identical on both axes and
$$
 \Delta(Y)=b,\qquad
 \Delta(X)\le C_t b^2 \log^3(e/b).
$$
The sets of maximizing splits coincide and consist of exactly one pair of sign vectors and its simultaneous reversal. When $t\ge4$ this is the same order as the [comparison inequality](../intersections/higher-inequality.md). The constants in this additional construction may depend on $t$.

The argument is to align the signs of all pairs of layers with $k+\ell<d$. The rest can have either sign, but their total row-by-row effect can be dominated by small entries linking to one extra type on each side. Giving those links arbitrary values risks revealing the table. We make their means polynomials of bounded degree so that mixed observations are preserved.

### 1. Small changes to the layers

Use $a=1/4$, $d\ge2$ and moments through degree $T=3t$. For $0\le i\le d$ define symmetric scales and one-sided weights by
$$
 r_i=\min\{(i+1)^2,(d+1-i)^2,d\},\qquad
 W_i=\min\{(i+1)^2,d\}a^{2i}.
$$
Run [the signed layers](layers.tex) with $\tau_k=1/(4r_k)$ and with the interpolation grid on the support of each selected monomial chosen inside $[1/2,1]$. For clarity, the **tail** of a new atom always starts with a value of magnitude at least $1/2$. Indeed every moment with a nonzero correction has a power of the new first coordinate in the tail. In the sparse interpolation proof, keep only the supports of such monomials. The head formula and the final reflection are unchanged. The mass estimates become
$$
 \Pr(k)=p_k\le C_T r_k a^{2k}\quad(0\le k\le d),
 \qquad \Pr(x^0,\kappa=+,k=0)\ge c_T.
$$
This follows from the same energy recursion since
$\sum_k 1/r_k\le\sum_k ((k+1)^{-2}+(d+1-k)^{-2}+1/d)$
is bounded uniformly in $d$. Every new atom on layer $k\ge1$ with nonzero head has $|u|=1/(4r_k)$. At layer zero the nonzero atoms have $|u|=1$.

Here is an alternative interpolation with the same bounds, used in the checks below. Start with both $x^0$ and $-x^0$ of positive weight $1/2$ each, and weight $-1$ at zero. Use both moment invariants at all degrees through $T$ and $T-1$ respectively, as in (5) of the variable-order proof. At step $k$ consider the tail dimension $k$. For degree $l=T$ or $T-1$, use all indices $\beta\in\mathbb Z_{\ge0}^{k+1}$ of sum $l$. Take
$$
 y_\beta=(1/2,0,\ldots,0)+(\beta_1,\ldots,\beta_k)/(2l),
\quad
 L_\beta(w)=\prod_{i=0}^k
     \binom{2l w_i-l\mathbf1_{\{i=1\}}}{\beta_i},
\quad w_0=1-\sum_{i=1}^k w_i.
$$
At $w=y_{\beta'}$ the upper entries are precisely $\beta'$, so these cardinal polynomials interpolate the full space by counting dimensions. All points have first coordinate at least $1/2$ and $\ell_1$ norm at most one. Set
$$
 b_\beta=-\int L_\beta(z,v)\,d\nu\quad(l=T),
 \qquad
 h_\beta=-\int z L_\beta(z,v)\,d\nu\quad(l=T-1)
$$
and use the union of both grids. The proof of the energy bound still applies. For an elementary verification, on every earlier atom we have $\|(z,v)\|_1\le4/3$. As polynomials of $z$ with $v$ fixed, the upper entries in the binomial factors have absolute coefficient sums $B_i$ with $\sum_i B_i\le C l$ by the bound on $\|v\|_1$. The absolute coefficient sum of each $L_\beta$ is at most $\prod_i \binom{B_i+\beta_i-1}{\beta_i}$ by bounding falling factors by rising factors. Summing in $\beta$ gives at most $\binom{\sum_i B_i+l-1}{l}\le C_0^l$ by expansion of $(1-s)^{-\sum_i B_i}$. After removing the first two powers of $z$ for the $b$ list and the constant term for the $h$ list by the invariants, the same $C_T z^2$ bound holds for the surviving integrands in sum. This proves the required layer properties also by this alternative.

### 2. A cubic polynomial recognizing the head sign

For an atom $x$ on layer $k$, let $i=d-k$ be its head length. Introduce the differences $D_j=x_j-a x_{j+1}$ for $1\le j\le d$ with $x_{d+1}=0$. Define
$$
 G(x)=a^{2d}+\sum_{j=1}^d W_j D_j^2,\qquad
 H(x)=x_1\sum_{j=1}^d r_j a^{-j} W_j D_j^2,\qquad
 B(x)=G(x)+8192 H(x).
$$
These definitions use the coordinates alone. In particular the polynomial $B$ has total degree at most three. There is an absolute constant $C$ such that
$$
 |B(x)|\le C W_i,\qquad
 |B(x)|\ge W_i/256\ \ (x\ne0),\qquad
 \operatorname{sgn} B(x)=
 \begin{cases}
 \operatorname{sgn} x_1,&x_1\ne0,\\
 +1,&x_1=0 .
 \end{cases}                                                    \tag{A}
$$

Here are the estimates. All $D_j$ with $j<i$ vanish. For every integer $n\ge0$ with $i+n\le d$,
$$
 W_{i+n}\le(n+1)^2 a^{2n}W_i,\qquad
 r_{i+n}\le(n+1)^2 r_i .
$$
Also $r_i a^{-i}|x_1|\le1$ by the head formula, including $i=0$ by $r_0=1$. Thus
$$
 G(x)\le W_i[1+(1+a)^2\sum_{n\ge0}(n+1)^2a^{2n}]<4W_i,
 \quad
 |H(x)|\le W_i (1+a)^2\sum_{n\ge0}(n+1)^4a^n.
$$
For $0<i<d$ we have $|D_i|=a|u-x_{i+1}|\ge1/16$ because $|u|\le1/4$. At $i=d$ the nonzero initial points have $|D_d|=a$. At $i=0$ one has $|D_1|\ge1/2-a=1/4$ and $W_1\ge1/8=W_0/8$. Thus $G(x)\ge W_i/256$ for all nonzero points. If $x_1\ne0$ and $i\ge1$, $r_i a^{-i}|x_1|\ge1/4$ by the chosen head sizes and $r_i=r_k$. The term $j=i$ gives $|H(x)|\ge W_i/1024$. If $i=0$ the term $j=1$ gives this as well since $|x_1|\ge1/2$. Every nonzero term has the sign of $x_1$. This proves (A).

Take a fixed absolute integer $C_1$ large enough that $\beta(x)=B(x)/C_1$ has magnitude at most one throughout the construction. All $W_i\le1$. Define
$$
 s(x)=\operatorname{sgn}\beta(x),\qquad g=\mathbb E|\beta(x)|.
$$
The values are rational, $g>0$, and
$$
        g\lesssim_t\sum_{k=0}^d r_k a^{2k}W_{d-k}
                   \lesssim d^3 a^{2d}.                          \tag{B}
$$

### 3. Enforcing a common optimizer

Take the original ordinary kernels $C_e$ defined in [the layer construction](layers.tex) with $L=2(T+2)$. For $k+\ell<d$ the telescoping calculation is exact. Writing $u,u'$ for the two head parameters gives
$$
       K(x,y)=a^{d+1-k-\ell} u u'.
$$
Indeed $a^{-(d+1-j)}y_j=a^{-\ell}u'$ is constant throughout the possibly nonzero differences of the scaled $x$ vector, and the sum of those differences telescopes to $a^{-k}u$. Thus $C_e(x,y)s(x)s(y)\ge0$ on all these pairs by (A). Also $C_-$ is zero there.

For layer $k$ of $x$, the potential adverse row sum is at most
$$
 q_e(x)=\mathbb E_y |C_e(x,y)|\mathbf1_{\{k+\ell\ge d\}}
 \le C_t\sum_{\ell\ge i} r_\ell a^{2\ell}
 \le C'_t W_i,\qquad i=d-k.
$$
The last step uses the same geometric comparison as above. Also $q_e(0)=0$. By (A) choose a fixed rational $0<\gamma_t\le1$ with $\gamma_t q_e(x)\le|\beta(x)|/2$ on both sides for both kernels, independently of $d$.

Add an anchor of mass $1/2$ on each axis. The previous law, conditional on an ordinary point, stays the same. The new kernels are
$$
         J_e=\begin{pmatrix}
             \gamma_t C_e(x,y)&\beta(x)\\
             \beta(y)&g
             \end{pmatrix},
$$
where the anchor is last in both coordinates. Orient ordinary rows by $s(x)$ and ordinary columns by $s(y)$, keeping the anchors positive. In these coordinates all anchor entries are strictly positive. For any pure sign pair let $D_{xy}$ indicate that the signs disagree, using $*$ for an anchor. The elementary path bound
$$
          D_{xy}\le D_{x*}+D_{**}+D_{*y}
$$
holds by comparing along the three anchor edges. After discarding a common factor $1/4$ from the block weights, the adverse contribution to the loss from leaving the constant signs, divided by two, is at most
$$
 \tfrac12\mathbb E_x|\beta(x)|D_{x*}
  +\tfrac12 gD_{**}
  +\tfrac12\mathbb E_y|\beta(y)|D_{*y}.
$$
The anchor strips contribute exactly twice that displayed expression in the favorable direction. Thus any disagreement involving an anchor costs a strictly positive amount. Agreement on every anchor edge forces the two sign vectors to be simultaneous constants. In the original coordinates both $J_e$ have the same unique optimizing pair up to reversal.

It follows from (B) and the bound on $q_e$ that $D(J_-)=O_t(d^3a^{2d})$. The old distinguished point still yields $D(J_+)\ge c_t a^{d+1}$ by an indicator test, and the upper bound $O_t(a^{d+1})$ follows from the original argument and (B).

### 4. Exact binary implementation of the modified anchors

In [the binary realization](binary.tex), multiply the ordinary row means $f_{ij}(x)$ by $\gamma_t$ and leave $g_{ij}(y)$ unchanged. Give anchors independent uniform names and indices on their respective axes as well. For every ordinary row give it additional independent fixed-sum word blocks indexed by anchor column names, with mean $\beta(x)$. For every ordinary column use the analogous independent blocks of mean $\beta(y)$ indexed by anchor row names. Use a common multiple for $J$ clearing all four sorts of positive fractions. Each ordinary-to-anchor entry is the letter from the appropriate extra block at the opposite fine index. The anchor-to-anchor block is a common regular sign array of mean $g$ on fresh coordinates.

The conditional means are then exact on every block, as before, and the residual norm can be made arbitrarily small on all blocks. For an ordinary-to-anchor block only the centered-word covariance estimate is needed. For a product of $j\le t$ named rows averaged on ordinary columns, the only comparison that can differ has an odd sum of the $P$ bits of the ordinary-to-ordinary factors. Its remaining dependence on the column atom is $\sigma$ times a polynomial in $y$ of degree at most $j_o+3j_a\le3t$, where $j_o,j_a$ count the ordinary and anchor rows respectively. The independent word families ensure this degree estimate even if some names agree. The signed moments through $3t$ kill the difference. On anchor columns the two arrays are identical. The reversed statement holds by the same reasoning since both mixed strip means use the same cubic. This explains the use of $T=3t$.

Choose $d$ largest with $c_t a^{d+1}\ge2b$ and multiply by the same independent regular sign mask of mean $\theta=2b/D(J_+)$. Purity of every maximizing box pair follows because any product of pure supports attaining the maximum must lie in the two simultaneous sign pairs. For an explicit loss bound, let $\zeta>0$ be the minimum gap to a nonmaximizing pure sign pair for the scaled kernel. With independent random pure signs of means $p,q$, orient using the common maximizing pair. If the signs disagree at a pair of atoms drawn independently with their specified probabilities, the sign pair is nonmaximizing. Its probability of disagreement averaged over the atom pair is $(1-\bar p\bar q)/2$, where the bars denote the oriented, probability-weighted means. This is at least $(2-\|p\|_2^2-\|q\|_2^2)/4$. The strict-margin inequality thus holds with constant $\zeta/4$. Choose residual norm strictly less than $\zeta/2$ for both kernels. Any optimal fine pair must be constant on each atom since nonzero within-atom variance then incurs a strict loss. The orientation doubling and replication preserve that uniqueness. Hence the larger binary gain is exactly $b$ and the smaller is $O_t(b^2\log^3(e/b))$, as claimed.

## A polynomial bound on the side lengths for fixed order

A second extension to the common-optimum result is possible. If $t$ is fixed and $b=p/q$ in lowest terms, we can take both side lengths at most $q^{O_t(1)}$. In particular along $b=2^{-s}$ this is polynomial in $1/b$. For arbitrary rationals the denominator matters, since the gain of any given split has denominator dividing the number of cells. No efficient algorithm for finding these small tables is claimed.

**Controlling rational masses.** Use the simplex interpolation variant with $T=3t$ and keep the marker polynomials unchanged. The total number of listed atoms before replication is $O_T((d+1)^{T+1})$ by summing the grid sizes $\binom{k+l}l$ over steps. Every atom coordinate has a common denominator $Q_x=\exp(O_T(d))$. For example $4^{d+1}\operatorname{lcm}(1,\ldots,d)2T(T-1)$ is sufficient. The bound on the least common multiple follows by dyadic doubling, since the one through $2n$ divides the one through $n$ times $\binom{2n}n$. Indeed every new prime power contributes at least one to the corresponding prime valuation of that binomial coefficient, and at most one power for each prime is new at a doubling step.

The exact signed weights from the recursion need not use this small a denominator. Round each unnormalized weight towards zero to a multiple of $1/M$ with $M=16^{3d}$. Denote the new signed list by $\nu'$ and drop any resulting zeros. Keep a **final correction on layer $d$**. To every grid point $y_\beta$ in the simplex interpolation at $k=d,l=T$ assign the additional signed weight
$
                      -\int L_\beta(x)\,d\nu'(x).
$
This cancels all moments through degree $T$ exactly. The old unrounded signed list gave zero against each $L_\beta$. By the absolute coefficient bound for the cardinal polynomials, or by the same argument evaluated directly on $\|x\|_1\le4/3$, $\sup_x\sum_\beta|L_\beta(x)|\le C_T$ on those atoms. The total absolute weight added is at most $C_T(d+1)^{T+1}/M=O_T(a^{2d})$. All these points have first coordinate at least $1/2$. Layer $d$ has empty head and $r_d=1$, so all layer, marker and cancellation properties survive. The initial nonzero masses and the negative mass at zero were already multiples of $1/M$. In particular normalization remains bounded above and below. The extra weights use common denominator dividing $M Q_x^T T!$, since $\prod_i\beta_i!$ divides $T!$. Hence probabilities after normalization also have common denominator $\exp(O_T(d))$.

The marker, the scaled ordinary kernels and all required means now have common denominators $\exp(O_T(d))$ by their explicit fixed-degree formulas, choosing the fixed constants rational. This also holds for $g$, the coarse objectives before the final scaling and the values of all pure coarse sign pairs before that scaling. Here $d=O_t(\log q)$ since $b\ge1/q$. Therefore $\theta=2b/D(J_+)$ has denominator $q^{O_t(1)}$, and a nonzero gap after scaling is at least $q^{-O_t(1)}$. It suffices to demand a residual norm smaller than an inverse polynomial in $q$.

**Regular arrays of polynomial size.** For $Q\ge2$ labels and tolerance $0<\delta<1$, use a circulant array whose defining word has length $h$ divisible by $Q$ and contains every label exactly $h/Q$ times. There exists such a word with
$
        h\le (C Q/\delta)^4
$
for which every function of the labels of magnitude at most one has residual norm at most $\delta$. In fact permute a word of these counts uniformly. For any one label the indicator is uniform on its slice. This law equals that of independent Bernoulli indicators with parameter $1/Q$ conditioned to have exactly $h/Q$ ones. The conditioning probability is at least $1/(h+1)$ because the integer binomial mean is a mode. At a nonconstant Fourier character, the real and imaginary parts of the unconditioned normalized sum have mean zero and the bounded independent sum inequality gives
$
 \Pr\{|\widehat{\mathbf1_{\text{label}}}|\ge\delta/Q\}
             \le 4(h+1)\exp(-c h\delta^2/Q^2)
$
after conditioning. Union bound over at most $hQ$ tests and take a sufficiently large multiple of $Q$ of order $(Q/\delta)^4$. The operator norm of a centered circulant in probability normalization is the maximum magnitude of the nonconstant normalized Fourier coefficients, by applying it to characters. Summing the indicator bounds proves the statement for all label functions simultaneously. This is the [regular sign block argument](../intersections/lift.tex) applied to a balanced list of labels. It supplies the array for the sign vector and bit, and a regular sign array for either scalar mean $g,\theta$ by taking the alphabet to clear the corresponding positive fraction. Thus all these arrays can have polynomial side lengths. The common word length $J$ can be chosen polynomial as well, clearing the required positive fractions and making the covariance errors smaller than the designated tolerance.

**Compressing the words without altering the tests.** The independent uniform permutations for the ordinary and extra word blocks can otherwise cost far more than polynomial size. Use [Kuperberg, Lovett and Peled, Theorem 1.6](https://arxiv.org/pdf/1302.4295#page=8) on permutations of $J\ge t$ letters. They give a finite set of $N\le (C J)^{Ct}$ permutations such that uniform choice has uniform images at any $t$ distinct positions. Apply each permutation to a fixed word of the required count. Then every $t$ or fewer letters have exactly the original marginal law. To select the permutations in the $2h$ blocks, take a uniform word from an [orthogonal array of alphabet size $N$, length $2h$ and strength $t$, by their Theorem 1.1](https://arxiv.org/pdf/1302.4295#page=4), increasing $h$ if necessary to have $2h\ge t$. This costs at most $(2C hN/t)^{Ct}$ equiprobable choices. Each coordinate chooses one of the permutations, with independence on every set of at most $t$ blocks. This is all that is used in the degree-$t$ product checks, even though the resulting **latent polynomial** may have degree up to $3t$. The residual estimate uses only first and second moments of the word letters. Each realized block has its stipulated exact count. Thus conditional margins and all previous conclusions persist.

All auxiliary choices now come from a fixed number of uniform lists of polynomial length, including the lists realizing the atom weights and the fresh tensor mask. Use the same block-selection family for every ordinary atom and name, changing just the underlying fixed words. Unused indices on anchor atoms can be padded by uniform duplicates. Taking a common multiple by a product and then doubling for orientations keep the claimed polynomial bound. This is a derivation of a size bound for these particular tables, using published existence results for the two auxiliary designs.

## Independent finite checks

These programs were run from the repository root with CPython 3.12.16, root lock file SHA-256 prefix fbc425c3b208 and the source as printed here. They use exact integer and rational arithmetic, fixed synthetic inputs, no external data, no training and no random draws. They check finite parts of the argument. The large final tables are not materialized.

### Layers and common split

I used the simplex interpolation alternative above. All moment equalities through $3t$ were checked at each nonempty stage, with the additional first-order constraints except at the last stage. All constructed atoms were checked against (A) and all ordered pairs against the sign assertion for $k+\ell<d$. The last column counts pairs with genuinely adverse signs among the remaining pairs. Those are the charges the anchor strips must cover. The last two rows repeat the first two with the extra rounding and correction, including divisibility checks for every resulting coordinate and mass, and another check of all final moments.

| $d$ | $t$ | Listed atoms | Moment tests | Ordered pairs | $k+\ell<d$ | Adverse pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 128 | 116 | 16,384 | 231 | 2,053 |
| 3 | 2 | 152 | 146 | 23,104 | 874 | 4,890 |
| 3 | 4 | 700 | 649 | 490,000 | 3,052 | 70,486 |
| 4 | 2 | 392 | 412 | 153,664 | 4,334 | 36,097 |
| 2 | 4, rounded | 216 | 207 | 46,656 | 231 | 3,109 |
| 3 | 2, rounded | 234 | 230 | 54,756 | 874 | 7,418 |

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 0,1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import prod, lcm

def indices(k,t):
    if k==0:
        yield (t,)
    else:
        for i in range(t+1):
            for row in indices(k-1,t-i):
                yield (i,)+row

def stencil(w,t):
    z=[1-sum(w),*w]
    r=[2*t*x-t*(j==1) for j,x in enumerate(z)]
    assert sum(r)==t
    L=[]
    for x in r:
        terms=[F(1)]
        for u in range(t):
            terms.append(terms[-1]*(x-u)/(u+1))
        L.append(terms)
    return [prod(L[j][k] for j,k in enumerate(beta)) for beta in indices(len(w),t)]

def grid(k,t):
    return [tuple(F(b+t*(j==0),2*t) for j,b in enumerate(beta[1:]))
            for beta in indices(k,t)]

def trial(d,t,rounded):
    a=F(1,4)
    T=3*t
    r=lambda k:min((k+1)**2,(d-k+1)**2,d)
    W=lambda i:min((i+1)**2,d)*a**(2*i)
    X=tuple(a**i for i in range(d,0,-1))
    rows=[(X,F(1,2),0),(tuple(-x for x in X),F(1,2),0),((F(0),)*d,F(-1),0)]
    checked=0
    for k in range(1,d+1):
        j=d-k
        tau=F(1,4*r(k))
        e=sum(abs(m)*x[j]**2 for x,m,_ in rows)
        add=[]
        htot=0
        for which in [0,1] if j else [0]:
            G=grid(k,T-which)
            w=[F(0)]*len(G)
            for x,m,_ in rows:
                m*=x[j]**which
                for i,L in enumerate(stencil(x[j:],T-which)):
                    w[i]-=m*L
            for y,c in zip(G,w):
                if not c: continue
                assert sum(y)<=1 and y[0]>=F(1,2)
                add.append(((F(0),)*j+y,c if not which else -abs(c)/tau,k))
                if which:
                    htot+=abs(c)
                    head=tuple((1 if c>0 else -1)*tau*a**l for l in range(j,0,-1))
                    add.append((head+y,abs(c)/tau,k))
        rows+=add
        if j:
            assert sum(abs(m)*x[j-1]**2 for x,m,_ in rows)==a*a*(e+tau*htot)
        for u in range(T+1):
            for I in combinations_with_replacement(range(j,d),u):
                vals=[(m*prod(x[i] for i in I),x) for x,m,_ in rows]
                assert sum(m for m,x in vals)==0
                checked+=1
                if j and u<T:
                    assert sum(m*x[j-1] for m,x in vals)==0
                    checked+=1
    if rounded:
        M=16**(3*d)
        small=[(x,F(int(m*M),M),k) for x,m,k in rows if int(m*M)]
        G=grid(d,T)
        w=[F(0)]*len(G)
        for x,m,k in small:
            for i,L in enumerate(stencil(x,T)):
                w[i]-=m*L
        rows=small+[(x,m,d) for x,m in zip(G,w) if m]
        Qx=4**(d+1)*lcm(*range(1,d+1))*2*T*(T-1)
        Qw=M*Qx**T*prod(range(1,T+1))
        assert all((Qw*m).denominator==1 for _,m,k in rows)
        assert all((v*Qx).denominator==1 for x,m,k in rows for v in x)
        for u in range(T+1):
            for I in combinations_with_replacement(range(d),u):
                assert sum(m*prod(x[i] for i in I) for x,m,k in rows)==0
                checked+=1
    def field(x,k):
        D=[v-a*u for v,u in zip(x,x[1:]+(F(0),))]
        g=sum(W(i)*v*v for i,v in enumerate(D,1))+a**(2*d)
        z=x[0]*sum(W(i)*r(i)*a**(-i)*v*v for i,v in enumerate(D,1))
        H=g+8192*z
        i=d-k
        assert g<=4*W(i) and abs(z)<=1000*W(i)
        assert H!=0 and (H>0)==(x[0]>=0)
        if any(x): assert abs(H)>=W(i)/256
        return H
    fields=[field(x,k) for x,_,k in rows]
    def integer(v):
        q=lcm(*(x.denominator for x in v))
        return [int(x*q) for x in v]
    xs=[integer(x) for x,m,k in rows]
    ys=[integer(tuple(x[i]-a*v for i,v in enumerate(x[1:]+(F(0),)))[::-1])
        for x,m,k in rows]
    good=bad=0
    for i,(_,m,k) in enumerate(rows):
        for j,(_,n,l) in enumerate(rows):
            g=sum(u*v for u,v in zip(xs[i],ys[j]))
            if k+l<d:
                assert g==0 or (m>0 and n>0 and g*fields[i]*fields[j]>0)
                good+=1
            elif g*fields[i]*fields[j]<0: bad+=1
    print('rounded,d,t,rows,moments,pairs,short,adverse',rounded,d,t,len(rows),checked,len(rows)**2,good,bad)
for d,t in [(2,4),(3,2),(3,4),(4,2)]:
    trial(d,t,False)
    if (d,t) in ((2,4),(3,2)): trial(d,t,True)
PY
~~~

### Word products and role collisions

For an independent test of the lift I used a different moment law. The two coordinates are independent centered binomial variables of orders ten and two respectively, with the second one multiplied by four. The hidden sign is their parity before scaling. The degree-eleven identities follow by direct summation. Here $\epsilon=(1,\pm1)$, $P$ is an independent bit and the four labels come from the cyclic construction with $q=4,r=1$. The mean of the extra word is $(1+x_1(x_2/4)^2)/10$, so cubic dependence is exercised.

Every one of the $2^{20}$ sign words of length twenty was counted by its total and the products of its first zero to four entries. Exchangeability gives the same results on any distinct positions. Repeated positions cancel in pairs, preserving the selector parity. A list of factors for the remaining positions is specified by a multiset of blocks. Each block has one of four ordinary labels or the anchor role, and a positive number of letters. For a fixed opposite name there are four occurrences of each ordinary label and separate blocks for the additional words. Thus the program covers all patterns through order four, including collisions. It verified 220 signed moment cancellations across both axes and 2,178 conditional means. For each of the sixteen sign maps on the four cyclic labels, it also checked the regular-array norm bound by exact positive semidefiniteness of the gap after squaring. The factor 2,048 is half the square of $4\cdot16$ from centering and probability normalization.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 0,1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as F
from itertools import product
from math import comb, prod

# q=4,r=1. Verify the regular-label estimate for every sign map by exact
# positive semidefiniteness after squaring and subtracting from (1/2) I.
def psd(A):
    while A:
        d=A[0][0]
        assert d>=0
        if d==0:
            assert not any(A[0])
            A=[r[1:] for r in A[1:]]
        else:
            A=[[x-r[0]*s/d for x,s in zip(r[1:],A[0][1:])] for r in A[1:]]
names=list(product(range(4),repeat=2))
P=[[(a+b+x*y)%4 for b,y in names] for a,x in names]
assert P==[list(x) for x in zip(*P)]
assert all(r.count(i)==4 for r in P for i in range(4))
for signs in product((-1,1),repeat=4):
    T=[[4*signs[u]-sum(signs) for u in row] for row in P]
    G=[[F((2048 if i==j else 0)-sum(x*y for x,y in zip(r,s)))
        for j,s in enumerate(T)] for i,r in enumerate(T)]
    psd(G)
print('regular maps',16)

# Count products directly on all length-20 words, grouped by exact means.
J=20
mom=[[0]*5 for _ in range(J+1)]
for word in range(1<<J):
    q=mom[word.bit_count()]
    z=1
    for i in range(5):
        q[i]+=z
        z*=1 if word&(1<<i) else -1
for h,row in enumerate(mom):
    assert row[0]==comb(J,h)
    assert F(row[1],row[0])==F(h-10,10)
    assert F(row[2],row[0])==(J*F(h-10,10)**2-1)/(J-1)

# Signed law. Positive probabilities proportional to the absolute masses.
atoms=[(v,4*u,(-1)**((u+v)%2)*comb(2,1+u)*comb(10,5+v))
       for u in range(-1,2) for v in range(-5,6)]
assert sum(abs(w) for _,_,w in atoms)==4096
assert all(sum(w*x**i*y**(k-i) for x,y,w in atoms)==0
           for k in range(12) for i in range(k+1))

# For both sides take epsilon=(1,+/-1), P=floor(label/2); tag 4 is
# the extra word. Its mean uses a cubic function of the two coordinates.
def count(item,lab,side):
    x,y,_=item
    if lab==4: return 10+1+x*(y//4)**2
    if side: x,y=y,x-y//4
    return 10+x+(-1)**lab*y
def parts(m,start=0):
    if not m: yield ()
    for code in range(start,20):
        lab,l=divmod(code,4)
        if l+1<=m:
            for row in parts(m-1-l,code):
                yield ((lab,l+1),)+row
N=0
for side in range(2):
    L={(lab,l):[F(mom[count(p,lab,side)][l],mom[count(p,lab,side)][0])
                for p in atoms] for lab in range(5) for l in range(1,5)}
    for n in range(1,5):
        for row in parts(n):
            if sum(l for lab,l in row if lab in (2,3))%2:
                assert sum(w*prod(L[b][i] for b in row)
                           for i,(x,y,w) in enumerate(atoms))==0
                N+=1
print('mixed signed moments',N)

# Test the coarse means after averaging over the regular array labels.
for p,q,e in product(atoms,atoms,(-1,1)):
    x,y,w=p
    u,v,z=q
    value=sum((count(p,i,0)-10)*(count(q,i,1)-10)*
              (1 if i<2 or e*w*z>0 else -1) for i in range(4))
    assert value==(4*(x*v+y*u-y*v//4) if e*w*z>0 else 0)
print('conditional means',len(atoms)**2*2)
PY
~~~
