# Review of the cubic logarithm and the simple-spectrum examples

25 December 2026, UTC+8 · Internal mathematical review of [the proof note](../intersections/higher-inequality.md), SHA-256 prefix 82a00cdc9bde · [Earlier factorization](../intersections/inequality.tex) · [Observation-order construction](binary.tex)

**Verdict.** I find the lower bound and both sharp examples sound for finite **real** kernels with probability normalization. State the real convention explicitly. Simplicity is required only for the positive singular values in the simple-spectrum application. The constructions leave many null directions. The example with both simple spectrum and binary entries is important because a generic perturbation of arbitrary matrix entries would destroy the two prescribed Grams.

There is a way to strengthen the headline result. The [higher-order construction](binary.tex) can attain the sharp envelope with simple positive spectrum **and** exact equality of all the specified histograms at the same time. The following sections give my additional deductions. These should receive a separate check if used. My audit of the original proofs and independent finite checks follow them.

## Simultaneous higher-order agreement and simple spectrum

Use the sign arrays $T_e$ just before adding anchors in [the binary realization](binary.tex). On either axis distinguish two types of coordinates. The public row name is $r=(i,b)$ and the public column name is $s=(j,c)$, in the notation of that file. All remaining variables are internal to these names. The public names are mathematical indices for the construction, without a change of the observation rule.

Two facts are crucial.

1. On each public block the sign kernel is a single product
$$
 T_e=e^{P_{ij}} u_{rs} v_{rs},\qquad
 u_{rs}=z(j,c)\kappa^{P_{ij}},\qquad
 v_{rs}=w(i,b)\sigma^{P_{ij}}.
$$
Here $u_{rs}$ is a sign on the row variables given $r$, and $v_{rs}$ a sign on the column variables given $s$.
2. For any list of up to $t$ fixed rows, even allowing repetitions, the mean product agrees between the two arrays **conditional on the column's public name**. Indeed the proof fixes $j,c$ before taking the word and atom expectations. The same holds after transposition conditional on $i,b$.

Keep the conditional laws of the internal variables. Allow the public row and column probabilities $p_r,q_s$ to vary slightly. Add an independent row vector of signs $\xi=(\xi_s)_s$ to each row, and similarly $\zeta=(\zeta_r)_r$ to each column. On each axis the vector is all ones with probability $1-\delta$, and with probability $\delta$ it is uniform on its sign cube. Use $\delta>0$ rational and multiply the entry by $\xi_s\zeta_r$ in both arrays. Use all vectors with their exact multiplicities, so the new lists are deterministic.

For a product over fixed rows, condition on $s$ and the column's extra vector. The multiplier is now constant for that product. Fact 2 applies to the remaining column variables. Integrate and repeat on the other side. Thus agreement through order $t$ persists for all these perturbations. Also the sign norm changes by arbitrarily little as the original public masses and $\delta=0$ are approached. To see continuity, keep all vector outcomes in the lists, including those with zero probability at $\delta=0$, and take the maximum of finitely many continuous functions of the masses.

### Removing all positive multiplicities

Let $N$ be the number of pairs $(r,s)$. Map the ordinary coordinate vector indexed by a pair to the row function $\mathbf1_r u_{rs}\xi_s$, where $\mathbf1_r$ restricts to this public name. Call this operator $F$. Similarly use $\mathbf1_s v_{rs}\zeta_r$ to define $G$. The new plus kernel is $FG^*$ and the minus kernel has a diagonal sign matrix inserted between the two factors.

The $N$ by $N$ product $(F^*F)(G^*G)$ has entries polynomial in $\delta,p,q$. This follows by taking expectations on a fixed list. Its nonzero eigenvalues are the nonzero squared singular values of $FG^*$, with multiplicities, by the rectangular product identity. At $\delta=1$ both factors are diagonal. Their entries are $p_r$ and $q_s$ respectively, since all $u_{rs},v_{rs}$ are signs and the added signs are independent and unbiased. Choose positive masses with all products $p_r q_s$ distinct, for example normalized successive powers of two on one side and of three on the other.

Consequently the product of determinant and characteristic-polynomial discriminant is a nonzero polynomial on the restricted affine mass spaces and the $\delta$ line. It cannot vanish throughout any relative open set. Choose rational positive masses arbitrarily close to the originals and $\delta>0$ arbitrarily small with both factors nonzero. Equivalently first choose nearby rational masses with distinct pair products, then omit the finitely many bad $\delta$ since $\delta=1$ works. This gives rank $N$ and simple positive singular values. The minus kernel has the same two Grams by the second moment case of Fact 2 with the new multipliers. There are no additional nonzero modes since both factorizations use only $N$ columns.

For a prescribed rational large-side gain, first take the regular array in [the binary realization](binary.tex) sufficiently large that the residual operator errors are as small as needed compared with **both** scales of the value bounds. Do the public perturbation next. The relevant sign values still satisfy the same upper and lower orders, after reducing the lower constant for the plus sign. This works also for the [variable-order construction](variable-construction.md), since all the perturbations can be made arbitrarily small for each finite $t,d$. The new names can be huge. No order-uniform size bound is claimed.

### Keeping simplicity through exact scaling

The old conditional margins need no longer hold after perturbation. Treat the **entire perturbed lists** as the base arrays for the remaining steps.

* Add one anchor row of rational mass $a$ with all entries $+1$ and rescale the old row masses by $1-a$. The column Gram becomes $(1-a)H+a\mathbf1\mathbf1^*$ where the last term uses the normalized constant function. For sufficiently small $a>0$, its old positive eigenvalues remain distinct and separated from zero by continuity, and at most one further eigenvalue can be positive by the rank-one update. Then add a column anchor of rational mass $c>0$ in the same way with $c$ sufficiently small given $a$, using the row Gram. The anchors preserve all moments through order $t$ because products involving anchors reduce to lower-order tests, and averages on the new atoms are equal. In the first choice of $a$, avoid every zero of any column's response to a pure row assignment, including the prospective anchor column. Each response is affine and nonzero at $a=1$. Similarly choose $c$ avoiding zero responses in the other direction. There are finitely many exclusions. The second choice has no effect on the first family of responses. Costs in the two optima are arbitrarily small. The resulting sign matrices $S_+,S_-$ have identical, simple positive singular values, say $s_i$, and rank at least two.
* Choose $d$ with sufficient slack for the plus optimum, as in the exact-target argument of [the binary realization](binary.tex). Thus $D(S_+)\ge 2b$ and $\theta=2b/D(S_+)\in(0,1]$ is rational. For $\theta=1$ no further array is needed. Otherwise take a single regular sign kernel $J$ of mean $\theta$. Use the [perturbed slice law](../intersections/higher-inequality.md#an-adjustable-distribution-over-fixed-size-slices) with even length $h$ arbitrarily large, $h(1+\theta)/2$ integral and between $2$ and $h-2$, one row per sign word with its stated probability and one column per position. Its constant singular value is $\theta$. Its residual squared singular values have the form $(1-\theta^2)/(h-1)+\tau\gamma_j$ with distinct nonzero slopes. Choose $h$ large then $\tau$ rational sufficiently small. The products $s_i^2\theta^2$ and $s_i^2((1-\theta^2)/(h-1)+\tau\gamma_j)$ have no unavoidable coincidences. Within the second list, different $i$ give different intercepts and for fixed $i$ the slopes are distinct. Between lists one expression is constant and the other has nonzero slope. Avoid finitely many $\tau$.
* Tensor each array with this same $J$. Observed moments multiply by common factors at each named list. Tensor product singular values are pairwise distinct on the positive spectrum by the preceding choice. The constant part on each base block is $\theta S_e$. For a fine sign assignment write $p,q$ for the conditional means on the base lists and $\gamma>0$ for the least absolute response to a pure opposing assignment under either $\theta S_e$. Decompose $q$ into a mixture of pure assignments. Against each, the row loss from the best response is at least $\gamma\int(1-|p|)$. Interchange sides as well. This gives
$$
 D(\theta S_e)-\langle p,\theta S_e q\rangle
 \ \ge\ \tfrac{\gamma}{2}\max(1-\|p\|_2^2,1-\|q\|_2^2).
$$
The residual contribution is at most $\|S_e\|\|J-\theta\|\sqrt{(1-\|p\|_2^2)(1-\|q\|_2^2)}$ by the block margins. Arrange $\|J-\theta\|<\gamma/2$. Both values are preserved exactly.
* Replicate rational masses and double orientations as in the original proof. The new constant singular value is $1/2$ and every old positive singular value halves. It was strictly below one because the tensor sign kernel has Hilbert–Schmidt norm one and rank at least two. Simplicity thus persists in the half-regular binary tables, with identical joint counts through order $t$ and exact larger gain $b$.

This enhancement uses the conditional product identities of the given construction. It does not prove that every pair with matching unconditioned histograms can be perturbed this way. It gives no common-optimizer or minimum-size assertion.

## A quantitative extension for imperfect summaries

The original proof gives more than the exact sign setting. For example, on **real** bounded kernels with both Grams equal it suffices to have $\|Ah\|_4\le C\|Bh\|_4$ for every column test $h$. Indeed $AA^*B=BA^*A$, and for row and column signs $f,g$,
$$
 \big|\langle f,AA^*B g\rangle\big|
 =|\langle A B^*f,Ag\rangle|
 \le C\|BB^*f\|_4\,\|Ag\|_{4/3}
 \le C\alpha^{7/4}.
$$
Use $BB^*=AA^*$, $|Ag|\le1$ and $\|Ag\|_1\le\alpha$. Then $\|MB\|_{\infty\to1}\le C\alpha^{3/4}$ suffices in (2). The exponent $3/4-1/5=11/20$ is strictly above $1/2$. Take a correspondingly smaller constant multiple of $\log(1/\alpha)$ for $m$. This requires no existence proof for an entrywise bounded backward step.

Here is a stronger perturbation result with a short proof. Write $b=D(B)>0$, $T=\log(e/b)$, $u=\max(\|AA^*-BB^*\|,\|A^*A-B^*B\|)$ in probability-normalized operator norm. Let $\zeta$ be the largest absolute difference of fourth mixed moments of fixed columns, averaged over rows, allowing repetitions. Assume $|A|,|B|\le1$.

**Perturbation claim.** For a sufficiently small absolute $\epsilon>0$, the assumptions
$$
             u\le\epsilon b^2/T^3,\qquad
             \zeta\le\epsilon b^2/T^6
$$
still imply $\alpha\gtrsim b^2T^3$. On half-regular binary inputs use centered signs. For instance, uniform additive errors $\rho$ in all corresponding normalized all-ones intersections through order four imply fourth-moment error at most $3^4\rho$ by expansion, and an entrywise error bound for each normalized Gram is also an operator bound. One needs the second-order information in both directions, fourth in only one. This claim does not cover arbitrary missingness.

**Proof.** Use $M,Z,Q,R$ exactly as in (2)–(3) of [the audited note](../intersections/higher-inequality.md). The proof of (3) uses $A$ alone. We need two additional scalar estimates on $z\in[0,1]$,
$$
             |Q(z)|\le1,\quad 0\le R(z)\le3m^3,\quad
                       zR(z)^2\le6m^3 .
$$
In fact with $w=(1+mz)^{-1}$ and $\sin^2\theta=1-w$,
$$
 H_m(1-w)=\frac{1+2\sum_{j=1}^m\cos(2j\theta)}{2m+1}.
$$
Hence $|H_m|\le1$ there. Use $|\sin(j\theta)|\le j|\sin\theta|$ to see $1-H_m(1-w)\le(2m(m+1)/3)(1-w)$. As $1-w\le mz$, the bound on $R$ follows, and $zR=1-Q\le2$.

We have $b^2\le\alpha+u$, thus $\alpha\ge b^2/2$ when $\epsilon\le1/2$. We may take $\alpha\le b$, since otherwise the desired conclusion holds already. Let $1\le m\le T$ be an integer. The hypotheses imply $u m^3\le\alpha$ for small enough $\epsilon$. The first term in the decomposition $B=Q(M)B+R(M)MB$ costs at most
$$
                  \|Q(M)B\|\le\sqrt\alpha\,m^{-3/2}+\sqrt u
$$
by $BB^*\preceq \alpha M+uI$ and the scalar bounds.

For arbitrary row and column signs $f,g$ put $x=R(M)f$, $h=B^*x$, $U=Ah$, $V=Ag$, $W=Bh$. Then $\|x\|_2\le 3m^3$ and
$$
 \|h\|_2^2\le \alpha\langle x,Mx\rangle +u\|x\|_2^2
                       \le 6\alpha m^3+9u m^6\lesssim\alpha m^3.
$$
Also $\|W\|_2\le\|AA^*x\|_2+u\|x\|_2\le2\alpha+3u m^3$ using $M R(M)=I-Q(M)$. Consequently $\|U\|_2^2\le\|W\|_2^2+u\|h\|_2^2\lesssim\alpha^2$.

The exact decomposition is
$$
 \langle x,AA^*B g\rangle
 =\langle U,V\rangle +\langle x,(AA^*-BB^*)B g\rangle
                         +\langle h,(B^*B-A^*A)g\rangle .
$$
After dividing by $\alpha$, the last two terms cost $O(u m^3/\sqrt\alpha)=O(\sqrt u\,m^{3/2})$, since $\|B\|\le\sqrt{\alpha+u}$. For the first term use Hölder's inequality with exponents $4,4,2$ applied to $|U|^{1/2}|UV|^{1/2}|V|^{1/2}$. Thus
$$
       |\langle U,V\rangle|\le\|U\|_2^{1/2}\|UV\|_2^{1/2}\|V\|_1^{1/2}
                                \lesssim\alpha\|UV\|_2^{1/2}.
$$
The fourth-moment assumption gives
$$
 \|UV\|_2^2\le\|W(Bg)\|_2^2+\zeta\|h\|_1^2\|g\|_1^2
$$
by expanding the four column tests. Split $W=AA^*x+(BB^*-AA^*)x$. The first summand has sup norm at most $\alpha\|x\|_\infty\le e^{Cm}\alpha^{4/5}$ by (3). Multiply it by $\|Bg\|_2\le\sqrt{\alpha+u}$. The second summand has $L^2$ norm at most $3u m^3$, and $\|Bg\|_\infty\le1$. It follows that
$$
 \|UV\|_2\lesssim e^{Cm}\alpha^{13/10}+u m^3+\sqrt{\zeta\alpha m^3}.
$$
Taking square roots and using the arithmetic–geometric mean bound
$$
 (\zeta\alpha)^{1/4}m^{3/4}
       \le\tfrac12(\sqrt\alpha\,m^{-3/2}+\sqrt\zeta\,m^3)
$$
gives
$$
 b\lesssim \sqrt\alpha\,m^{-3/2}+ e^{Cm}\alpha^{13/20}
                             +\sqrt u\,m^{3/2}+\sqrt\zeta\,m^3.
$$
Choose $m=\max(1,\lfloor cT\rfloor)$ with $c>0$ sufficiently small. Since $\alpha\le b$, the exponential term is absorbed in an absolute multiple of the first term. The two error terms cost at most an absolute constant times $\sqrt\epsilon b$, which proves the claim by decreasing $\epsilon$.

### An obstruction at the second power

When both summaries may err, the power of $b$ in a common tolerance cannot be decreased below two. Here is an elementary construction, leaving the optimal logarithms open. Fix a small positive rational $b$ and any fixed observation order $t\ge4$. Take two length-$n$ sign words of exact means zero and $b$, on cyclic indices. There are choices for arbitrarily large even $n$ clearing denominators such that every product of $j\le t$ distinct shifts, averaged over positions, is within $\eta$ of the $j$th power of the respective mean, for any chosen $\eta>0$.

Indeed first draw independent signs of the desired mean. Each product uses at most $t$ coordinates. Each shifted copy overlaps at most $t^2$ other copies. Color this dependency graph greedily with at most $t^2+1$ classes. In each class the terms are independent bounded signs. For a fixed product pattern an error of $\eta n$ in the sum forces some class to deviate by $\eta n/(t^2+1)$. The exponential moment bound gives probability at most $2(t^2+1)\exp(-\eta^2 n/(2(t^2+1)^2))$. Union over $O_t(n^t)$ patterns. The exact count has probability at least $1/(n+1)$ since the integer binomial mean is a mode, so both choices exist.

Make circulant signs $A_{ij}=a_{j-i}, B_{ij}=b_{j-i}$. For either word of mean $l$, its normalized Gram on constants has eigenvalue $l^2$. On the orthogonal complement its norm is at most $1/n+\eta$ by the entry bound on off-diagonal correlations and the diagonal contribution. This holds on both sides. For $2/n+2\eta<b^2$, $u=b^2$ and $D(B)=b$ exactly, since constants attain the operator norm. Yet $D(A)\le\sqrt{1/n+\eta}$ can be made arbitrarily small. Repeated shifts in fourth products cancel in pairs, so $\zeta\le b^2+2\eta$. Doubling orientations retains these operator errors for centered sign kernels, kills odd products, and gives half-regular binary tables. On either axis all histograms through fixed order $t$ have TV error $O_t(b^2)$ by the finite expansion in sign products. Thus a uniform $O_t(b^2)$ tolerance with an unrestricted constant need not imply any positive lower bound. This does not isolate a necessary tolerance for fourth moments when both Grams remain exact.

### Simple spectrum is fragile without a moment assumption

A separate distinction is that exact simplicity in both inputs cannot substitute for quantitative spectral separation when the two Grams are only approximately equal. **Even keeping one Gram exactly, matching all singular values, and making the other Gram arbitrarily close in entrywise, operator and trace norms does not suffice for (1) under simplicity alone.**

Start with any pair of sign matrices with both exact Grams equal. Repeat every column an even number of times, making the total $m$ as large as desired. Write $H$ for the common column Gram as a kernel, with diagonal one. Replace every row by a distribution over copies indexed by all subsets $J$ of the $m$ columns of size at most two, with the same positive rational distribution for every row of both matrices. In copy $J$ negate just its indicated entries. Each new sign objective differs from the original by at most $4/m$ by the averaged absolute perturbation. Between any two named rows, each row Gram entry changes by at most $8/m$. This bounds the discrepancy of the new row Grams by $16/m$ entrywise and in normalized operator norm. In trace norm it tends to zero too. Each individual matrix change from the replicated original has Hilbert–Schmidt norm at most $\sqrt{8/m}$, and the trace norm change in a Gram is at most twice that by the product bound for Hilbert–Schmidt operators.

The new column Grams agree exactly and equal $H\circ D$, where $D$ is the expected outer product of a sign word negated on $J$. The achievable $D$ have nonempty relative interior in the space of all real symmetric matrices with unit diagonal. For a fixed pair $i,j$ the signed combination of outcomes $\{i,j\}-\{i\}-\{j\}+\varnothing$ changes just the two transpose entries by four, with total mass unchanged. The determinant and characteristic discriminant of $H\circ D$ are nonzero together somewhere on that affine space. Indeed pair identical copies of every original column. Use distinct off-diagonal values $d_i\in(0,1/2)$ on those disjoint pairs and zero elsewhere. Then $H\circ D$ has eigenvalues $1\pm d_i$ all distinct and positive. This algebraic test point need not itself be attainable. By the nonzero polynomial argument a rational attainable choice has full rank and simple spectrum.

Replicate masses and double orientations. As before, the new constant singular value is distinct and the gains halve. Apply this procedure to the [two-Gram sharp family](../intersections/lift.tex) with $D(B)$ tending to zero, choosing $m$ large enough at every step to make both the two perturbations of values and the prescribed tolerances arbitrarily small. The resulting simple-spectrum family retains the single-log order for the smaller value. The construction does not give exact equality of the second Gram. It rules out dimension-free positive tolerances under the unquantified simplicity promise.

## Audit of the original proof

The following references to line ranges use the hash at the beginning of this report.

* **Lines 5–42.** The isometry $U$ acts only on the common range, and there it commutes with $AA^*$. Simplicity over the reals gives sign changes. In particular the conjugation by the inverse is straightforward in the real setting. Complex one-dimensional eigenspaces allow arbitrary phases, so the argument for $U^2=I$ needs the field convention. The argument using the fourth norm on the range is sound for signs, including the need for repeated indices in the mixed moments. The crucial estimate is $\|A C_-^* A\|_{\infty\to1}\le\alpha^2$ by composing the two $\infty\to1$ maps with the $1\to\infty$ map. The exact factor $8$ on transferring from centered sign norm to balanced binary gain is consistent with centering each test and dividing each by two.
* **Lines 44–69.** The composed Chebyshev polynomial has the indicated degree and coefficient growth. The quotient at $w=1$ is removable before applying the functional calculus. At $z=0$ the output coefficient is one. The proposed choice of $m$ makes the second term at most $\alpha^{7/10}$ up to an absolute factor. In particular the proof only needs asymptotically small $\alpha$, with a uniform adjustment elsewhere.
* **Lines 71–105.** The clipping proof partitions into three blocks with each clipped contribution bounded by one. The geometric identity in (4) follows by writing the log ratio of the two competing bounds as $a_i-h_j$. Within a grouped block it is important to take the largest original bin index, since the bins need not be consecutive. Summing backwards from it costs a constant via a geometric upper bound and the lower estimate at that last index. Groups may have negative labels.
* **Lines 106–156.** Distinct $\phi$ values put the two integer locations farther apart than the larger radius. The growth exponents add to $-1/2+1/20+2/5=-1/20$. Offsets use orthogonal input and output supports. In the dilation the perturbing off-diagonal operator has norm equal to the maximum of the two block norms. The inverse of identity plus a skew-adjoint matrix has norm at most one. In (8), $R_i^{-s/2}$ can be arbitrarily large, but its square times the row mass is at most $R_i^{1-s}e^{-i}$. Conversely $\sqrt r/d$ only involves $R_i$ to a positive power and clipping supplies the claimed $\alpha^{-1/5}$. In the last polynomial step one needs $P(1)$ and $G$ evaluated on $Z$, in that order, to convert to the desired endpoint norm without a dimension factor.
* **Lines 158–201.** The support computation for $KH$ cancels all entries on and above the diagonal except the last diagonal. Reflection-transposition fixes the two factors, so the support claim for $HK$ follows. The lower bandwidth and the use of normalized indicator coefficients are both essential for the entry bound. The common basis change isolates the two scaled copies of $K$. Its reduced column Gram is indeed an irreducible symmetric tridiagonal matrix with positive spectrum. Excluding finitely many coincidences between the copies is legitimate. The upper bound $O(w/d)$ on the second value follows after applying (1), while the lower $c w/d$ follows directly from the corner. This uniform two-sided order ensures there is no monotonicity requirement on the sequence when choosing the last index above a prescribed target.
* **Lines 203–239.** The optional mass perturbation really has only one shared zero row and one shared zero column to delete. The full-dimensional open box of rational factors avoids all the finite response hyperplanes. In the new orthonormal bases the saved matrices scale by $1/\sqrt{ST}$, and the sign objectives have the stated $O(w^2)$ additive ambiguity. This is smaller than the order $d w^2$ of the small objective as $d$ grows. For the slice perturbation, weights $2,4,\ldots$ give distinct positive path degrees when $h/2\ge4$. The zero diagonal and zero row sums preserve normalization and one-position means, and $1-2\rho_2+\rho_4$ is strictly positive on all cited slices. For clarity take $h\ge16$ together with $|L_{ij}|,|R_{ij}|\le3/4$ for the sign fields.
* **Lines 241 onward.** The cross products vanish separately. For the row Gram, fixing a pair of fine rows leaves the common mask overlap times $\sum_j q_j L_{ij}R_{i'j}$. For the column Gram, independent fields given the coarse row leave the common mask overlap times $\sum_i p_i L_{ij}R_{ij'}$. These vanish also for repeated public or private indices. The unused word coordinates are pulled back by an isometry and averaged by its adjoint, so they cannot multiply positive singular values. The singular lists are indeed pairwise disjoint after the slope and intercept exclusions. The proof uses the nonconstant mask residual slopes even when the coarse field kernel is constant. The exact-scaling argument handles arbitrary pure opposing labels before averaging to the boxes. The final doubling introduces exactly one new positive singular value and all the previous ones are then strictly smaller.

## Precedents and scope

[Kim and Kirkland, Proposition 3.1](https://arxiv.org/pdf/2304.07868#page=5) gives the orthogonal changes on repeated singular subspaces. [Their Proposition 3.6 and Remark 3.7](https://arxiv.org/pdf/2304.07868#page=6) address sign changes and the mixed orthogonality of sums and differences. [Nikiforov, Theorem 3](https://arxiv.org/pdf/0912.0336#page=3) relates a cut norm and a single matrix's top singular value. [Friedland, Lim and Zhang](https://arxiv.org/pdf/1711.10595#page=2) give the Grothendieck constant bound used here. I would avoid a priority claim for any of these ingredients.

The conjugation by an exponential weight is a Combes–Thomas argument. For instance [Chen and Ortner, Lemma 2.2](https://arxiv.org/pdf/1505.05541#page=10) conjugate a matrix by an exponential of distance and control the resolvent by perturbation. [Janas, Naboko and Silva, Theorem 3.1 and equations (3.7)–(3.10)](https://arxiv.org/pdf/1905.04688#page=8) already adapt a block-diagonal weight to local block sizes for Jacobi operators. Here the derivation of a distance from a pair of Grothendieck densities, the total length charged to flattened intervals, the endpoint norms for a growing polynomial of the resolvent, and the resulting sharp comparison of cut values appear to be the substantive combination. The targeted search on Gram mates, cut norms, cospectral graphons and weighted resolvents did not find this comparison. It cannot establish priority.

## Reproducible independent checks

I used CPython 3.12.16 and NumPy 2.5.5 in the locked root project, lock SHA-256 prefix fbc425c3b208. The exact programs below are included in this report. They use synthetic inputs only, without training or a sample split. Fixed seeds 41027 and 5027 determine the small rational matrices and the last test's proposed integer weights. Rounded decimal output is for display. Comparisons are rational or integer and check their own certificates.

* **Filter and perturbation.** Across 20 weighted pairs of size $3\times4$ and four choices of $m$, the code computes $Q,R$ by finite trigonometric recurrences, with $[1-\cos(2j\theta)]/[1-\cos(2\theta)]$ given by the second recurrence. It checks 80 operator identities and 400 positive semidefinite inequalities by rational elimination, 640 adjoint decompositions, and 10,240 mixed fourth-moment tests.
* **Perturbed coarse example.** For $d=5,6,7$ it builds $H$ from the entry formula, takes $\epsilon=w^2/3$, removes the common zeros, changes both families of masses and checks every response to a pure opponent up to reversal. This covers 267,264 nonzero responses. The Krylov spans of the weighted column Grams have dimensions $8,10,12$, respectively, starting at the first positive power. One zero eigenvalue is forced by the two-copy rank calculation. The respective ordered pairs of sign values, rounded, are $(0.00019523857,0.00033445811)$, $(0.000064780339,0.00012909133)$ and $(0.00001999407,0.000043338644)$.
* **Direct mask arrays.** To build both full lifted matrices in memory I use a smaller slice variant with $h=4$. The coarse means $L,R$ have single nonzero diagonal entries $1/2$ in opposite corners. Coarse row weights are proportional to $(2,3)$ and column weights to $(3,4)$. The slice perturbation matrix has three off-diagonal parameters $1,2,-3$ and zero row sums. Each field block perturbs a mean-zero entry. This differs from the general construction's use of $h\ge8$ and a path. Both full arrays have $10{,}368$ weighted rows and $128$ columns. The code checks exact conditional means, both cross products and both Grams. In particular it computes the squared Frobenius norm of $F\operatorname{diag}(q)G^\top$ as a trace over the smaller axis. The field before masking has rank at most $1+2(4-1)=7$, so the sum of both masked fields has rank at most 56. The direct Gram has Krylov rank 56 past the zeroth power, certifying simple positive spectrum. This test does not assert that such a small slice preserves the two coarse values exactly.
* **Simultaneous simplicity.** I apply the public-name perturbation to the [102 by 102 example](../intersections/higher-constructions.md#a-small-example-preserving-every-four-way-and-five-way-count) using the five anchor types and one special type as public names. An orientation is included as an internal coordinate. I check all 2,766 conditional product tests on one axis through order five, including 148 with an active sign reversal. The other side has identical conditional laws. At mask mixing probability $1/1000$ and the integer public weights below, the 36 by 36 product of the two field Grams has full Krylov rank. It is a product of two positive definite matrices and is similar to a positive symmetric matrix. Binary orientation gives one additional simple constant mode. Each binary optimum changes by at most the sum of the two public TV distances plus $2/1000$, by coupling the public draws and the mask contamination events, with the factor of two in the sign objective canceled by the binary conversion. The resulting gain gap is at least $2306556011/245967972250>0.00937$. The test covers the initial simultaneous perturbation, without anchors for exact scaling.
* **Fragility under sparse flips.** The final test repeats the columns of $2I-\mathbf1\mathbf1^\top$ on three indices and its cyclic row permutation. At $m=12,24,48,96$ the four perturbed column Grams agree across the two inputs, have full Krylov ranks $m$ and maximal row Gram discrepancies $16/m$. The discrepancy comes from flipping a symmetric difference of at most four positions, all of the same sign of the difference. This tests the perturbation argument. The asymptotic objective gap uses the earlier sharp family.

For Krylov tests, the vectors $H v,H^2v,\ldots$ lie in the span of one fixed vector per distinct nonzero eigenvalue for a diagonalizable $H$. Thus a rank certificate reaching the upper bound on total rank proves simplicity. Integer modular rank is a lower bound on rational rank, by nonvanishing of a minor. The modular computations use modulus 1000003 and check the required pivots. Weighted Gram matrices act in probability coordinates and are similar to symmetric matrices. Run from the repository root.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 0,1 uv run --locked --offline python -B -W error - <<'PY'
# filter
import numpy as np
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from random import Random

def inv(A):
    X = np.column_stack((A, np.eye(len(A),dtype=np.int64))).astype(object)
    for j in range(len(A)):
        assert X[j,j] > 0
        X[j] *= Q(1,X[j,j])
        for i in range(len(A)):
            if i!=j:
                X[i] -= X[i,j]*X[j]
    return X[:,len(A):]

def psd(M):
    A = M.copy()
    assert np.array_equal(A,A.T)
    while len(A):
        u = A[0,0]
        assert u>=0
        if not u:
            assert not A[0].any()
            A=A[1:,1:]
        else:
            A=A[1:,1:]-np.outer(A[1:,0],A[0,1:])/u

def draw(r,c):
    return np.array([[Q(rng.randrange(-12,13),12) for _ in range(c)] for _ in range(r)],dtype=object)

rng=Random(41027)
n=signals=0
I=np.diag([Q(1)]*3)
for rep in range(20):
    A=draw(3,4)
    B=A if rep%3==0 else draw(3,4)
    p=np.array([Q(1,2),Q(1,3),Q(1,6)])
    q=np.array([Q(1,4),Q(1,3),Q(1,6),Q(1,4)])
    P=np.diag(p)
    AT,BT=A.T*p,B.T*p
    alpha=max((q*abs(AT@f)).sum() for f in product((-1,1),repeat=3))
    fourth=lambda C,J: p@C[:,J].prod(1)
    err=max(abs(fourth(A,J)-fourth(B,J))
            for J in combinations_with_replacement(range(4),4))
    T,S=A*q,B*q
    M=(T@AT)/alpha
    psd(P@M)
    psd(P@(I-M))
    for m in (1,2,5,11):
        Z=inv(I+m*M)
        assert np.array_equal(Z@(I+m*M),I)
        # Sinusoidal Dirichlet-kernel representation of the Chebyshev ratio.
        c0,c1=I,2*Z-I
        H=I.copy()
        for _ in range(m):
            H=H+2*c1
            c0,c1=c1,2*(2*Z-I)@c1-c0
        H=H/(2*m+1)
        # R=m Z ( 1 + Z (1-H)/(1-Z) ). Compute (1-H)/(1-Z)
        # by summing the second-kind recurrence for sin(j theta)/sin theta squared.
        L=np.zeros_like(Z)
        v0,v1=np.zeros_like(I),I
        for j in range(1,m+1):
            L=L+v1
            v0,v1=v1,2*(2*Z-I)@v1-v0+2*I
        R=m*Z@(I+Q(4,2*m+1)*(Z@L))
        W=Z@H
        assert np.array_equal(W+M@R,I)
        for E in (I-W@W,Q(1,m**3)*I-M@W@W,3*m**3*I-R,6*m**3*I-M@R@R,R):
            psd(P@E)
        n+=1
        # Full adjoint and moment relations for every test sign, including unequal Grams.
        Erow=T@AT-S@BT
        Ecol=BT@S-AT@T
        for s in product((-1,1),repeat=3):
            x=R@s
            h=BT@x
            assert p@(T@h)**4 <= p@(S@h)**4 + err*(q@abs(h))**4
            for g in product((-1,1),repeat=4):
                extra = p@((T@h)*(T@g))**2-p@((S@h)*(S@g))**2
                assert extra <= err*(q@abs(h))**2
            residual=x@P@Erow@S + (h*q)@Ecol
            assert np.array_equal(x@P@T@AT@S,(T@h)@P@T+residual)
            signals+=1
print("exact weighted operators",n,signals)

# coarse
import numpy as np
from fractions import Fraction as Q
from itertools import product
from math import isqrt,lcm

def rank_nonzero(H):
    # Independent exact Krylov certificate, no square roots or reductions.
    n=len(H)
    D=lcm(*(v.denominator for v in H.flat))
    K=np.array([[int(D*v) for v in row] for row in H],dtype=object)
    v=np.array([i*i*i+2 for i in range(n)],dtype=object)
    piv={}
    for _ in range(n):
        v=K@v
        z=v.copy()
        for j in range(n):
            if z[j]:
                if j not in piv:
                    piv[j]=z*Q(1,z[j])
                    break
                z=z-z[j]*piv[j]
        else:
            break
    return len(piv)

def gain(C,S):
    D=lcm(*(x.denominator for x in C.flat))
    B=np.array([[int(x*D) for x in row] for row in C],dtype=object)
    V=B@S
    assert np.all(V!=0)
    return Q(max(sum(abs(row)) for row in V.T),D)

for d in (5,6,7):
    k=isqrt(4*d-1)+1
    u,v=Q(2*k,k*k+1),Q(k*k-1,k*k+1)
    H=np.zeros((d,d),dtype=object)
    K=H.copy()
    for i,j in product(range(d),repeat=2):
        if j>=i:
            H[i,j]=(1 if not i else u)*(1 if j==d-1 else u)*v**(j-i)
        if i==j+1:
            H[i,j]=-v
            K[i,j]=u if j in (0,d-2) else 1
        if i==j and i not in (0,d-1):
            K[i,j]=-v
    assert np.array_equal(H@H.T,np.eye(d))
    Z=np.zeros_like(K)
    A=np.block([[H@K,Z],[Z,K@H]])
    B=np.block([[Z,H@K@H],[K,Z]])
    I=np.array([i for i in range(2*d) if i!=d])
    J=np.array([j for j in range(2*d) if j!=d-1])
    assert not A[d,:].any() and not B[d,:].any()
    assert not A[:,d-1].any() and not B[:,d-1].any()
    M=2*((4**d-1)//3)
    w=Q(2**(d-1),M)
    eps=w*w/3
    n=len(I)
    x=np.array([1+(i+1)*w*w/(2*d+1) for i in range(n)])
    y=np.array([1+(j+1)**2*w*w/(4*d*d+1) for j in range(n)])
    p=np.array([Q(4**(d-1-int(i)%d),M) for i in I])*x*x
    q=np.array([Q(4**(int(j)%d),M) for j in J])*y*y
    p,q=p/p.sum(),q/q.sum()
    scale=np.array([[Q(2)**(int(i)%d-int(j)%d)/32 for j in J] for i in I])/np.outer(x,y)
    X=(A+eps*B)[np.ix_(I,J)]*scale
    Y=(B+eps*A)[np.ix_(I,J)]*scale
    assert max(abs(X+Y).flat)<=Q(3,4) and max(abs(X-Y).flat)<=Q(3,4)
    assert np.array_equal((X*q)@X.T,(Y*q)@Y.T)
    assert np.array_equal((X.T*p)@X,(Y.T*p)@Y)
    assert not ((X+Y)*q@(X-Y).T).any()
    assert not ((X+Y).T*p@(X-Y)).any()
    H=(X.T*p)@(X*q)
    assert rank_nonzero(H)==n-1
    S=np.array([(1,)+s for s in product((-1,1),repeat=n-1)],dtype=object).T
    val=[]
    for T in (X,Y):
        C=T*np.outer(p,q)
        d1,d2=gain(C,S),gain(C.T,S)
        assert d1==d2
        val.append(d1)
    assert val[1]>val[0]>0
    print("coarse",d,n-1,4*S.size,*[format(float(z),".8g") for z in val])

# mask
import numpy as np
from itertools import product,combinations
from math import prod,isqrt
from functools import cache

@cache
def slice4(mean2,j):
    # mean2 = twice the mean. Perturb by j/101.
    forbits = list(product((-1,1),repeat=4))
    D = ((0,1,2,-3),(1,0,-3,2),(2,-3,0,1),(-3,2,1,0))
    words = []
    for z in forbits:
        if sum(z) == 2*mean2:
            w = 101+j*sum(D[a][b]*z[a]*z[b] for a,b in combinations(range(4),2))
            assert w>0
            words.append((np.array(z,dtype=np.int8),w))
    assert sum(w for z,w in words) == 101*len(words)
    assert np.all(sum((2*z.astype(np.int64)-mean2)*w for z,w in words)==0)
    return words

J,X,Y,Z = np.array(list(product(range(2),range(4),range(4),range(4)))).T
q = 3+J
rowsF, rowsG, weights = [],[],[]
for i,pi in enumerate((2,3)):
    cols = (slice4(i==0, i),slice4(0,2*(1-i)),slice4(0,3*i),slice4(i==1,4*(1-i)),slice4(0,5))
    for selection in product(*cols):
        z = np.array([word for word,w in selection])
        m = (1+z[4,Z])//2
        rowsF.append(m*z[J,X])
        rowsG.append((1-m)*z[2+J,Y])
        weights.append(pi*prod(w for word,w in selection))
F,G,p = map(lambda x: np.array(x,dtype=np.int64),(rowsF,rowsG,weights))
assert F.shape == G.shape == (10368,128)
assert p.sum() == 5184*5*101**5
assert 4*p.sum()<2**63
U,V = F+G,F-G
assert (np.abs(U)==1).all() and (np.abs(V)==1).all()
# Exact conditional means, for every named row/column, before orientation.
for i,j in product(range(2),repeat=2):
    I = np.arange(len(p))//5184==i
    for S,sgn in ((U,1),(V,-1)):
        W = S[I][:,J==j]
        target4 = int(i==j==0)+sgn*int(i==j==1)
        assert np.all(4*W.sum(1)==target4*W.shape[1])
        assert np.all(4*(p[I]@W)==target4*p[I].sum())
# Verify the two cross kernels vanish using exact integers.
assert not (F.T@(p[:,None]*G)).any()
squared = ((F.T@F)*(G.T@G)*q[:,None]*q[None,:]).sum()
assert squared == 0 and F.shape[0]**2*F.shape[1]**2*16 < 2**63
H = (U.T@(p[:,None]*U))*q
assert np.array_equal(H,(V.T@(p[:,None]*V))*q)
# Lower-bound the count of distinct nonzero eigenvalues by a Krylov rank.
def rank_at_prime(A,P):
    assert all(P%a for a in range(2,isqrt(P)+1))
    A = A%P
    v = np.arange(2,len(A)+2,dtype=np.int64)**4 % P
    piv = {}
    for _ in range(len(A)):
        v = A@v % P
        z = v.copy()
        for j in range(len(z)):
            if z[j]:
                if j not in piv:
                    piv[j] = z*pow(int(z[j]),-1,P)%P
                    break
                z = (z-z[j]*piv[j])%P
        else:
            break
    return len(piv)
r=rank_at_prime(H,1000003)
print("direct mask",F.shape,int(p.sum()),int(q.sum()),r)
assert r==56

# public
from fractions import Fraction as Q
from itertools import product,combinations_with_replacement
from math import prod

p=[7001,7002,7003,7004,7005,16000]
q=[7006,7007,7008,7009,7010,16011]
b0=[7,7,7,7,7,16]
def tv(a,b):
    return sum(abs(Q(x,sum(a))-Q(y,sum(b))) for x,y in zip(a,b))/2

# Binary gains after orientation change by at most err each.
err=tv(p,b0)+tv(q,b0)+Q(2,1000)
assert 2*err < Q(4,289)
print("remaining gap",Q(4,289)-2*err)

private=[[(e,)*6 for e in (-1,1)] for _ in range(5)]
private.append([tuple(e*u for u in z+(prod(z),))
                for z in product((-1,1),repeat=5) if sum(z)>0 for e in (-1,1)])
def moment(r,J):
    return Q(sum(prod(x[i] for i in J) for x in private[r]),len(private[r]))

tests=active=0
for r in range(6):
    for t in range(1,6):
        for J in combinations_with_replacement(range(6),t):
            tests+=1
            if r==5 and J.count(5)%2:
                active+=1
                assert moment(r,J)==0
assert moment(5,range(6))==1
print("conditional product tests",tests,active)

edges=list(product(range(6),repeat=2))
def Fmat(mass):
    return [[0 if r!=t else mass[r]*int(moment(r,(s,u)))*(1000 if s==u else 999)
             for t,u in edges] for r,s in edges]
F=Fmat(p)
G0=Fmat(q)
swap=lambda i:i%6*6+i//6
G=[[G0[swap(i)][swap(j)] for j in range(36)] for i in range(36)]
B=[[sum(x*y for x,y in zip(row,col)) for col in zip(*G)] for row in F]
# Distinct eigenvalues certified by full Krylov rank and positive definiteness.
# Each block is positive definite since the independent-vector part adds I/1000.
P=1000003
v=list(range(1,37))
piv={}
for _ in edges:
    v=[sum(x*y for x,y in zip(row,v))%P for row in B]
    z=v.copy()
    for i in range(36):
        if not z[i]:
            continue
        if i not in piv:
            piv[i]=[a*pow(z[i],-1,P)%P for a in z]
            break
        z=[(a-z[i]*b)%P for a,b in zip(z,piv[i])]
assert len(piv)==36
print("simple spectrum",len(piv))

# unstable
import numpy as np
from itertools import combinations
from random import Random
from math import isqrt
from fractions import Fraction as Q

rng=Random(5027)
P=1000003
assert all(P%j for j in range(2,isqrt(P)+1))
for m in (12,24,48,96):
    A=np.repeat(2*np.eye(3,dtype=np.int64)-1,m//3,axis=1)
    B=np.roll(A,1,axis=0)
    assert np.array_equal(A@A.T,B@B.T) and np.array_equal(A.T@A,B.T@B)
    flips=np.array([[-1 if i in J else 1 for i in range(m)]
                    for s in range(3) for J in combinations(range(m),s)],dtype=np.int64)
    weights=np.array([1+rng.randrange(997) for _ in flips],dtype=np.int64)
    def lifted(T):
        return (T[:,None,:]*flips[None,:,:]).reshape((-1,m))
    X,Y=lifted(A),lifted(B)
    p=np.tile(weights,3)
    H=X.T@(X*p[:,None])
    assert np.array_equal(H,Y.T@(Y*p[:,None]))
    assert np.array_equal(H,(A.T@A)*(flips.T@(flips*weights[:,None])))
    # Entry error of distinct-row correlations, choose changed coordinate set
    # where pointwise products differ. The largest mass comes from <=4 such flips.
    mxdiff=0
    for i,j in combinations(range(3),2):
        z=A[i]*A[j]-B[i]*B[j]
        assert z.sum()==0
        mxdiff=max(mxdiff,2*sum(sorted(z)[-4:]),-2*sum(sorted(z)[:4]))
    assert mxdiff<=16
    # G = normalized Gram. Scalar normalization does not affect simplicity.
    piv={}
    v=np.arange(1,m+1,dtype=np.int64)**2
    for _ in range(m):
        v=(H%P)@v%P
        u=v.copy()
        for j in range(m):
            if u[j]:
                if j not in piv:
                    piv[j]=u*pow(int(u[j]),-1,P)%P
                    break
                u=(u-u[j]*piv[j])%P
    assert len(piv)==m
    print("sparse flips",m,len(X),str(Q(int(mxdiff),m)),len(piv))
PY
~~~
