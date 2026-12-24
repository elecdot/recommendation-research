# One table and several independent readings of an item tag

25 December 2026 · Working proof for review · [Single-tag review, (B) and (C)](../matched/referee-tags2.md) · Original authorization in the [research brief](../README.md).

Suppose a tag attached to an item is resampled $T$ times independently from a probability vector $p_i$ on $r+1$ symbols. Only the last chosen item receives these tags. They are jointly recorded with the entire report string, without being used by the policy. Distinct report positions use different items. Hold the number $m\ge2$ of report values fixed and the horizon equal to $m$. The two policies must exactly match untagged reports on all fixed tables. Compare the total variation of the augmented data to the last identity TV **on the same table**, taking an infimum over tables and policies with positive denominator.

Thus $n\ge m+1$, $N=n-m+1\ge2$. For given $p$ this infimum is
$$
 \beta_T(p)=\min_{\|\gamma\|_1=1,\ {\bf1}^\top\gamma=0,\ |\operatorname{supp}\gamma|\le N}
       \left\|\sum_i\gamma_i\,p_i^{\otimes T}\right\|_1.
$$
Indeed project to the final answer plus tags and apply the last display before §3 of the single-tag review to the joint kernel. Every class has at most $N$ items if all $m$ values occur, and otherwise there is no effect. Conversely place the chosen support in one class, add the $m-1$ remaining values, scale its signed direction to the feasible budget and use the equal split across distinct forced prefixes.

Write $B(r,h)=\binom{r+h}{h}$, $d=d(n,r)=\min\{h:B(r,h)\ge n\}$, $d_0=d(N,r)$ and $k=\min(r,d)$. Set $S=d^2/k$ and $\beta_T=\sup_p\beta_T(p)$, optimizing the common design. Ordered draws are equivalent for these distances to the multinomial count law $P_{p,T}$, by the common conditional uniform order.

## Claims

* $\beta_T>0$ iff $T\ge d_0$. Count probabilities are the degree-$T$ Bernstein basis on the simplex, so rank is bounded by $B(r,T)$. Generically any $N$ columns are independent if $B(r,T)\ge N$. For any specified $N$ columns the rank can be attained by independence of the basis functions and sequential point selection in the open simplex. The finite intersection of full-rank conditions is dense. Dependence is automatically zero-sum.
* The first $T$ for which $\beta_T\ge1/2$ has order $S$, with constants depending only on $m$. There are absolute $c,C>0$ such that
$$
 \beta_T\ge\exp(-C d^2/T)\quad(d\le T\le S),\qquad
 \beta_T\ge 1/2\quad(T\ge C S).
$$
For $d_0\le T\le c_m S$, one has $\beta_T\le\exp(-c'_m d^2/T)$ for positive constants depending only on $m$. When $r\asymp\log n$ a constant separation takes order $\log n$ readings. With a single output bit the algebraic onset is $N-1$ readings and constant stability takes order $n^2$.
* These bounds need not use the same design at every $T$. The narrow range $d_0\le T<d$ is excluded from the quantitative constructive result.

## Necessity with active loss above zero

Assume $d_0\le T$. Since $N\ge n/m$ and $B(r,d_0)\ge N$, $d\le C_m d_0$ (even $d\le d_0+m-1$). Thus $T\le c_m S$ can be arranged to imply $d\gg_m r$, $T\le c_m d^2/r$, and $d$ sufficiently large. Fix the first $N$ columns of an arbitrary design. Take $L=\lfloor d/(8m)\rfloor$. Then $B(r,L)\le N/2$ by $B(r,L)/B(r,d-1)\le(L+1)/d$. In $\mathbb R^N$ take the orthogonal projection $Q$ onto the complement of polynomials of degree at most $L$ evaluated at the design. Write $v_s=(P_{p_i,T}(s))_{i\le N}$, indexed by possible count vectors $s$.

For a uniform sign vector $u$ the expected $\ell_1$ norm of $Qu$ is at least $cN$ by Khintchine, since each row has squared length $Q_{ii}$ and $\sum Q_{ii}\ge N/2$. By Cauchy–Schwarz the expected numerator for $Qu$ is at most
$$
 \sum_s\|Qv_s\|_2\le\left(\sum_s\|Qv_s\|_2^2/\nu_s\right)^{1/2}
$$
for any probability vector $\nu_s>0$. One sign vector gives ratio at most the ratio of expectations, and $Qu$ is zero-sum. Use the predictive count probabilities for the reference distribution $\omega=\mathrm{Dirichlet}(1/2,\ldots,1/2)$ on the simplex.

The kernel
$$
 K_T(x,y)=\sum_s P_{x,T}(s)P_{y,T}(s)/\nu_s
$$
is self-adjoint on $L^2(\omega)$. It integrates a function against a posterior Dirichlet distribution with parameters $s_j+1/2$ and then takes the expectation over the multinomial count at $x$. Thus it preserves polynomials up to degree $a\le T$ and on the quotient by lower degrees acts by
$$
 \lambda_a=\frac{T(T-1)\cdots(T-a+1)}
 {(T+(r+1)/2)(T+(r+1)/2+1)\cdots(T+(r+1)/2+a-1)}
 \le e^{-a^2/(2T)}.
$$
For the eigenvalue take a monomial and use the leading powers in the Dirichlet moments followed by the multinomial factorial moments. For the bound use only the falling numerator and the first term of each denominator after bounding $T+(r+1)/2$ from below by $T+1$. The numerator costs $a(a-1)/(2T)$ in negative logarithm and the denominator at least $a/(2T)$.
Self-adjointness makes the same statement exact on the orthogonal degree layer. There are no other terms since the kernel is polynomial of degree $T$ separately in both variables. The kernel expansion holds pointwise even at boundary grid sites by polynomiality.

At each $x$ the sum of squares of an orthonormal basis of this degree layer is at most $\binom{r+2a}{r}$. Indeed substitute $x_j=w_j^2$ on the unit sphere $\mathbb S^r$ with uniform probability, whose image is $\omega$. Monomials of lower order can be made homogeneous of ordinary degree $2a$ by multiplying by a power of $\sum w_j^2$. The containing space of homogeneous polynomials has rotation-invariant diagonal projection kernel with indicated dimension. Hence
$$
 \beta_T^2\le\frac C{N}\sum_{a>L} e^{-a^2/(2T)}\binom{r+2a}{r}.
$$
To avoid an extraneous factor $T$ here one must sum the diagonal dimensions more carefully. In fact the lifted layer is orthogonal to **all** polynomials of degree below $2a$: average a test polynomial over coordinate sign changes first. Thus different lifted layers lie in disjoint spherical harmonic subspaces. Within the block $A\le a<2A$ their diagonal sum is at most $\binom{r+4A}{r}$ by the same containment. Using this in the trace bound and $N\ge B(r,d-1)/m$ gives
$$
 \beta_T^2\le C m\sum_{A=L+1,2(L+1),\ldots}
       e^{-A^2/(2T)} (C(1+A/d))^r
 \le e^{-c'_m d^2/T}
$$
for sufficiently small $c_m$, as $d^2/T\ge r/c_m$ and $A/d\asymp_m 2^j$. This proves the upper envelope, changing $c'_m$ for the square root.

## Constructing a design

For $T\ge d$ a first design uses $n$ simplex grid points of denominator $d$. The functions
$$
 L_\alpha(x)=\prod_j\binom{d x_j}{\alpha_j},\qquad |\alpha|=d
$$
are one at their own grid point and zero at the others. Given any signs on the selected points, interpolate using these functions with the other values zero. Homogenize the degree-$d$ polynomial by replacing each subtracted integer in a falling product by that integer times $\sum x_j$. Every coefficient in absolute value is bounded by the corresponding coefficient obtained by summing positive rising products over **all** $\alpha$. By Vandermonde convolution this majorant is $\binom{2d-1}{d}(\sum x_j)^d$. Thus the degree-$d$ Bernstein coefficients of the interpolant are bounded by $4^d$. Testing the count distribution against those coefficients yields $\beta_d\ge4^{-d}$, and later readings may always be ignored. This suffices when $T\le C_0 d$ for any fixed absolute $C_0$.

If $r\ge C_* d$ for a large absolute $C_*$, put uniform mass on sets of $4d$ symbols of pairwise intersection less than $2d$. A random set has intersection at least $2d$ with a given set with probability at most $\binom{4d}{2d}(4d/(r+1))^{2d}$. The reciprocal is at least $B(r,d)$ by the choice of $C_*$. Greedy packing suffices. With $C d$ draws there are more than $2d$ distinct symbols except with probability at most $2^{4d}(1/2)^{C d}$. The sender can be decoded uniquely from more than $2d$ symbols. A uniform maximal error at most $1/4$ gives the $1/2$ lower guarantee by applying the decoder and using the triangle inequality column by column.

For $r\le C_*d$, choose the $n$ square root probability vectors separated by angular distance $a=c_*\min(1,r/d)$ on the positive orthant of $\mathbb S^r$. Greedily exclude a cap and all its sign reflections each time. A cap has uniform measure at most $(C a)^r$ by polar integration and $n\le(e(1+d/r))^r$, so sufficiently small absolute $c_*$ works. The empirical square root frequency vector has expected squared Euclidean error at most $(r+1)/T$ by bounding $\mathbb E(\sqrt{\hat p}-\sqrt p)^2$ by $\operatorname{Var}(\hat p)/p$ on nonzero cells. Nearest-neighbor decoding thus succeeds with probability at least $3/4$ if $T\ge C r/a^2$. This is at most a constant times $S$ in this range.

It remains to obtain exponential separation at $C_0 d\le T\le d^2/r$ with $r\le d$. For every sign choice on the points take the function on the sphere which uses the sign of the nearest center after taking absolute coordinates. Convolve under uniform probability with the normalized nonnegative zonal kernel
$$
   \left(\frac{\sin(J\theta/2)}{J\sin(\theta/2)}\right)^{4r}
$$
at angular distance $\theta$, $J=\lceil C/a\rceil$. This kernel is a polynomial in $\cos\theta$ of degree at most $2r(J-1)$. Its mass at distance greater than $a/3$ is at most $1/4$ for large absolute $C$. To see this, drop the common polar normalization. On $[0,1/J]$ lower bound the fourth-power ratio to the $r$th by $(2/\pi)^{4r}$ and the volume element by $(2\theta/\pi)^{r-1}d\theta$. On $[a/3,\pi]$ upper bound the integrand by $(\pi/(J\theta))^{4r}\theta^{r-1}d\theta$. Their integral ratio is at most $(C'/(Ja))^{3r}$. The convolution is bounded by one, invariant under coordinate signs, and has the desired signed value at least $1/2$ on all centers. It is therefore represented by a polynomial $P(x)$ of degree $L\le r(J-1)\le C' d$ in the squared variables, with $|P|\le1$ throughout the simplex.

### Bounding all degree-elevated Bernstein coefficients

For $T\ge4L$ and any such polynomial,
$$
 \max_{|\alpha|=T}|b_\alpha(P)|\le \exp(C r+C L^2/T)
$$
in the degree-$T$ multinomial basis. Write $y$ complex with $\sum y_i=1$, $\rho=\sum|y_i|$. Choose square roots to obtain the vector $u+i v$ with $u,v$ real orthogonal, $\|u\|=\cosh t$, $\|v\|=\sinh t$, $\cosh(2t)=\rho$. Restrict $P(w_i^2)$ to the great circle in the two normalized directions. This trigonometric polynomial has degree at most $2L$ and is bounded by one on the real circle. At imaginary angle $it$ it is bounded by $e^{2Lt}$ by multiplying its Laurent polynomial by $z^{2L}$ and applying the maximum principle. The case $v=0$ is immediate. Hence $|P(y)|\le(\rho+\sqrt{\rho^2-1})^L$.

Extract the coefficient of $z^\alpha$ in $(\sum z_i)^T P(z/\sum z_i)$ on the torus $z_i=x_i e^{i\theta_i}$, $x_i=\alpha_i/T$, omitting zero coordinates. With $V=|\sum z_i|$, the polynomial on the torus has modulus at most
$$
 V^{T-L}(1+\sqrt{1-V^2})^L\le V^{T/2}e^{C L^2/T}.
$$
Use $\log V\le-(1-V^2)/2$, $\log(1+s)\le s$, and complete the square. Thus
$$
 |b_\alpha|P_{x,T}(\alpha)\le e^{C L^2/T}\mathbb E V^{T/2}.
$$
For independent uniform phases and $s=\lfloor T/4\rfloor$, $\mathbb E V^{T/2}\le\mathbb E V^{2s}=\sum_\nu P_{x,s}(\nu)^2\le\max_\nu P_{x,s}(\nu)$ by Fourier orthogonality. The latter is at most $e^{Cr} P_{x,T}(\alpha)$. Indeed the denominator by Stirling is at least $c^{r+1}\sqrt T/\prod_i\sqrt{\max(1,T x_i)}$. For the numerator bound the unconditional probability of independent Poisson counts of means $s x_i$ by the product of their largest point masses, then divide by the Poisson probability of their total being $s$. This gives $C^{r+1}\sqrt s/\prod_i\sqrt{\max(1,s x_i)}$ for $s\ge1$. Now $s\ge T/8$, giving the claim.

For $T\le d^2/r$, the term $Cr$ is absorbed in $C' d^2/T$. Test the signed mixture using the coefficients for signs equal to the signs of its mixing weights, to get $\beta_T\ge\exp(-C''d^2/T)$. This argument only concerns the per-draw channel and the algebra of probability laws. No independence of human responses across repeated exposures is assumed.
