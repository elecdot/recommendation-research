# What changes when item identities matter?

Independent derivation for the working manuscript, 25 December 2026. Use
the notation and the matched-policy reduction in [geometry.tex](geometry.tex).
The bounds below hold for fixed $m$, sufficiently large $n$, and arbitrary
active report laws. They concern statistical information. The optimizations
may take exponential time.

## Results

Write $p=m-1$, $d=\binom nm$, $D\asymp_m n^p$. Let $L>1$ be any fixed
accuracy factor, with success probability at least $2/3$.

| Question | Exchangeable reports in the draft | Arbitrary reports |
| --- | --- | --- |
| People for learning, $m$ reports and one terminal outcome, expected regret $\varepsilon\Phi$ | $\Theta_m(n^{1+5p/2})$ | Same for sufficiently small fixed $\varepsilon$ |
| People for estimating $\Phi$, full records | $\Theta_{m,L}(n^{p/2})$ | $\Theta_{m,L}(n^{3p/2})$ |
| Exact marginal depth for $\Phi$, binary | $\Theta_L(\sqrt n)$ | Same |
| Depth for $\Phi$ with $N_{\rm dec}$ people, binary | $\Theta_L(n/\log n)$ | Same |
| Total reads, unrestricted adaptation | $\Theta_{m,L}(n\vee n^{p/2})$ | $\Theta_{m,L}(n^p(n\vee n^{p/2}))$ |
| Total reads, common depth, binary | $\Theta_L(n^{3/2}/\log n)$ | $\Theta_L(n^{5/2})$ |
| Total reads, possibly unequal depths fixed in advance, binary | $\Theta_L(n)$ | $\Theta_L(n^{5/2})$ |

The full-record lower bound for arbitrary reports holds with the **same
known law of the entire histogram** under every hypothesis. It permits
all outcomes and the promise $V\ge c_{m,L}\Phi$. A hard family even
has exactly the same value of $V$. If restricted to dense tables with a
single fixed histogram balanced up to $O_m(1)$, the full-record complexity
is $\Theta_{m,L}(n^p)$ without the promise. Thus the need for many people
persists when there is no uncertainty at all about the frequency of any
report.

**Scope.** The uniform-depth and preassigned-cost conclusions below
are binary unless expressly extended. For $m>2$ this note leaves open
the exact-marginal depth, the tradeoff between finite depth and number
of people, and the optimal cost of a preassigned design. Even in the
binary case the finite-depth bounds do not give a single matching
formula for all $k$. The matrix proof concerns a logistic signal with
bounded continuous latent variables. It makes no claim about other
spiked-matrix observation models. These are local mathematical derivations.
Priority has not been established. The existing [precedent review](../matched/referee-radius.md)
gives leads on polynomial inversion and joint smoothing.

### The common scale lower bound

For each table omit a most numerous label $b$, breaking ties by index, and
put $W=\prod_{a\ne b}s_a=A/s_b$. We have $A/n\le W\le m A/n$ and
$1\le W\le n^p$. Let $P^{\rm sym}$ be the law after a uniform independent
permutation of items. The operational maximum $\Phi$ is convex in the
law and invariant to a fixed permutation. Consequently

$$
 \Phi(P)\ge\Phi(P^{\rm sym})\gtrsim_m (n/d)\mathbb E_P\sqrt W.
$$

The last step uses the exchangeable lower bound in the manuscript. The
estimator in [policy.tex](policy.tex) still has error at most
$m\sqrt{\mathbb E A/N}$, since the chosen face is itself uniform.
The same relative regret upper bound follows. The exchangeable lower
bound applies to the larger class, and the impossibility below $m$
queries and the upper bound for estimating $V$ also transfer.

### A full-record estimator

Use the empirical law in the operational maximum. In each column
$d q_{c,j}(x)$ replace the centered indicator matrix by the uncentered
indicators of all colors except $b(x)$, multiplying by an orientation sign.
The replacement is exact by the cycle identities. Call the resulting
signed vector of minors $z(x)$, so $\|z(x)\|_2^2=W(x)$ by counting
transversals. Then $d q_{c,j}(x)=\langle u_j,z(x)\rangle$ with
$\|u_j\|_\infty\le1$. Dropping consistency across columns, the expected
error of the empirical maximum is at most

$$
 \frac n{2d}\mathbb E\sup_{\|u\|_\infty\le1}
       \big|(P_N-P)\big[|\langle u,z\rangle|\big]\big|
 \ \lesssim\ \frac n{dN}\mathbb E\Big\|\sum_{t=1}^N\xi_t z(X_t)\Big\|_1
 \ \lesssim_m\ \frac n d\sqrt{D\mathbb E W/N}.
$$

Here $\xi_t$ are independent random signs. The first inequality follows
by an independent copy of the sample, swapping paired observations,
then contraction of the absolute value. To see contraction directly,
remove the outer absolute value at cost two since the class includes
zero. With the other signs fixed, the expected supremum involving a
single sign is half the supremum over two choices $u,v$ of their two
remaining terms plus $|t_u|-|t_v|$, with $t_u=\langle u,z(X_t)\rangle$.
Upper bound this difference by $|t_u-t_v|$ and interchange the two
choices as needed. This replaces the absolute value on that coordinate
by the identity. Iterate over the signs. Cauchy–Schwarz gives the last
bound with $\binom np\asymp_m D$.

Since $\mathbb E W\lesssim_m\sqrt D\,\mathbb E\sqrt W$ and
$\mathbb E\sqrt W\ge1$, $N=C_{m,L}D^{3/2}$ suffices by Markov's
inequality. At one balanced histogram the same argument gives $C_{m,L}D$.

## A planted alternative invisible to the histogram

Here and below $D=l^p$, $l=\lfloor n/m^2\rfloor$. Use $m$ groups of $l$
blocks, each block having $m$ items. Designate the first two items of
every block as an oriented pair. The first $p$ groups supply probes, and
the last group supplies terminals. All other items, fewer than $m^2$,
have fixed reports chosen to balance the total counts. Under the dense
reference law distribute one copy of every color in each block by an
independent uniform permutation. All tilted dense laws below have exactly
these same counts.

Under the reference, every scaled column $d q_{c,j}$ has second moment
at most $C_m D$. Indeed the centered determinants of two $p$-sets have
zero cross moment if some random block appears on only one side. For a
single item of that block use its centered mean, and for two or more
items swap two of their labels to negate just that determinant.
The number of ordered pairs of $p$-sets touching exactly the same list
of random blocks is $O_m(n^p)$, since the blocks have fixed size and
there are only $O_m(1)$ fixed extra items. Thus the reference maximum
is at most $C_m(n/d)\sqrt D$.

For probe block $(a,i)$ let $S_{ai}$ be the sign of
$\mathbf1\{X_+=a\}-\mathbf1\{X_-=a\}$, tossing a fresh fair coin on a
tie. These are independent fair signs. With $e_0=0$ and $e_a$ the
coordinate vectors of $\mathbb R^p$,

$$
 \mathbb E[e_{X_+}-e_{X_-}\mid S_{ai}]
 = \frac2{m-1}S_{ai}(e_a-\mathbf1/m).
$$

For example, the $a$ coordinate has conditional magnitude $2/m$.
Every other retained coordinate has opposite sign and magnitude
$2/[m(m-1)]$. For $H\in[l]^p$ put
$\chi_H=\prod_a S_{a,H_a}$. The vector $\chi$ has squared length $D$
and $\mathbb E\chi\chi^\top=I_D$.

For a vector $\theta$ of $D$ independent standard normal entries define

$$
 F_\theta(S)=D^{-1/2}\langle\theta,\chi(S)\rangle,\qquad
 U_\theta(S)=D^{-1/2}\langle\operatorname{sign}\theta,\chi(S)\rangle.
$$

Choose a fixed, smooth, bounded, even $h$ with bounded first and second
derivatives, $h\ge h_*>0$, and $\mathbb E h(G)=1$ for a standard normal
$G$. The size of its bounds can depend on $m,L$. The planted law for
the dense rows has density

$$
             h(F_\theta(S))/M_\theta,\qquad
             M_\theta=\mathbb E_S h(F_\theta(S))
$$

with respect to the reference including the tie coins. Use one common
$\theta$ for the entire population. Giving the tie coins to an estimator
only strengthens it.

### Why the operational maximum changes

Take the cycle supported on one oriented pair per group, with coefficient
$1/d$ times the product of member orientations and
$\operatorname{sign}\theta_H$ in group order. It is feasible by pair
cancellation. For every terminal pair member, $d q_{c,j}$ is up to
orientation the sum over $H$ of $\operatorname{sign}\theta_H$ times the
determinant of the $p$ probe differences. Conditionally on all $S$ the
blocks are independent even under the tilt. The determinant's conditional
mean is $\kappa_m\chi_H$, with
$\kappa_m=(2/(m-1))^p/m$, using
$\det(I-\mathbf1\mathbf1^\top/m)=1/m$. Jensen's inequality on the $2l$
terminal columns gives

$$
 \Phi(P_\theta^{\rm dense})\ge
 \frac{l}{d}\,\kappa_m\sqrt D\,
   \frac{\mathbb E_S h(F_\theta)|U_\theta|}{M_\theta}.
$$

For independent $S,S'$ the overlap

$$
 \rho=\langle\chi(S),\chi(S')\rangle/D
   =\prod_{a=1}^p\left(l^{-1}\sum_{i=1}^l S_{ai}S'_{ai}\right)
$$

has $\mathbb E\rho^2=1/D$ and $\mathbb E\rho^4\le3^p/D^2$.
For each $S$, over $\theta$ the pair $(F_\theta,U_\theta)$ converges
to $(G,H_0)$, standard normal marginals with correlation
$\sqrt{2/\pi}$. For two sign tables with $\rho=o(1)$ the two pairs
converge jointly to independent copies by the same triangular-array
central limit theorem. In detail, each summand has size at most
$2(|\theta_i|+1)/\sqrt D$ in Euclidean norm, giving the Lindeberg
condition, and all cross covariances between the pairs are proportional
to $\rho$. Applying this conditionally on two independent sign tables
gives the joint limit after averaging since $\rho\to0$ in probability.
Boundedness of $h$ and uniform fourth moments of $U_\theta$ permit
passage of the first and second moments. Thus, in probability over the
prior, $M_\theta\to1$ and

$$
 \mathbb E_S h(F_\theta)|U_\theta|
   \ \longrightarrow\ \mathbb E h(G)|H_0|
   \ \ge\ \sqrt{2/\pi}\,\mathbb E h(G)|G|.
$$

The last quantity can be made arbitrarily large, for example by mixing
a constant $1/2$ with half a smooth nonnegative even bump supported
on $T\le|G|\le T+1$, normalized to have Gaussian integral one before
mixing. Fix $T$ large depending only on $m,L$. With prior probability
tending to one the planted maximum exceeds any required fixed multiple
of $(n/d)\sqrt D$. The reverse bound up to a fixed constant follows
from the bounded density and the reference second moment.

### Why a small number of full records cannot detect it

Allow a common uninformative component mixed with the dense component,
and reveal the component labels. Let $\eta$ be the probability of a
dense row. For two independent Gaussian draws $\theta,\theta'$ put
$a=h-1$, $\delta_\theta=\mathbb E_S a(F_\theta)$, and

$$
 B(\theta,\theta')=
   \mathbb E_S[a(F_\theta)a(F_{\theta'})]-\delta_\theta\delta_{\theta'} .
$$

The likelihood second moment of the mixture of planted $N$-person
transcripts relative to the reference equals

$$
 1+\chi^2=\mathbb E_{\theta,\theta'}
 \left(1+\eta\,\frac{B(\theta,\theta')}{M_\theta M_{\theta'}}\right)^N
 \le\mathbb E\exp\big(N\eta |B|/h_*^2\big).
$$

We prove $\|B\|_{L^r}\le C_{m,h}r/D$ for all $r\ge2$.
This is where the product structure of the probe signs matters.
The function $B$ has Gaussian mean zero by independence. Moreover

$$
 \sup_{\theta,\theta'}\|\nabla^2 B\|_{\rm op}\le C_h/D,\qquad
 \mathbb E\|\nabla B\|_2^2\le C_{m,h}/D^2 .
$$

For the Hessian, a pair of directional derivatives of the first term
costs a bounded factor times
$D^{-1}\mathbb E_S|\langle u,\chi\rangle\langle v,\chi\rangle|$
for unit vectors in either block. Isotropy bounds this by $D^{-1}$.
The product term follows likewise with independent sign tables.

For the gradient in the first parameter of the first term, the expected
squared norm equals

$$
 \mathbb E_{S,S'}\left[
   \rho\,\mathbb E[a'(G)a'(G_\rho)]\,
          \mathbb E[a(G)a(G_\rho)]
 \right],
$$

where $(G,G_\rho)$ is jointly standard normal with correlation $\rho$.
The two inner expectations have magnitudes $O_h(|\rho|)$ and
$O_h(\rho^2)$ respectively. Indeed both $a$ and $a'$ are centered,
and evenness removes the linear coefficient of $a$. To verify these
bounds directly, differentiating the bivariate normal density with
respect to its correlation gives its mixed spatial derivative.
Integrating by parts twice shows that the derivative of a product
expectation replaces both functions by their derivatives. Integrate from
zero first for $a'$ and then for $a$, using bounded $a''$. Endpoints
follow by continuity. This proves the bound via $\mathbb E\rho^4$.
The same estimates give $\mathbb E\delta_\theta^2=O_h(1/D)$ and
$\mathbb E\|\nabla\delta_\theta\|^2=O_h(1/D)$ via $\mathbb E\rho^2$.
Independence of $\theta,\theta'$ handles the gradient of the product.

For completeness, a Gaussian rotation proves the needed moment inequality.
For independent standard normal vectors $Z,Z'$ of the same dimension,
Jensen and the fundamental theorem of calculus along
$Z_t=Z\cos t+Z'\sin t$, $0\le t\le\pi/2$, give

$$
 \|f(Z)-\mathbb Ef(Z)\|_r
 \le\int_0^{\pi/2}\|\langle\nabla f(Z_t),\dot Z_t\rangle\|_r\,dt
 \le C\sqrt r\,\big\|\|\nabla f(Z)\|_2\big\|_r .
$$

Here $\dot Z_t$ is standard normal independent of $Z_t$. Apply this
first to $B$, then to $\|\nabla B\|_2$ whose Lipschitz constant is
bounded by the Hessian bound. One may regularize the norm by a positive
constant inside the square root and take the limit. The two derivative
bounds give $\|B\|_r\le C_{m,h}r/D$ as asserted. The exponential series
and $r!\ge(r/e)^r$ show that $\mathbb E\exp(cD|B|)$ is as close to one
as desired for a sufficiently small fixed $c>0$.

For $N\eta\le c_{m,L}D$ the resulting total variation can be made
less than $1/5$ by Cauchy–Schwarz. Conditioning the prior on the large
operational maximum event changes this by $o(1)$. If the planted and
reference success intervals are disjoint, a successful estimator would
give a test with total variation at least $1/3$. This proves the dense
case with $\eta=1$.

### Sparse rows and the common positive outcome value

Use $\eta=D^{-1/2}$, with all outcomes zero on the dense rows.
Otherwise take the same deterministic table with one item of each color
$1,\ldots,p$ and all remaining items of color zero. Its maximum is
$\Theta_m(n/d)$. The upper bound follows by omitting zero in the
indicator representation. For the lower bound pair each singleton
with a zero and use the oriented-pair cycle above with these fixed
probe pairs and $\Theta(n)$ disjoint terminal pairs among the remaining
zeros. On terminal pair members $|d q_{c,j}|=1$. Choose deterministic
outcomes attaining the sparse maximum. Then $V$ under both laws is
exactly $(1-\eta)$ times this maximum.

The reference $\Phi$ is at most $C_m n/d$ by convexity. The planted
$\Phi$ is at least $\eta$ times its dense maximum because each cycle's
absolute-value objective is nonnegative on every table. Hence the
intervals are disjoint by taking the bump threshold large enough.
The bounded density also gives the planted upper bound
$C_{m,L}n/d$, verifying $V\ge c_{m,L}\Phi$ throughout. The preceding
test now forces $N=\Omega_{m,L}(D^{3/2})$.

## Binary exact depth

For $m=2$ put $r=\min(s_0,s_1)$ so $W=r$. Each scaled column is a
zero-sum vector in $[-1,1]^n$. It is a convex combination of vertices
with balanced signs and zeros. To control the empirical maximum via
the laws of all $k$-subsets, a pointwise approximation for each column
is needed. Convexity alone would not transfer an estimate of absolute
values from vertices to their mixtures. Instead one can take extreme
**flows** in the optimization. Every extreme skew circulation has
entries in $\{-1,0,1\}$ after scaling. Otherwise the graph of nonintegral
edges has no degree-one vertex by the integer divergences. A cycle in
this graph admits a small perturbation in both directions, contradicting
extremality. The objective is convex and a maximizing vertex exists.

For disjoint groups of $a$ plus and $a$ minus entries write $u,v$ for
their yes counts. The scaled absolute column is $|u-v|$. Put
$u=a(1-\cos\alpha)/2$ and $v=a(1-\cos\beta)/2$. Smooth the function on
the two angles by independent even probability kernels proportional to
$(\sin(l t/2)/\sin(t/2))^4$ on $[-\pi,\pi]$. These have first and
second absolute moments $O(l^{-1})$ and $O(l^{-2})$ by splitting at
$1/l$ and using the bound $\min(l,\pi/|t|)$ on the ratio. The resulting
even trigonometric polynomial is an ordinary polynomial in $(u,v)$
of total degree at most $4(l-1)$. The case $a=0$ is identically zero.
Taylor's formula and
$a|\sin\alpha|/2=\sqrt{u(a-u)}\le\sqrt{nr}$ give error at most

$$
                 C(\sqrt{nr}/l+n/l^2)
$$

pointwise, likewise for the other angle. With $l=\lceil C_L\sqrt n\rceil$
the error is at most an arbitrarily small fixed multiple of $\sqrt r$,
since $r\ge1$. Every polynomial mean here is determined by the exact
laws of subsets through this total degree. Maximize the mean polynomial
score over extreme flows. The error after summing and scaling is at
most the desired small multiple of $(n/d)\mathbb E\sqrt r$, which the
common scale lower bound controls. The exchangeable depth lower bound
applies unchanged. This proves that binary item dependence does not
force linear depth with exact marginal information.

## Binary finite depth

For arbitrary active binary tables, when $k\ge C_L\sqrt n$, a sufficient
number of people is

$$
                        C_L n^{3/2}\exp(C_L n/k).
$$

The full-record bound and the exchangeable depth obstruction imply the
necessary bound $c_L(n^{3/2}+\exp(c_L n/k))$. The matrix argument below
strengthens the first term to $n^{5/2}/k$. These bounds leave a gap
in the joint dependence near $k=n/\log n$. At $N_{\rm dec}\asymp n^{7/2}$
they imply a sharp order $n/\log n$ for depth.

### A localized Bernstein coefficient estimate

Let $x(\alpha)=(1-\cos\alpha)/2$ and $P_l(x,y)$ be the polynomial obtained
by smoothing $|x-y|$ on the two angles with the preceding kernels $K_l$,
of integral one. Use the degree-$b$ Bernstein basis in each variable,
where $b\ge C l$ for a sufficiently large absolute constant, and write its
coefficients as $B_{ij}$. Thus $\mathbb E B_{IJ}=P_l(x,y)$ for independent
$I\sim\operatorname{Bin}(b,x)$ and $J\sim\operatorname{Bin}(b,y)$. We claim
that for $t=i/b$, $s=j/b$,

$$
 \big|B_{ij}-|t-s|\big|\le C\exp(C l^2/b)
               \left(\frac{\sqrt t+\sqrt s}{l}+\frac1{l^2}\right).
 \tag{1}
$$

Here are details including the endpoint behavior. Write
$R_t(u)=1-t+t e^{iu}$, $z_t(u)=t e^{iu}/R_t(u)$ for real $u$.
The coefficient extraction integral averages

$$
 R_t(u)^b R_s(v)^b e^{-i(iu+jv)}
  [P_l(z_t(u),z_s(v))-|t-s|]
$$

over $u,v$ in $[-\pi,\pi]$ and divides by
$\Pr\{\operatorname{Bin}(b,t)=i\}\Pr\{\operatorname{Bin}(b,s)=j\}$.
This follows by substituting the Bernstein expansion and extracting
Fourier coefficients. Ignore isolated zero denominators in the integral.

Represent $z_t(u)=x(\alpha+i\beta)$ with $0\le\alpha\le\pi$ and
$x(\alpha_0)=t$ on the same real interval. Such complex angles exist
by solving the quadratic for $e^{i(\alpha+i\beta)}$ and taking the sign
and period of the angle as needed. The identities

$$
 \cosh\beta=|1-z_t|+|z_t|=1/|R_t|,\qquad
 \cos\alpha=|1-z_t|-|z_t|=\cos\alpha_0\cosh\beta
$$

give $|\alpha-\alpha_0|\le C|\beta|$. Indeed on $[0,\pi]$ the squared
angle difference is at most a constant times the cosine difference in
magnitude. Use $\cosh\beta-1=O(\beta^2)$ for $|\beta|\le1$ and the trivial
angle bound otherwise. Write $\gamma+i\delta$ for the second angle.

For $|w|\le\pi$ the kernel satisfies

$$
 |K_l(w+i\beta)|\le C l e^{2l|\beta|}(1+l|w|)^{-4}.
$$

The geometric sum expression bounds the numerator-to-denominator ratio
by $l e^{l|\beta|/2}$, and a second bound uses
$|\sin((w+i\beta)/2)|\ge |w|/\pi$. Normalization costs $O(l^{-3})$.
The angular convolution formula continues to complex angles since the
kernels are trigonometric polynomials. The integral of each translated
kernel is one. Subtract $|t-s|$ inside that formula. For the first
coordinate, Taylor's formula and $|x'(\alpha_0)|\le\sqrt t$ bound the
absolute displacement of the **real** argument being averaged by

$$
 C\left[\sqrt t (|w|+|\beta|)+(|w|+|\beta|)^2\right],
$$

where $w$ is the real displacement from $\alpha$ modulo $2\pi$.
Integrating against the absolute kernel and treating the second
coordinate likewise gives

$$
 \big|P_l(z_t(u),z_s(v))-|t-s|\big|
 \le C e^{C l(|\beta|+|\delta|)}
          \left(\frac{\sqrt t+\sqrt s}{l}+\frac1{l^2}\right).
$$

For $b\ge C' l$, $e^{C l|\beta|}|R_t|^{b/2}\le e^{C''l^2/b}$,
using $\log\cosh\beta\gtrsim\min(\beta^2,|\beta|)$. The remaining
integral average of $|R_t|^{b/2}$ is at most
$C(1+b t(1-t))^{-1/2}$ from
$|R_t|^2=1-4t(1-t)\sin^2(u/2)$. This is bounded by a constant times
the binomial point probability at its integer mean, since the mean
is a mode and Chebyshev's inequality places fixed mass within two
standard deviations. Degenerate binomials have point probability one.
Repeat in the second variable to prove (1).

### One sample for all columns

Choose $l=\lceil C_L\sqrt n\rceil$, $b=\lfloor(k-1)/2\rfloor$.
Take a pilot report $B$ on one uniform item and two independent lists
of $b$ uniform items sampled with replacement. Repeated items reuse the
same report. All draws, including the pilot index, are independent
given the table. Write $R$ for the total number of items on the full
table disagreeing with $B$. Then
$\mathbb E[R\mid X]=2s_0s_1/n\le2r$.

For a balanced signed column, count $I$ disagreements among plus items
on the first sampled list and $J$ among minus items on the second.
Given the table and pilot the success probabilities are $x,y$, equal
to the corresponding full counts divided by $n$. The true column score
is $n|x-y|$, since the column sums to zero. Estimate it by $n B_{IJ}$.
The angular smoothing error, using $x+y\le R/n$, gives conditional bias
at most $C(\sqrt{nR}/l+n/l^2)$. After averaging over the pilot this is
at most any prescribed small multiple of $\sqrt r$ for large enough
$C_L$.

Split the estimate into $n|I-J|/b$ and a remainder. For the first term,
write $Z$ for the vector of per-item disagreement counts in each list
concatenated and scaled by $n/b$. Its expected squared norm is at most
$2(1+n/b)\mathbb E R$ by the multinomial second moments. Applying the
same contraction as for full records to this vector of dimension $2n$
gives expected uniform error $O(\sqrt{n(1+n/b)\mathbb E r/N})$ around
the mean of this term.

For the remainder, (1) gives a simultaneous per-person envelope

$$
                    C_L e^{C_L n/k}\,[1+\sqrt{nJ_0/b}],
$$

where $J_0$ counts all disagreements in the two sampled lists. Its
expected square is at most $C_L e^{C_L n/k}\mathbb E r$, since
$\mathbb E[J_0\mid X,B]=2bR/n$. There are at most $3^n$ different
columns. After symmetrization, the conditional expected absolute maximum
of their signed sums is at most $\sqrt{2\log(2\cdot3^n)}$ times the
Euclidean norm of the vector of envelopes. This follows by bounding the
moment generating function of each sign sum using $\cosh u\le e^{u^2/2}$,
summing over both signs and all columns, and optimizing the exponent.
Thus the combined expected uniform error is at most
$C_L e^{C_L n/k}\sqrt{n\mathbb E r/N}$.

Since $\mathbb E r\le\sqrt n\,\mathbb E\sqrt r$ and
$\mathbb E\sqrt r\ge1$, the claimed sample size makes this error
arbitrarily small compared with $\mathbb E\sqrt r$. Maximize the
empirical score over the extreme flows, summing and scaling as before,
and apply Markov's inequality. This construction is nonadaptive, uses
no outcomes, and fits the deterministic per-person cap.

## Total adaptive cost

The arbitrary-law upper bound needs just one change to the allocation
argument in [allocation.tex](allocation.tex). Put $f=\sqrt{A/n}$.
Continue the square-root acceptance scheme, whose conditional success
probability is $f/n^{p/2}$, until $b=\lceil C_{m,L}n^p\rceil$ successes.
It works conditional on each table, since uniform indices with replacement
give independent draws from its fixed histogram. Estimate
$\mathbb E f$ by $n^{p/2}b/T$ from the number $T$ of attempts as in that
argument. On the accepted full tables maximize the empirical objective
after dividing every column score by $f$. The target under this tilted
law is exactly the original maximum divided by $\mathbb E f$.
Now $\|z/f\|_2^2=W/f^2\le m$. The full-record contraction argument
gives expected uniform error $O_m((n/d)\sqrt{n^p/b})$ on this scale,
and the common scale lower bound is $\Omega_m(n/d)$. A union bound
combines relative estimation of the normalizer and of the weighted
maximum. Expected cost is $O_{m,L}(n^p(n\vee n^{p/2}))$ by the
per-attempt cost calculation in that section. A deterministic cutoff
at a sufficiently large constant multiple adds arbitrarily small failure
probability. For $p\ge2$ the full-record lower bound matches, since
at most one new person can be touched per read.

For $p=1$ we need to rule out total cost $o(n^2)$ even when a procedure
can move between people after every read. The next argument does this
on one known balanced histogram. It also gives a separate statistical
testing result about a hidden rank-one signal in a binary matrix.

### Matrix experiment

Let $q=\lfloor n/2\rfloor$ and fix a signal strength $a>0$. The null
is a $q\times q$ matrix of independent uniform signs. For the alternative
draw independent standard normal row and column spins $(u_i),(v_j)$
conditioned separately to lie in $[-K,K]$, where $K$ is sufficiently
large depending on $a$. Conditional on these variables, entries are
independent signs with

$$
 \Pr\{Y_{ij}=y\mid u,v\}=
 \frac{\exp(y\beta u_i v_j)}{2\cosh(\beta u_i v_j)},\qquad
 \beta=a/\sqrt q .
$$

Here $Y$ denotes a sign matrix just in this proof. No outcome is
observed in this matrix experiment. The conditional **log odds** have
rank one. For $B\le c_a q^2$ we show that the null and alternative
transcripts of any adaptive algorithm querying $B$ distinct cells
have TV distance less than $1/8$ for all sufficiently large $q$.
The constant $1/8$ can be replaced by any fixed positive number.
We condition on the independent random tape throughout.

### Noise estimates for an adaptive choice of cells

Write $Y_t$ for the observed matrix with zeros on unseen entries. Embed
it as the off-diagonal blocks of the symmetric $2q\times2q$ matrix
$M_t$ with diagonal blocks zero and transposed blocks on opposite
sides. Write $d_i(t)$ for the number of observations incident to
vertex $i$ in this bipartite graph. Below, a vertex means a row or
column. Fix any small $\varepsilon>0$. Under the null, with probability
$1-o(1)$ simultaneously at all times we have the following estimates.
The thresholds $\gamma,\alpha>0$ are sufficiently small constants.

1. $\|M_t\|\le C\sqrt q$.
2. On the set $R$ of vertices of degree at most $\gamma q$,
   $\|(M_t)_{RR}\|\le\varepsilon\sqrt q$.
3. For every set $H$ of at most $\alpha q$ vertices,

$$
 \|(M_t)_{HH}\|\le\varepsilon\sqrt q,\qquad
 \|[M_t^2-\operatorname{diag}d(t)]_{HH}\|\le\varepsilon q .
$$

All matrix norms here are operator norms. The statements allow the
sets to depend on the transcript.

For fixed unit vectors $x,y$, $x^\top Y_t y$ is a martingale with
predictable sum of squared coefficients
$V_t=\sum_{(i,j)\ {\rm read}}x_i^2y_j^2\le1$. The exponential
supermartingale from $\cosh s\le e^{s^2/2}$ gives
$\Pr\{\exists t:|x^\top Y_t y|\ge u,V_t\le v\}\le2e^{-u^2/(2v)}$.
Indeed stop the exponential process on crossing either signed boundary
and optimize its parameter. A $1/4$-net on each unit sphere has size
at most $9^q$ by packing disjoint balls. Approximating the two maximizing
vectors costs at most half the norm. This proves statement 1. Restricting
to vectors with at most $\lambda q$ nonzero entries gives a simultaneous
bound $\varepsilon'\sqrt q$ for arbitrarily small fixed $\varepsilon'$
by choosing $\lambda$ sufficiently small. The number of net points,
including support choices, is $\exp(O(\lambda\log(1/\lambda)q))$.
This gives the first part of statement 3.

For statement 2, split each unit vector on the low-degree vertices into
the coordinates of magnitude above $1/\sqrt{\lambda q}$ and the rest.
The first part has small support, so the preceding bound handles the
term with two such parts. For a term with one spread vector, say $y$,
and the other vector $x$ supported on low-degree vertices,
$V_t\le\gamma/\lambda$. Take a fixed fine $\zeta$-net of the unit ball
for $x$ on **every** possible low-degree support and of the spread part
of the unit ball for $y$, using centers inside the respective sets.
The cardinality is at most $\exp(C_\zeta q)$ even with all support
choices. The martingale bound applies on the indicated variance event
regardless of the final supports. A union bound gives any required
small multiple of $\sqrt q$ by choosing $\gamma$ small enough after
$\lambda,\zeta$. Extending to all vectors costs at most $2C\zeta\sqrt q$
by statement 1. The transposed argument covers the other spread terms.

For the squared-matrix assertion fix a unit vector $x$ on the row side.
Let $Z_j(t)=\sum_i x_i(Y_t)_{ij}$ and $Z_j^*=\max_t|Z_j(t)|$.
We have $\sum_j (Z_j^*)^2\le C_0 q$ except with probability
$e^{-c_0 q}$. To see this, fix nonnegative integer thresholds $r_j$
and a sign for each column. Stop each signed $Z_j$ separately on
first reaching $r_j$, and weight the stopped processes by $r_j$.
Their sum has predictable sum of squared coefficients at most
$\sum_j r_j^2$ because no cell is repeated. Thus the probability
that all thresholds are reached in the specified directions is at
most $\exp(-\sum r_j^2/2)$. Take the union over signs and over integer
vectors with $\sum r_j^2\ge D_0 q$. Its probability is at most

$$
      2^q e^{-D_0 q/4}\left(\sum_{r\ge0} e^{-r^2/4}\right)^q .
$$

Choosing $D_0$ large and rounding each $Z_j^*$ down gives the claim.
The martingale

$$
     \sum_j Z_j(t)^2-\sum_i d_i(t)x_i^2
$$

has increment $2Z_j(t-1)x_i Y_{ij}$ when reading $(i,j)$, so its
predictable sum of squared coefficients is bounded by
$4\sum_j (Z_j^*)^2$. Applying the exponential bound again gives a
tail $\exp(-c_\varepsilon q)$ at threshold $\varepsilon q/2$.
Take a $1/4$-net on every support of size at most $\alpha q$ and
choose $\alpha$ small enough for the union bound. The symmetric
quadratic form requires just one net per support. The same argument
on the column side proves statement 3 since $M_t^2$ is block diagonal.

### A bounded posterior covariance

We give the argument on a fixed transcript satisfying the three
estimates, writing $M$ for $M_t$. Choose $B\le c_a q^2$ small enough
that at most $\alpha q$ vertices have degree above $\gamma q$, since
the sum of degrees is $2B$. Let $H$ be precisely these vertices and
$R$ the remainder. Let $z=(u,v)$ be the vector of spins. The
alternative posterior on the box has log density up to an additive
constant

$$
 F(z)=-\|z\|_2^2/2+\tfrac\beta2 z^\top M z
             -\sum_{\{i,j\}\ {\rm read}}\log\cosh(\beta z_i z_j).
$$

The choice of cells contributes no further likelihood factor, since
it is predictable from the tape and previous signs. The diagonal
contribution of the last term to its Hessian at vertex $i$ is
$-\beta^2\sum_{j\sim i}z_j^2\operatorname{sech}^2(\beta z_i z_j)$.
Each off-diagonal entry contributed on an edge is at most
$2\beta^2 K^2$ in magnitude. By the Frobenius norm their total operator
norm is $O_a(K^2\sqrt{c_a})$.

We use the classical variance inequality on a rectangular box for
a density proportional to $e^F$ with $\nabla^2 F\preceq-\lambda I$,

$$
                 \operatorname{Var}(g)\le\lambda^{-1}
                                      \mathbb E\|\nabla g\|_2^2 .
 \tag{2}
$$

One direct justification is the Neumann operator
$\mathcal L=\Delta+\nabla F\cdot\nabla$. Weighted integration by parts
for a smooth function $w$ with zero normal derivative gives

$$
 \mathbb E(\mathcal Lw)^2=
 \mathbb E\|\nabla^2 w\|_{\rm Frobenius}^2-
 \mathbb E\langle\nabla w,\nabla^2F\,\nabla w\rangle
 \ge\lambda\,\mathbb E\|\nabla w\|^2 .
$$

On a flat face $\partial_\nu\|\nabla w\|^2=0$ by tangential
differentiation of the boundary condition. For centered $g$ solve
$-\mathcal Lw=g$ by minimizing
$\mathbb E(\|\nabla w\|^2/2-gw)$ on centered $H^1$ functions.
Existence follows from the ordinary box Poincaré inequality and the
positive upper and lower bounds on the density on the compact box.
For clarity on regularity, the weak Neumann equation for $-\Delta w$
has right-hand side $g+\nabla F\cdot\nabla w$ in $L^2$, by testing
the weighted equation against the test function divided by the density.
Expansion in the product cosine basis gives convergence of rectangular
partial sums in $H^2$: the sum of the squared Laplacian eigenvalues
times squared coefficients is finite, which controls all second
derivatives. The same basis proves the unweighted box Poincaré
inequality using the first positive eigenvalue. Passing the identity
through these partial sums and applying Cauchy–Schwarz to
$\mathbb E g^2=\mathbb E\langle\nabla g,\nabla w\rangle$ proves (2).

Fix a small tolerance $\xi>0$, depending only on $a$. Make $K$ large,
$\varepsilon,\gamma$ small and then $c_a$ small, with $q$ large.
Conditionally on $z_H$, the low-spin Hessian is bounded above by
$-(1-\xi)I$ by the second noise estimate and the favorable diagonal
terms. Also every low spin has

$$
                \mathbb E[z_j^2\mid z_H]\ge1-\xi.
$$

Indeed, conditional on all other spins its density is the truncated
normal multiplied by an even factor between
$\exp(-\gamma a^2 K^4/2)$ and one and tilted by a linear field.
The even factor costs arbitrarily little by the degree bound. A linear
tilt can only increase the second moment of an even law, since its
effect on absolute values is reweighting by an increasing hyperbolic
cosine. The truncated normal variance tends to one as $K$ increases.

Write $Q=\beta M_{HR}$, so $\|Q\|\le Ca$. The squared-matrix estimate
gives

$$
 QQ^\top\preceq \beta^2\operatorname{diag}(d_{H\to R})+\xi I
$$

for small enough $\varepsilon,\alpha$, since deleting $M_{HH}^2$
can only decrease the matrix and each high vertex has at most
$\alpha q$ high neighbors. The mixed Hessian $F_{HR}$ differs from
$Q$ by at most $\xi$ in operator norm. The preceding second-moment
bound and $\operatorname{sech}^2(\beta z_i z_j)\ge1-\xi$ for large
$q$ give

$$
 \mathbb E[F_{HH}\mid z_H]\preceq
       -(1-2\xi)I-(1-\xi)^2\beta^2\operatorname{diag}(d_{H\to R}).
$$

The log marginal density on $H$ has Hessian equal to this conditional
expectation plus $\operatorname{Cov}(\nabla_H F\mid z_H)$ by
differentiating the integral. For any unit vector $w$ the covariance
term in direction $w$ is at most
$(1-\xi)^{-1}(\|Q^\top w\|+\xi)^2$ by (2) on the low spins.
Thus the marginal Hessian is bounded above by
$(-1+O_a(\xi))I$, using $\beta^2d_i\le a^2$. Choose $\xi$ small
enough that this is at most $-I/2$.

Finally the posterior covariance of **all** spins is bounded in
operator norm by a constant depending only on $a$. For a linear form
$w_H^\top z_H+w_R^\top z_R$, its conditional variance is bounded by
$(1-\xi)^{-1}\|w_R\|^2$. The gradient of its conditional mean is
$w_H+\operatorname{Cov}(w_R^\top z_R,\nabla_H F\mid z_H)$, of norm
at most $\|w_H\|+C_a\|w_R\|$ by the same bounds and Cauchy–Schwarz.
Apply (2) on the marginal to this conditional mean and add the
conditional variance. The posterior mean of every spin is zero by
simultaneous sign reversal.

### From covariance to indistinguishability

Run the algorithm with a guard that stops after the first failed noise
estimate. At the stopping time the posterior second moment matrix
remains bounded: relative to the preceding posterior a single sign
updates the density by a factor at most
$(1+\tanh(\beta K^2))/(1-\tanh(\beta K^2))\le2$ for large $q$.
The guard stops early with probability $o(1)$ under the null.

Let $\mathcal F_t$ be the stopped transcript filtration and set
$A_{ij}(t)=\mathbb E[u_i v_j\mid\mathcal F_t]$ under the alternative.
At a queried cell the predictive mean of its sign is
$\beta A_{ij}(t-1)+O_K(\beta^3)$. The divergence of the stopped
alternative from the stopped null is at most

$$
 C\beta^2\mathbb E\sum_{t\le B\ {\rm read}}
        A_{i_tj_t}(t-1)^2+O_K(B\beta^6)
 \le C\beta^2\mathbb E\sum_{ij} A_{ij}(B)^2+O_K(B\beta^6).
$$

Use the chain rule and the chi-squared bound against a fair sign.
The last inequality is conditional Jensen since each queried index
is predictable and cells do not repeat.

Given the final transcript, let
$m_i(v)=\mathbb E[u_i\mid v,\mathcal F_B]$. The posterior column-spin
second moment bound and Cauchy–Schwarz give

$$
  \sum_j A_{ij}(B)^2
     =\|\mathbb E[v m_i(v)\mid\mathcal F_B]\|_2^2
     \le C_a\mathbb E[m_i(v)^2\mid\mathcal F_B].
$$

In the enlarged filtration revealing all $v$ initially, the posterior
row means start at zero. The conditional row laws factor given $v$
and each transcript. Only the queried row's mean changes at a step.
Its change is at most $C_K\beta$, by reweighting its distribution by
$1+y\tanh(\beta u_i v_j)$ and normalizing. Orthogonality of martingale
increments gives $\sum_i\mathbb E m_i(v)^2\le C_K B\beta^2$.
The divergence is therefore $O_{a,K}(B/q^2)$. Pinsker's inequality
and choosing $c_a$ small make the stopped TV arbitrarily small.
Removing the guard costs at most the two failure probabilities, whose
difference is bounded by the stopped TV. This proves the matrix claim.

### Reduction to the active binary population

Draw one matrix and use its $q$ rows as a population sampled uniformly
with replacement. A sign is represented by a complementary pair of
binary reports, with the plus member equal to $(1+Y_{ij})/2$. If $n$
is odd fix the extra report to zero. Every histogram is the same.
Row indices and the ability to request any row can be given away:
an algorithm with arbitrary access to matrix cells can simulate every
sequence of person-level queries by drawing the person indices itself.
Repeat visits to an already seen cell are free.

Under the null the maximum is at most $C/\sqrt n$ with probability
at least $0.99$ for an absolute $C$. Each scaled column on a fresh row
is a signed sum of $q$ independent fair signs with coefficients bounded
by one and constant term bounded by one. Its absolute first moment
is at most $1+\sqrt q$. The uniform deviation from averaging $q$
independent rows is $O(\sqrt q)$ in expectation by the full-record
contraction argument, then use Markov. Under the alternative the same
upper bound holds with a constant depending on $a,K$ by conditioning
on the column spins, since a row's sum has absolute conditional mean
at most $q\beta K^2$ given all its spins and conditional variance at most
$q$. The rows are independent given the column spins.

For the alternative lower bound divide the pairs into two groups of
sizes within one of $q/2$. Put the signs of the first group's column
spins on its pairs, and take their oriented products with the second
group as a cycle. Each terminal scaled absolute column equals
$|\sum_{j\ {\rm first}}\operatorname{sign}(v_j)Y_{ij}|$ in row $i$.
Its average is bounded below by

$$
       q^{-1}\sum_i\sum_{j\ {\rm first}}
              \operatorname{sign}(u_i v_j)Y_{ij}.
$$

Given the spins, this has variance at most one and mean at least
$(\beta/2)(q^{-1}\sum_i|u_i|)\sum_{j\ {\rm first}}|v_j|$
for large $q$. For $K\ge2$ both average magnitudes stay bounded away
from zero with high probability. Consequently $\Phi\ge c a/\sqrt n$
with probability tending to one, with absolute $c>0$.

Give these matrix rows zero outcomes. To include the common positive
optimum promise, add to both populations a fixed table with all pair
signs positive with probability $q^{-1/2}$ and give this table outcomes
attaining its $\Phi$. This table has the same histogram and constant
order $\Phi$ by the same cycle. The new $V$ is identical and of order
$1/\sqrt n$. The reference maximum is still at most $C'/\sqrt n$ and
the planted maximum at least $c'a/\sqrt n$ on the good events. The
planted upper bound verifies the promise. Choose $a$ large depending
on $L$ before choosing $K$ and the budget constant. Conditioning the
two priors on these events changes TV by at most the sum of the
exceptional probabilities. A successful estimator would contradict
the matrix testing result by producing a test of two disjoint
factor-$L$ intervals. This proves the claimed adaptive lower bound.

### Why preassigned binary depths lose another square root

For this lower bound take the same matrix population with probability
$q^{-1/2}$ per person, now placing the remaining mass on the fixed sparse
table with one yes answer and outcomes attaining its order-$1/n$
maximum. The matrix rows have zero outcomes. By the preceding bounds
and convexity the reference maximum is at most $C/n$ and the planted
maximum at least $ca/n$ on their respective good events. Again the
planted upper bound is $C_{a,K}/n$ and $V$ is identical in both worlds,
of order $1/n$.

Let $B$ be the sum of depths assigned before observations. Simulate the
whole design from matrix cell queries, sampling the mixture labels and
row indices as needed. The expected sum of depths assigned to matrix
people is $B/\sqrt q$, even for randomized allocations, since unused
slots are charged and the allocation is independent of the labels.
At $B\le c'_a q^{5/2}$ this sum exceeds $c_a q^2$ with arbitrarily
small probability by taking $c'_a$ small. Truncate the simulation in
that event and apply the matrix lower bound. This proves the necessary
cost $\Omega_L(n^{5/2})$ for both preassigned designs, including arbitrary
adaptive identity choices and interleaving. Taking $C_L n^{3/2}$ full
records proves sufficiency. In particular at fixed depth $k$ one needs
$\Omega_L(n^{5/2}/k)$ people, so retaining the optimal number of people
forces order $n$ depth in this class.
