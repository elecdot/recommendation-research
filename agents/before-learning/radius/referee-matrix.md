# Independent review of the adaptive matrix argument

25 December 2026. I reviewed [beyond-symmetry.md](beyond-symmetry.md),
Git blob `953bd0e55cdcd2488491d4800330e8a09da52176`, against the
[operational definition](paper.tex), [cycle reduction](geometry.tex)
and [allocation protocol](allocation.tex). The derivations below are my
checks and extensions. The finite experiment at the end uses independent
code.

**Verdict.** I found no counterexample to the adaptive lower bound. The
proof supports $\Omega_L(n^2)$ reads on a single known balanced binary
histogram and $\Omega_L(n^{5/2})$ with preassigned capacities on a known
mixture of histograms. The latter assumes that assignment to named people
precedes *all* their data and that unused capacity is charged. Merely
preannouncing a multiset of capacities and assigning the large ones after
screening would invalidate the argument.

The strongest step is controlling the posterior even when a few vertices
have nearly all their incident cells exposed. A result on a fixed query
graph cannot simply be applied conditional on the observed graph. The
nearest direct precursor is [He, Lemmas 6.3 and 7.5 and Remark 7.6](https://arxiv.org/pdf/2611.00682#page=30).
I give the precise overlap and an implication for the MAX-CUT question
below. A targeted search cannot establish priority.

## Which probability space is used?

Fix $a>0$ and a desired transcript TV bound $\delta>0$. Choose $K=K(a)$
sufficiently large **once**, then $c=c(a,K,\delta)$ sufficiently small,
then $q$ sufficiently large. The result concerns all predictable
strategies making at most $B\le cq^2$ distinct queries of one static
$q\times q$ matrix. It is uniform in the strategy, in the sense of a
supremum of probabilities. The simultaneous high-probability event
below is along each fixed strategy's realized trajectory. There need
be no single good matrix for every strategy.

Fix the independent tape and pad at early termination with a dummy
symbol. Under the null a fresh cell is a fair sign conditional on the
past. Under the plant, on a particular consistent branch the likelihood
is the product of just the conditional probabilities of the queried
signs. Choices, stops and revisits are deterministic given the preceding
history. This validates both the null martingales and the planted
posterior. Conditioning just on the *set* of queried cells would be
invalid. Already the identity of the second cell can reveal the first
answer.

### Noise bounds under the null

For a predictable sign sum $S_t=\sum_{s\le t}b_sY_s$, let
$V_t=\sum_{s\le t} b_s^2$. The exponential test supermartingale with
parameter $u/v$ crosses $\exp(u^2/(2v))$ on the positive event
$S_t\ge u,\ V_t\le v$. Use its negative companion for the other side.
This bounds the joint event at **any** time by $2e^{-u^2/(2v)}$,
including when the variance bound itself holds only on a selected
event. No conditioning on that event occurs.

For $x^\top Y_t y$ the squared weights sum to at most one. The full
net of size $9^{2q}$ gives $C\sqrt q$ for the operator norm. On the
supports of size at most $\lambda q$ on each side the log net size is
$O(\lambda\log(1/\lambda)q)$, allowing any smaller fixed multiple of
$\sqrt q$. For two low-degree supports split each vector at
$1/\sqrt{\lambda q}$. Use the sparse estimate for the two large
parts. For each term with $y$ spread and $x$ supported on low-degree
rows, $\sum_i x_i^2\sum_{j\sim i}y_j^2\le\gamma/\lambda$. Use the
transposed estimate if the spread part is on the other side. Net
centers for $x$ must remain on its candidate support and those for $y$
must retain the coordinate bound. The draft does both. First choose
$\lambda$ and the net mesh small enough, then take $\gamma$ small
enough for the union over all supports. The extension error uses the
full norm and requires no extra degree event.

The most delicate square estimate is valid. For a fixed row vector
$x$ of unit length let $Z_j$ and $Z_j^*$ be as in the draft. With fixed
signs $\sigma_j$ and nonnegative integer thresholds $r_j$, the increment
of the weighted sum of individually stopped processes at a query $(i,j)$
has coefficient
$r_j\sigma_j x_i\mathbf1\{\text{column }j\text{ has not crossed before this query}\}$.
It is predictable and spends total squared weight at most $\sum_j r_j^2$.
On simultaneous success the terminal sum is at least $\sum_j r_j^2$,
including overshoots. The stated integer union bound follows and
$(Z_j^*)^2\le 2\lfloor Z_j^*\rfloor^2+2$ handles rounding. For the
centered quadratic form the predictable variance proxy is at most
$4\sum_j (Z_j^*)^2$, using distinct cells again. Intersect the crossing
event with this upper bound and then add its failure probability.
The exponential tail at level $\varepsilon q/2$ beats the sparse-net
entropy for sufficiently small $\alpha$. The two sides of the bipartite
matrix suffice because its square is block diagonal. Independence of
the column maxima is unnecessary.

### Posterior on a good prefix

A tempting shortcut would be to assert global strong concavity of $F$.
For a single completely read row, the Hessian at zero has eigenvalue
$-1+a$, positive for $a>1$. Thus even this simple strategy can defeat
the shortcut. The marginalization in the draft is essential.

Here are explicit dependencies for the cancellation argument. Write
$D_H=\beta^2\operatorname{diag}(d_{H\to R})$, $Q=\beta M_{HR}$ and
$T=\|Q\|\le Ca$. Each mixed second derivative of the log-cosh
contribution has magnitude at most $2\beta^2K^2$ on an observed edge.
The matrix of all its off-diagonal entries therefore has norm at most
$2\sqrt{2c}\,a^2 K^2$. Its diagonal entries are nonpositive. Choose
$0<\xi<1/4$ small depending only on $a$. The following choices are
compatible.

* Choose $K\ge2$ so the truncated normal second moment is at least
  $1-\xi/3$. Choose $\varepsilon$ so $a\varepsilon\le\xi/2$ and
  $a^2\varepsilon\le\xi/2$.
* Shrink the noise thresholds $\gamma,\alpha$ until
  $\exp(-\gamma a^2 K^4/2)\ge1-\xi/3$ and $a^2\alpha\le\xi/2$.
* Take $2c\le\gamma\alpha$ and $2\sqrt{2c}\,a^2K^2\le\xi/2$.
  Shrink $c$ further for TV. For large $q$,
  $\operatorname{sech}^2(\beta K^2)\ge1-\xi$.

Now $|H|\le\alpha q$,
$F_{RR}\preceq-(1-\xi)I$, and $\|F_{HR}-Q\|\le\xi$.
Condition on all spins except a low-degree $z_j$. The even factor
from the observed edges lies between $\exp(-\gamma a^2K^4/2)$ and
one. The linear field may be large. Its effect on $|z_j|$ under this
even base measure is multiplication by an increasing hyperbolic
cosine. Two increasing real functions have nonnegative covariance,
as seen by taking an independent copy and multiplying the differences.
Thus the second moment is at least $(1-\xi/3)^2\ge1-\xi$, uniformly
in the other spins. Averaging gives the same bound conditional on
$z_H$.

The sparse square estimate and
$M_{HR}M_{RH}=(M^2)_{HH}-M_{HH}^2$ imply
$QQ^\top\preceq D_H+\xi I$. The diagonal correction from deleting
high neighbors is at most $a^2\alpha$. For unit $w$ on $H$ put
$b=w^\top D_Hw\in[0,a^2]$. Differentiation under the integral over the
fixed compact box and the conditional Poincaré inequality give the
following upper bound for the corresponding log marginal curvature,

$$
 -1+2\xi-(1-\xi)^2 b
 +\frac{b+\xi+2T\xi+\xi^2}{1-\xi}
 \ \le\ -1+\xi(4+3Ca+4a^2).
$$

Here the positive fraction bounds the conditional variance of the
directional score. The chosen range of $\xi$ gives the inequality,
and a further initial restriction makes the right side at most $-1/2$.
There is no dependence of $\xi$ on the eventual choice of $K$ or $q$.
The case of empty $H$ uses only the conditional estimate.

The box variance inequality is classical. The cosine expansion in
the draft justifies the required $H^2$ limit since the sum of squared
Laplacian eigenvalues times squared coefficients controls each mixed
derivative in the associated sine/cosine basis. A shorter alternative
for the smooth test functions here is to apply the Neumann inequality
on the convex subdomains $\sum_i(z_i/K)^{2r}<1$ and pass to the box
by bounded convergence as integer $r\to\infty$. The curvature lower
bound is unchanged on each subdomain. See [Kolesnikov and Milman,
Theorem 3.1(1), with dimension parameter infinity](https://arxiv.org/pdf/1310.2526#page=13).

### Two checks on the information bound

Let the guard stop immediately **after** a noise failure. A decision to
read at step $t$ is measurable at $t-1$. Under the plant, put
$A_t=\mathbb E[uv^\top\mid\mathcal F_t]$. For each cell $e$ let
$I_{te}$ be the indicator of actually reading it at $t$. Then

$$
 \sum_{t,e}\mathbb E[I_{te}A_{t-1,e}^2]
 \le\sum_{t,e}\mathbb E[I_{te}A_{B,e}^2]
 \le\mathbb E\|A_B\|_F^2.
$$

The first inequality is conditional Jensen with a predictable
multiplier. The second is pathwise distinctness. This step also
appears for binary labels in [He, proof of Lemma 7.5](https://arxiv.org/pdf/2611.00682#page=37).
The conditional mean at a fresh cell is $\beta A_{t-1,e}+O_K(\beta^3)$
and the divergence to a fair sign is at most its squared mean by the
chi-squared bound. Therefore the stopped divergence in the direction
plant to null is at most
$2\beta^2\mathbb E\|A_B\|_F^2+O_K(B\beta^6)$.

**Check by revealing column spins.** Conditional variance decomposition
and the gradient of the conditional mean in the draft give a bounded
posterior covariance on every good prefix. Global reversal makes this
a second moment bound. On the failing sign the density ratio to the
previous posterior is at most $\exp(2\beta K^2)\le2$, so the second
moment bound survives the stop. The enlarged filtration
$\sigma(v,\mathcal F_t)$ factors the posterior of the rows even on a
stopped branch. A single queried row mean changes by

$$
 \frac{y\operatorname{Cov}(u_i,\tanh(\beta u_i v_j)\mid v,\mathcal F_{t-1})}
 {1+y\mathbb E[\tanh(\beta u_i v_j)\mid v,\mathcal F_{t-1}]},
$$

whose magnitude is at most $2\beta K^3/(1-\beta K^2)$ for large $q$.
All others remain unchanged. The initial means vanish. Orthogonality
of these vector martingale increments gives
$\mathbb E\sum_i m_i(v)^2\le C_K B\beta^2$. Conditional Cauchy–Schwarz
against each unit projection of $v$ gives
$\mathbb E\|A_B\|_F^2\le C_{a,K}B\beta^2$. In particular no factor of
$q$ is lost. Revealing $v$ is an auxiliary calculation only. Revealing
it to the querying procedure would change the test.

**Independent proof using only good predecessors.** In fact, each good
posterior satisfies $\operatorname{Var}(g)\le C_a\mathbb E\|\nabla g\|^2$
for any smooth $g$. To see this, condition on $H$ and use

$$
 \nabla_H\mathbb E[g\mid z_H]
 =\mathbb E[\nabla_Hg\mid z_H]
 +\operatorname{Cov}(g,\nabla_H F\mid z_H).
$$

The norm of the covariance vector is at most
$C_a\sqrt{\operatorname{Var}(g\mid z_H)}$ by the directional score
bound above. Apply the marginal variance inequality, add the conditional
variance, and use the conditional inequality on $R$. This proves the
claim without global log concavity. Applied first to linear forms
and then to $g=u^\top Wv$ with $\|W\|_F=1$, reversal gives

$$
 \operatorname{Var}(u^\top Wv)
 \le C_a\mathbb E(\|Wv\|^2+\|W^\top u\|^2)\le C'_a.
$$

For $h=\tanh(\beta u_i v_j)$ the increment
$\langle W,A_t-A_{t-1}\rangle$ has the preceding covariance formula
with $u_i$ replaced by $u^\top Wv$ and conditioning on $\mathcal F_{t-1}$
alone. Since $\|h\|_\infty\le\beta K^2$, duality gives
$\|A_t-A_{t-1}\|_F\le C_{a,K}\beta$. Every queried step has a good
predecessor, including the last step before an early stop. Dummy steps
have zero increment. Orthogonality and $A_0=0$ yield the same result
directly. This proof avoids terminal covariance at a potentially bad
prefix and the enlarged filtration.

In both arguments stopped KL is $O_{a,K}(B/q^2)$. If stopped TV is
$\Delta$ and the null guard probability is $p_0$, the plant guard
probability is at most $p_0+\Delta$, by including the stop flag in the
transcript. Coupling each procedure to its own stopped version gives
raw TV at most $2\Delta+2p_0$. The null noise bounds give $p_0=o(1)$.
Pinsker and the final choice of $c$ suffice. No unproved transfer of
high probability from the null to the plant is needed.

A small extension makes the conditional **mean** exactly rank one.
Replace $\tanh(\beta u_i v_j)$ by $\beta u_i v_j$ for large $q$.
Both sign probabilities stay bounded away from zero. The conditional
per-cell KL between these alternatives is $O_K(\beta^6)$, hence
the entire matrix with the latent variables included has divergence
$O_{a,K}(q^{-1})$. Data processing transfers the TV bound with $o(1)$
loss. This argument requires fixed bounded spins.

## Reduction to the policy maximum

Write $d=\binom n2$, $n=2q$ or $2q+1$, and let $Y$ denote the matrix
in this section. On the empirical population of complementary pairs,
for a scaled feasible column $w$ the vector of scores before taking
absolute values is

$$
 -\tfrac12 w_{\rm extra}\mathbf1+Yb,\qquad
 b_j=(w_{j,+}-w_{j,-})/2,\quad \|b\|\le\sqrt q .
$$

Use zero extra coefficient when $n$ is even. This uses exactly the
zero-sum constraint from [geometry.tex](geometry.tex). Its average
absolute value is at most $1/2+\|Y\|_{\rm op}$. Consequently
$\Phi\le (n/(2d))(1/2+\|Y\|_{\rm op})$. Under the null a net gives
$\|Y\|_{\rm op}\le C\sqrt q$ with probability $1-e^{-\Omega(q)}$.
Given the spins, the same net and the bounded independent centered
variables give this bound for $Y-\mathbb E[Y\mid u,v]$ under the plant.
The conditional mean has Frobenius norm at most $q\beta K^2$. This
alternative to the empirical process calculation proves both upper
events with failure $o(1)$.

For the lower bound let $J$ be the first half of the pairs and let
$r=q-|J|$. Put $\operatorname{sign}(v_j)$ times the product of the two
member orientations on edges from pair $j\in J$ to a terminal pair,
extend by skew symmetry and divide by $d$. Each pair cancels in the
divergences. The $2r$ terminal columns alone give

$$
 \Phi\ge \frac{r}{d}\frac1q\sum_i
 \left|\sum_{j\in J}\operatorname{sign}(v_j)Y_{ij}\right|
 \ge \frac{r}{d}\frac1q\sum_i\sum_{j\in J}
 \operatorname{sign}(u_i v_j)Y_{ij}.
$$

Before the prefactor $r/d$, the last average has conditional variance
$\le |J|/q$ and conditional mean at least
$\tfrac12\beta(q^{-1}\sum_i|u_i|)\sum_{j\in J}|v_j|$. For $K\ge2$
the truncated absolute mean is bounded below by a positive numerical
constant. Thus $\Phi\ge c_0 a/\sqrt n$ with probability $1-o(1)$.
The witness can depend on the spins because the objective maximizes
over all cycles on each fixed induced population.

Draw the matrix **once**, fix its empirical row law, and then sample
people independently from that law. A matrix tester can draw row IDs,
simulate all queries and cache the cells. Generating a new matrix per
person would destroy the proof. The common deterministic component
with all pair signs positive has constant-order $\Phi$ by the same
cycle with all coefficients positive in group orientation. At weight
$q^{-1/2}$ it gives both worlds the identical $V=q^{-1/2}\Phi(x_*)$,
since only this component contributes to the signed objective. Here
$\Phi(x_*)$ denotes the value at a point mass. A coincident report row
in the random matrix causes no problem because the model permits
random outcomes conditional on that row. The reference upper bound
and planted lower bound remain separated by more than $L^2$ after
choosing $a$ large. The planted upper bound ensures a fixed positive
promise constant. One may condition both priors on their good events
at total TV cost $o(1)$.

For the preassigned design, the fixed sparse row has $\Phi\asymp1/n$
and the balanced component now has mass $q^{-1/2}$. All needed
outcomes can be simulated without extra matrix access. Conditional on
the allocation tape the expected sum of reserved depths on balanced
people is $\sum_i k_i/\sqrt q\le B/\sqrt q$. At
$B\le c' q^{5/2}$ the chance of exceeding $cq^2$ is at most $c'/c$.
Stopping this simulation on overflow costs at most $2c'/c$ in the
two-world comparison. Adding this to $1/8+o(1)$ leaves a strict margin
below the required $1/3$ for sufficiently small $c'$. This argument
allows interleaving and adaptive choice of identities within the paid
capacities. Knowing the histogram **law** is harmless. Revealing every
person's histogram before assignment would be a different protocol.

## What the closest sources already imply

**Direct overlap.** [He, Sections 5–7](https://arxiv.org/pdf/2611.00682#page=27)
studies fair signs versus signs of conditional mean $\rho\sigma_i\sigma_j$
on pairs with independent hidden Rademacher labels. This source already
implies the *nonadaptive* matrix rate here. Restrict to the cross edges
of two prescribed halves of size $q$. Draw independent absolute
truncated-normal magnitudes $r_i,s_j$ and take
$\rho=aK^2/\sqrt q<1$. Multiply each fresh answer by a private sign
of conditional mean $\tanh(\beta r_i s_j)/\rho$, independently given
the magnitudes. This produces exactly the two matrix laws. The private
signs and magnitudes are hidden from the simulated tester. For $B$
queries the parameter in [Lemma 6.3](https://arxiv.org/pdf/2611.00682#page=30)
is $e\rho^2\sqrt B$, so $B\le c q^2$ gives arbitrarily small TV on a
fixed query graph for small $c$. The same simulation applies to
[the adaptive Lemma 7.5](https://arxiv.org/pdf/2611.00682#page=37).
Its bound contains $B^2\rho^6$ and reaches order $q^{3/2}$ in this
scaling. The stronger $q^2$ result here uses additional posterior
control for a different planted law. This direction of simulation
does **not** prove the stronger bound for his Rademacher law. His
[Remark 7.6](https://arxiv.org/pdf/2611.00682#page=39) explicitly
identifies the loss from allowing arbitrary posterior distributions.

**Other related models.**

* [Rácz and Schiffer, Theorem 1 and Section 3](https://arxiv.org/pdf/1903.12050#page=2)
  address adaptive probing of a planted clique. Their lower bound
  exploits the chance of missing the planted pairs. Here a signal
  is present on almost every cell and its individual marginal is fair.
* [Huleihel, Mazumdar and Pal, Theorem 3(1)](https://www.jmlr.org/papers/volume25/22-0395/22-0395.pdf#page=5)
  expressly state a nonadaptive lower bound despite broad language
  about adaptivity in the abstract. [Definition 5 and Problem 2](https://www.jmlr.org/papers/volume25/22-0395/22-0395.pdf#page=8)
  use a distinguished submatrix with a different entry law.
  [Huleihel's later Theorem 2](https://arxiv.org/pdf/2607.17118#page=9)
  also assumes a predetermined query set.
* [Abbe and Boix, Definitions 2.1–2.3 and Theorem 3.6](https://arxiv.org/pdf/1806.03227#page=5)
  bound information on binary spins via percolation for a graphical
  channel. Answer-dependent selection of the graph would require a
  separate justification. [Jung, Chung and Lee, Section 1](https://proceedings.mlr.press/v139/jung21a/jung21a.pdf#page=1)
  treat detection in fully observed additive and multiplicative
  rectangular spike models.
* [Li and Woodruff, Theorem 4](https://arxiv.org/pdf/2202.09797#page=5)
  already obtain the inverse fourth power of spike strength for a fixed
  linear sketch of Gaussian noise plus Gaussian outer products. Their
  measurements can mix entries. [Kacham and Woodruff](https://arxiv.org/pdf/2311.17281#page=1)
  study round complexity of adaptive linear sensing for recovery.
  Neither result gives the unlimited-round sign-cell testing claim.
* [Menand, Waingarten and Woodruff, Theorem 2 and Section 6](https://arxiv.org/pdf/2612.02178#page=4)
  give adaptive lower bounds for learning all eigenvalues with error
  proportional to the Frobenius norm. Their hidden blocks require
  finding many different parts. Their discussion explicitly separates
  the bounded-entry additive-error setting.

### A consequence for the closest comparator

The matrix lemma has a direct implication for
[He, Theorems 4.1, 6.1 and 7.1](https://arxiv.org/pdf/2611.00682#page=3).
Here is my reduction. It gives an **adaptive** $\Omega(\epsilon^{-4})$
lower bound for the MAX-CUT *value* to additive error $\epsilon N^2$
on simple undirected $N$-vertex graphs for $N\ge\lceil\epsilon^{-2}\rceil$.
It uses his problem definition and the draft's matrix lemma. The
argument below does not require a new theorem for discrete spins.

Set $q=\lfloor\epsilon^{-2}/2\rfloor$ and begin with $2q$ vertices in
two halves. Supply independent fair edges within each half, and put
an edge across the halves precisely when $Y_{ij}=-1$. Cache every
answer. Under the null each cut has mean at most $q^2/2$. Hoeffding
and a union bound over at most $2^{2q}$ cuts give maximum at most
$q^2/2+Cq^{3/2}$ with probability $1-o(1)$ for an absolute $C$.
Under the plant use the cut by the signs of all $2q$ spins. If $N_+$
and $N_-$ count these signs, the conditional mean is

$$
 \frac{N_+N_-}{2}
 +\frac12\sum_{i,j:\,u_i v_j<0}\tanh(\beta|u_i v_j|).
$$

The first term is $q^2/2-o(q^{3/2})$ with high probability, since
$N_+-q$ has variance $q/2$. The sum of $|u_i v_j|$ over opposite signs
is at least a numerical constant times $q^2$ with high probability,
by splitting the two products of sums according to sign and applying
the law of large numbers. The added term is at least $c_1 a q^{3/2}$
for an absolute $c_1>0$ and all sufficiently large $q$. Conditional
variance of the cut size is $O(q^2)$. Choose the fixed $a$ large
enough for a gap exceeding $40q^{3/2}$ with probability $1-o(1)$.

For arbitrary $N$ in the stated range, replace each vertex by
$h=\lfloor N/(2q)\rfloor$ mutually nonadjacent copies with identical neighbors
and put isolated vertices in the remaining positions. Each base edge
becomes a complete bipartite block. The optimum scales by exactly
$h^2$. A constant side for each set of copies attains this, and
choosing a random representative of each set takes any cut to a base
cut of expected size equal to its size divided by $h^2$. Since
$h\ge N/(4q)$,
$2\epsilon N^2/h^2\le32\epsilon q^2<40q^{3/2}$. An accurate value
estimate therefore distinguishes the two matrix laws with TV at least
$1/3-o(1)$. Each graph query uses at most one matrix query, giving
the claimed lower bound. It matches the order of [the nonadaptive
upper bound in He's preprint](https://arxiv.org/pdf/2611.00682#page=17).
I have not independently refereed that upper bound. These comparisons
support a narrower novelty claim about fully adaptive testing and its
consequences, subject to checking later work before publication.

## Checks on the accompanying statistical bounds

### Full records

The omitted color may be chosen separately on every table. After
contracting with a cycle, any determinant column of constants vanishes.
The centered color columns sum to zero and changing the omitted color
therefore introduces just the orientation sign. Exactly $W=A/s_b$
transversals then survive in the uncentered minor vector $z$.
Symmetrization and contraction, followed by the $\ell_1$ to $\ell_2$
bound in $\binom np$ dimensions, give the stated expected error.
Dividing by the symmetrization lower bound yields order at most

$$
 \frac{\sqrt{D\,\mathbb E W/N}}{\mathbb E\sqrt W}.
$$

Here $D\asymp_m n^p$. Since $\mathbb E W\lesssim_m
\sqrt D\,\mathbb E\sqrt W$ and $\mathbb E\sqrt W\ge1$, the claimed
$D^{3/2}$ people suffice. A fixed histogram gives the $D$ upper bound.
For the adaptive estimator, weighting by $1/f$ on the accepted law
has squared vector norm $n/s_b\le m$. Hitting $b$ acceptances leaves
the accepted observations independent with law proportional to $fP$.
Instead of conditioning on meeting the cost cutoff, couple the ideal
procedure to the cutoff procedure and charge the abort probability.
This gives the stated total upper bound.

I also checked the full-record lower argument. Under the reference,
one-sided block appearances annihilate a cross moment by centering
or by a within-block swap. There are $O_m(n^p)$ potentially nonzero
terms even with the fixed extras. The independent tie coins make the
probe signs fair. Their conditional mean differences have determinant
factor $(2/(m-1))^p/m$. With the tilt, conditional on the entire sign
table the blocks retain their original conditional laws. In the
two-table central limit argument the four cross covariances are
multiples of the overlap $\rho$. The product $|U_\theta(S)U_\theta(S')|$
has uniformly bounded second moment
by the marginal fourth moments, which suffices for convergence of its
mean with bounded multipliers.

The normalization term in the likelihood calculation is important.
For $a=h-1$, independent Gaussian parameters and
$g(t)=\mathbb E[a(G)a(G_t)]$ at correlation $t$, the derivative
identities give $g(0)=g'(0)=0$ and $|g''|\le\|a''\|_\infty^2$.
Thus the raw term's squared gradient has mean bounded by a constant
times $\mathbb E|\rho|^4\le 3^p/D^2$. The product of the two mean
corrections contributes $O(D^{-2})$ by independence and
$\mathbb E\rho^2=1/D$. The operator norm estimate on the Hessian
uses only isotropy. Applying the rotation bound twice gives
$\|B\|_r\lesssim_{m,h}r/D$ as claimed. This verifies the exponential
moment for sufficiently small fixed multiples of $D$, with the $r=1$
term controlled by $r=2$. Conditioning on the large-value event should
come **after** bounding the unconditioned prior TV, as in the draft.

**Strengthening for the dense case.** The same-histogram $D$ lower bound
can include common positive $V\gtrsim_{m,L}\Phi$. Add a common point
mass of weight $D^{-1/2}$ to both dense laws. Give it their exact
balanced histogram and outcomes attaining its maximum. To see that
such a table has constant-order $\Phi$, take
$r=\lfloor n/(4m^2)\rfloor$ disjoint pairs with reports $(a,0)$ for
each color $a=1,\ldots,p$ and $r$ further disjoint terminal pairs.
All counts fit for large $n$. In the oriented-pair cycle with all
block signs positive each terminal scaled absolute score is $r^p$,
so $\Phi\ge r^{p+1}/d\gtrsim_m1$. All other outcomes are zero.
The new $V$ is identical under both hypotheses and of order
$D^{-1/2}\asymp_m(n/d)\sqrt D$. The common term only changes the
reference upper bound by a fixed factor, so choose the tilt threshold
accordingly. Simulating the common rows independently can only reduce
TV. This strengthens the promise without changing the histogram or
sample order.

### Binary Bernstein estimator

The circulation integrality argument is needed to obtain the finite
class of columns. After imposing zero row sums, any nonintegral
support would contain a cycle allowing opposite perturbations.
The maximum of the convex score is attained at a vertex. The angular
kernel produces a polynomial of degree at most $2(l-1)$ per variable.
Taylor's bound is valid at both endpoints since
$u(a-u)\le n\min(s_0,s_1)$ for any plus group with yes count $u$.

For coefficient extraction the term
$R_t(u)^b P(z_t(u),\cdot)$ after expanding in the Bernstein basis
contains $\binom bi t^i(1-t)^{b-i}e^{\mathrm i i u}$ multiplying the
$i$th coefficient. The possible pole cancels because the degree does
not exceed $b$. The angle identities follow from
$|\sin((\alpha+\mathrm i\beta)/2)|^2
=(\cosh\beta-\cos\alpha)/2$ and the corresponding cosine formula.
The real angle displacement is $O(|\beta|)$ even near the endpoints
by $|\cos r-\cos s|\ge 2|r-s|^2/\pi^2$ on $[0,\pi]$. Continuing
the **kernel**, while keeping the absolute value on real arguments,
is legitimate. The factors $l|\beta|$ and $(l|\beta|)^2$ from the
first two translated moments are absorbed by enlarging the exponential.
For $b\ge C l$ one half-power $|R_t|^{b/2}$ pays that exponential
up to $e^{O(l^2/b)}$. The second half-power gives a Gaussian integral
of order at most $(1+b t(1-t))^{-1/2}$, which is canceled by the
binomial mode probability. This validates (1), including $t=0,1$.

Given the table and pilot the two lists give independent binomials
for any fixed column. There is no need for independence between
columns. In the first term the expected squared norm of the
concatenated count vector conditional on the pilot and table is
$2R(1+(n-1)/b)$ by summing the multinomial second moments. For the
remainder the envelope has second moment
$O_L(e^{C_Ln/k}\mathbb E r)$, absorbing additive constants by activity.
The logarithm of the class size is $O(n)$. The resulting error relative
to $\mathbb E\sqrt r$ goes to a sufficiently small constant at the
stated upper sample size. This verifies sufficiency and still leaves
the stated intermediate-depth gap.

The individual absolute-difference target and paired binomial experiment
already appear in [Vinayak, Kong and Kakade, especially Lemma B.3](https://arxiv.org/pdf/1911.12568#page=19).
Their bound controls all coefficients by a global maximum. The need
for square-root-local pointwise error for $|x-y|$ appears in
[Jiao, Han and Weissman, Eqs. (39)–(41) and Remark 2](https://arxiv.org/pdf/1705.00807#page=6).
Here (1) bounds the localized **coefficient residual**, and a common
pilot sample permits uniform control over feasible columns.

**Why the exponential in this particular inversion matters.** Let
$r_l=2(l-1)$ and $M=\max|B_{ij}|$. The trigonometric function being
smoothed is $|\sin((\alpha+\gamma)/2)\sin((\alpha-\gamma)/2)|$.
The Fourier coefficient of $|\sin x|$ at frequency $2h$ is
$(2/\pi)/(1-4h^2)$ by direct integration. Thus before smoothing the
coefficient at $(r_l,r_l)$ has magnitude $\asymp l^{-2}$.
The normalized fourth-power kernel has Fourier multiplier
$\asymp l^{-3}$ at its highest frequency, since the unnormalized
weights convolve the two triangles $(l-|j|)_+$. After both smoothings
the coefficient still has magnitude $\asymp l^{-8}$. Shift both
angles down by $\mathrm i y$ for $y>0$. The Bernstein expansion on
these contours has modulus at most $M\cosh^{2b}y$. Extract the same
coefficient and use $y=r_l/b$ to obtain

$$
 c l^{-8}\le M e^{-2r_l y}\cosh^{2b} y
 \le M e^{-r_l^2/b}.
$$

Large coefficients are therefore intrinsic to this precise polynomial
when $l^2/b$ dominates $\log l$. This does not supply a lower bound
on the minimax sample size or on other estimators.

## Independent finite checks

I used the root uv project at `4d58253`, lockfile blob
`fc54caba6cff1bd7173dca05a7a06391e0fdcfae`, CPython 3.12.16 and NumPy
2.5.5. The program below fixes all inputs and enumerates all branches.
There is no fitted model, split or random seed.

* For the $3\times3$ matrix example with eight adaptive queries, I
  replaced the continuous prior by a four-point quadrature distribution
  on each spin. The stopped tree had 222 leaves versus 256 without
  the guard. Guard probabilities were $0.25$ and $0.25059815$.
  Stopped and raw TV were $0.00077191$ and $0.00082271$. Chain KL,
  row martingale energy, and the unchanged means of the unqueried
  rows checked within $10^{-11}$. The finite exercise checks the
  filtration identities. The asymptotic curvature argument needs the
  continuous prior.
* The Bernstein check independently computes the smoothed Fourier
  series and raises each Chebyshev term to degree $b$. At $l=16$
  the largest residual divided by
  $(\sqrt t+\sqrt s)/l+1/l^2$ was approximately $3.80\cdot10^6$,
  $1.069$ and $1.002$ at $b=32,64,128$. The smallest degree deliberately
  stresses the inversion. The reconstructed polynomial agreed with
  the direct Chebyshev evaluation to $10^{-10}$ on the test grid.
  This finite check gives no general numerical stability guarantee.

Run from the repository root.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
doc=agents/before-learning/radius/referee-matrix.md
sed -n '/^~~~python$/,/^~~~$/p' "$doc" | sed '1d;$d' | taskset --cpu-list 2,3 uv run --locked --offline python -W error -
~~~

<details>
<summary>Independent check program</summary>

~~~python
"""Exhaustive consistency check. All input laws are finite."""
from itertools import product
from math import comb, log, pi
import sys
import numpy as np

print(sys.version.split()[0], np.__version__)
q, B, beta = 3, 8, 0.23
x, w = np.polynomial.legendre.leggauss(4)
x = 2*x
w *= np.exp(-x*x/2)
w /= w.sum()
a = np.array(list(product(range(4), repeat=q)))
G, p = x[a], w[a].prod(axis=1)
prior = np.outer(p,p)
D = [np.tanh(beta*np.outer(G[:,i],G[:,j])) for i,j in np.ndindex(q,q)]


def tree(guard):
    z = dict(leaves=0, p=0., h0=0., h1=0., tv=0., kl=0., chain=0.,
             old=0., new=0., var=0., energy=0., delta=0., cov=0.)
    y = np.zeros((q,q))

    def visit(P, path):
        t, mass = len(path), P.sum()
        m = (P.T @ G) / P.sum(0)[:, None]
        A = G.T @ P @ G / mass
        hit = guard and t < B and np.linalg.norm(y, ord=2) > 2.32
        if t == B or hit:
            z["leaves"] += 1
            z["p"] += mass
            z["tv"] += abs(mass-2.**-t)/2
            z["kl"] += mass*log(mass*2**t)
            z["h0"] += hit*2.**-t
            z["h1"] += hit*mass
            z["new"] += mass*np.sum((A*y)**2)
            C = np.linalg.eigvalsh((G.T*P.sum(0)) @ G / mass)[-1]
            z["cov"] = max(z["cov"], C)
            energy = (m*m).sum(1) @ P.sum(0)
            z["energy"] += energy
            assert mass*np.sum(A*A) <= C*energy + 1e-12
            return
        free = np.flatnonzero(y == 0.)
        e = free[(int("0"+path, 2) + 2*t) % len(free)]
        i,j = divmod(int(e), q)
        z["old"] += mass*A[i,j]**2
        for b in (0,1):
            y[i,j] = 2*b-1
            H = P*(1+y[i,j]*D[e])/2
            z["chain"] += H.sum()*log(2*H.sum()/mass)
            diff = (H.T @ G) / H.sum(0)[:, None] - m
            z["var"] += (diff*diff).sum(1) @ H.sum(0)
            z["delta"] = max(z["delta"], np.max(np.abs(np.delete(diff,i,axis=1))))
            visit(H, path+str(b))
        y[i,j] = 0.

    visit(prior, "")
    assert max(abs(z["p"]-1), abs(z["chain"]-z["kl"]), z["delta"],
               abs(z["var"]-z["energy"]), z["old"]-z["new"]) < 1e-11
    print(guard, {k:round(float(v),10) for k,v in z.items()})
    return z


raw, stopped = tree(False), tree(True)
assert 0 < stopped["h0"] < 1
assert abs(raw["tv"]-stopped["tv"]) <= stopped["h0"]+stopped["h1"]
assert abs(stopped["h0"]-stopped["h1"]) <= stopped["tv"]+1e-12



def coefficients(l,b):
    # Integer Fourier weights of the fourth-power sine kernel.
    d = 2*(l-1)
    line = l - np.abs(np.arange(1-l, l))
    a = np.convolve(line, line)[d:]
    h = a / a[0]
    h[1:] *= 2
    j,k = np.indices((d+1,d+1))
    C = np.zeros((d+1,d+1))
    keep = (j+k)%2 == 0
    C[keep] = (2/pi)**2 / ((1-(j+k)**2)*(1-(j-k)**2))[keep]
    C *= np.outer(h,h)
    # Degree elevation of T_j(1-2x), with exact integer cancellation.
    H = np.array([[sum((-1)**s*comb(2*r,2*s)*comb(b-r,i-s)
                       for s in range(min(r,i)+1)) / comb(b,i)
                   for r in range(d+1)] for i in range(b+1)])
    B = H @ C @ H.T
    grid = np.array([0., 1/(b*b), 0.5, 2/3, 1.])
    L = np.array([[comb(b,i)*x**i*(1-x)**(b-i)
                   for i in range(b+1)] for x in grid])
    T = np.polynomial.chebyshev.chebvander(1-2*grid,d)
    assert np.max(np.abs(L @ B @ L.T - T @ C @ T.T)) < 1e-10
    x = np.arange(b+1)/b
    s = (np.sqrt(x)[:,None]+np.sqrt(x))/l+1/l**2
    ratio = np.abs(B-np.abs(x[:,None]-x))/s
    print(l, b, B[0,0], ratio.max(), np.unravel_index(ratio.argmax(),ratio.shape))


for ell in (4,8,16):
    for degree in (2*ell, 4*ell, 8*ell):
        coefficients(ell, degree)
~~~

</details>
