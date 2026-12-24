# Dense CSP sampling with a growing alphabet

25 December 2026 · Research note · [Revised manuscript](../sampling/paper.pdf)

The reviewed version had SHA-256 prefix 2b1f497b082d. Section 8 below now
uses the original paper's sampling normalization, following the two
independent [width](referee-alphabet.md) and [free-game](referee-freegames.md)
reviews. The revised manuscript uses a simpler finite-population lower
bound in Section 9. Its equation (23) is consequently a different
second moment.

**Claim.** A uniform sample of
\[
 s=\min\{n,\lceil C r^5\log^2(2q)/\varepsilon^2\rceil\}
\]
vertices without replacement suffices for additive error
\(\varepsilon\) with probability at least \(2/3\). The estimator
optimizes the induced instance. There is no logarithm of
\(1/\varepsilon\) in the bound. I use bounded tables on
ordered tuples of **distinct** vertices and divide by the number of
vertices to the power \(r\). This is the convention of
[Bernasconi et al., Definition 2.1](https://arxiv.org/pdf/2608.00203#page=7).
An unordered table can be symmetrized across its orderings, with the
appropriate normalization. Every occurrence of a vertex uses its one
label. The time needed to solve the sampled instance can be exponential.

This would answer the joint dependence question of
[Bei and Wu, §8](https://arxiv.org/pdf/2611.03468#page=32).
Their [Theorem 3](https://arxiv.org/pdf/2611.03468#page=6) gives the
optimal accuracy exponent for fixed arity and alphabet.
[Bernasconi et al., Theorem 3.3](https://arxiv.org/pdf/2608.00203#page=9)
bound the difference of expected optima with sample size of order
\(r^{12}\varepsilon^{-6}\log^2(qr^2/\varepsilon)\) under a lower bound
on \(n\). Section 9 gives a lower bound of
\(\Omega(r\varepsilon^{-2}\log^2 q)\), even for algorithms
that choose vertices adaptively. Thus the alphabet and accuracy
powers match for every fixed \(r\ge2\), \(q\ge2\), while the
arity exponent remains open.

Section 8 also identifies a problem in two older statements.
The **single** logarithm in
[Barak et al., Theorems 4.1 and 8.2](https://arxiv.org/pdf/0911.5526#page=20)
and [Aaronson et al., Theorem 45](https://arxiv.org/pdf/1401.6848#page=33)
cannot hold uniformly as printed for a growing alphabet. The
free-game obstruction has an exact finite formula in (21).

The argument below uses a comparison by support functions as in
[Bei and Wu, §§3–4](https://arxiv.org/pdf/2611.03468#page=14) and
[the local sampling review](referee-sampling.md). The main change is a
bound for the Rademacher average of a maximum of linear forms.
Section 1 reduces the application to that bound. Sections 2–7 prove
it. Section 8 gives an explicit sampling obstruction, §9 proves
the lower bound for arbitrary vertex inspections, and §10 discusses
scope.

## 1. Reduction to a maximum of linear forms

**Width lemma.** Let \(I,J\) be finite, \(\nu\) a probability on \(J\),
\(A_{iajb}\in[-1,1]\), \(a\in[u]\), \(b\in[v]\). Put
\[
 (Tz)_{ia}=\sum_j\nu_j\sum_b A_{iajb}z_{jb},\qquad
 f_i(z)=\max_a(Tz)_{ia}.
\]
For independent fair signs \(\xi_i\) and real \(c_i\),
\[
 \mathbb E\sup_{z\in\prod_j\Delta_v}
       \sum_i c_i\xi_i f_i(z)
 \ \le\ C \log(2uv)\|c\|_2 .                         \tag{1}
\]
There is one simplex per column. The cost is independent of the
number of columns, their probabilities and the number of rows.

**Sampling theorem.** Allow \(d\) tables per tuple with entries in
\([-1,1]\), assigning zero to missing tuples. For a vertex set \(U\)
let \(\mathcal V(U)\) consist of all \(d\) payoffs attained by
assigning each vertex a distribution on \([q]\) and using independent
labels at distinct vertices, taking expectations over the labels.
Distances between payoff vectors use the maximum norm. For \(S\)
a uniform \(s\)-subset of \([n]\),
\[
 \mathbb E\,d_H(\mathcal V(S),\mathcal V([n]))
 \le C r^{3/2}\log(4d q^r)\sqrt{1/s-1/n}.             \tag{2}
\]
For \(d=1\) the maximum is attained integrally by multiaffinity.
Thus (2) bounds the **expected absolute error** of the integral
optimum. Markov's inequality gives the stated sample bound.

*Proof from (1).* Start with \(m\) vertices and thin uniformly to
\(l\le m\), where \(m/l\le 1+2/r\). Write \(w_i=1/m\) and
\(w'_i=\mathbf 1_{\{i\in S\}}/l\). Put
\(Z_w=\prod_i w_i\Delta_q\). The payoff map \(F(y)\) is the sum of
the multilinear tables over all ordered distinct tuples, applied to
their respective rows of \(y\). Its image on \(Z_w\) is the full
fractional payoff set.

Index a block \(j\) by a slot and a choice of the other \(r-1\)
vertices in order. We may include repeated vertices by using zero
tables. Let \((By)_j\) be the table on the other labels and \(d\)
outputs obtained by summing over the missing vertex \(i\) and its
label \(a\) against \(y_{ia}\). For \(y\in Z_w,y'\in Z_{w'}\),
differentiating on the segment between them gives
\[
 \|F(y')-F(y)\|_\infty
 \le l^{1-r}\sum_j\|(B(y'-y))_j\|_\infty .
\]
Indeed all other factors are nonnegative with row sums at most
\(1/l\), and the differentiated row is summed before taking norms.
The two convex compact images under \(B\) can therefore be compared
in the norm on the right. Their Hausdorff distance equals the
supremum of the absolute support difference over directions having
blockwise \(\ell_1\) norms at most \(l^{1-r}\). This follows by
testing each of the two inclusions in the other set plus a norm
ball by separation. A direction in each block is a convex combination
of scaled signed coordinate vectors. The support on \(BZ_w\)
maximizes a linear function separately at each vertex. Consequently
the support difference has the form
\[
 r(m/l)^{r-1}\sum_i (w'_i-w_i) f_i(z)
\]
with exactly the class of (1), \(u=q,\ v=2d q^{r-1}\), and uniform
column weights on \(r m^{r-1}\) blocks. The prefactor is at most
\(e^2r\). In particular zero is an available score vector.

Replace \(w\) by an independent copy of \(w'\) by Jensen.
Conditional on the union and intersection of the two subsets, pair
the \(2k\) vertices of their symmetric difference by a uniform
matching. Orient each pair independently to obtain the two sides.
This generates the conditional law by symmetry. Split the sign
process into its two lists of \(k\) vertices, using (1) on each.
Absolute values cost at most a factor two by sign symmetry and
availability of zero. Since \(\mathbb E k=l(1-l/m)\), this proves
the one-step bound
\[
 C r\log(4d q^r)\sqrt{1/l-1/m}.
\]

For \(s\ge r\), build sizes from \(s\) up to \(n\) with next size
\(\min\{n,l+\lceil l/r\rceil\}\), then take nested uniform subsets
in reverse order. The sum of the square roots of the reciprocal
differences is \(O(\sqrt r\sqrt{1/s-1/n})\). For \(n<2s\) this
follows by Cauchy–Schwarz over \(O(r)\) steps. Otherwise each term
is at most \(\sqrt{2/(rl)}\), with the \(l\)'s growing geometrically
at ratio at least \(1+1/r\) before the final truncation.
Use the triangle inequality. For \(s<r\) and \(s<n\), the bound
follows from diameter two and \(1/s-1/n\ge1/(s(s+1))\).
At \(s=n\) the sets coincide. This proves (2).

## 2. Proof strategy for the width lemma

The two logarithms that matter are the entropies of a column
choice and a winning row label. We reveal information about both
through a nested sequence of partitions. At each step we charge
changes of the two conditional distributions to their entropy drops.
To make that charge summable, we need conditional approximations
of the scores whose errors have exponential tails. The main tools
are a bound on how much the leading singular values of a weighted
matrix can decrease under refinement (§3) and a split between
small and large changes in column probabilities (§§5–6).

Normalize \(\sum_i c_i^2=1\), delete zero weights and absorb signs
into the \(\xi_i\). Write \(\mu_i=c_i^2\) and
\(\|g\|_H^2=\sum_i\mu_i g_i^2\). Use \(\mathbb E_i\) for a
\(\mu\)-average and \(\mathbb E\) for expectation over the signs.
Write \(P_p h=(\sum_a p_{ia}h_{ia})_i\).
For every sign vector choose a maximizer \(Z\) in (1). It exists by
compactness. Choose \(Y_i\) as a one-hot vector attaining the terminal
maximum in row \(i\), breaking ties in index order. Thus
\(f(Z)=P_Y TZ\). Both random arrays have finite support. Put
\[
 L=\log(2uv),\qquad k_t=2^t \ (t\ge0),\qquad
 N=\min\{t:k_t\ge |I|\}.
\]
Constants \(C\) in the proof are absolute and may change.

### 2.1 A local optimality argument

Use nested finite partitions (a filtration) \(\mathcal G_t\) of the
sign space. Require \(\mathcal G_{-1}\) to be trivial,
\(\mathcal G_N\) to reveal all the signs, and
\[
 \log|\mathcal G_t|\le C_* k_t\quad(0\le t\le N).              \tag{3}
\]
Vertical bars count positive-probability atoms. The constant \(C_*\)
is taken sufficiently large below. Write
\[
 M_t=\mathbb E[Z\mid\mathcal G_t],\qquad
 p_t=\mathbb E[Y\mid\mathcal G_t],\qquad
 V_t=\mathbb E[f(Z)\mid\mathcal G_t]-P_{p_t}TM_t.
\]
Conditional Jensen gives, coordinatewise,
\[
 0\le f(M_t)-P_{p_t}TM_t\le V_t,\qquad V_N=0.
\]
Write \(D_t=\mathbb E\|f(M_{t+1})-f(M_t)\|_H\) and
\(v_t=\mathbb E\|V_t\|_H\). Among all admissible filtrations choose
one minimizing
\[
 \sum_{t=0}^{N-1}\sqrt{k_t}(D_t+16v_t).                      \tag{4}
\]
There are finitely many choices and revealing nothing until \(N\)
is admissible.

For each \(0\le t<N\) we will regroup the atoms of
\(\mathcal G_{t+1}\) inside each atom of \(\mathcal G_{t-1}\).
Only level \(t\) changes. The cost of describing a conditional
probability will be controlled by the entropy drop across these
two steps. A longer look ahead could charge the same entropy many
times.

Denote the quantities under this single change by primes. Set
\[
 U_t=M_{t+1}-M'_t,\qquad
 E_t=\mathbb E\big[\|P_{p_{t+1}}TU_t\|_H+
                       \|P_{p'_t}TU_t\|_H\big].
\]
Our task is to exhibit a replacement \(\mathcal G'_t\) for each
\(t\) satisfying (3), nested between its two neighbors, such that
\[
                 \sum_{t=0}^{N-1}\sqrt{k_t}\,E_t\le C L .     \tag{5}
\]
Replacements for different \(t\) need not be mutually compatible.

To see sufficiency, let \(\mathbb E'_t\) denote conditioning on
\(\mathcal G'_t\). Expand the conditional product to obtain
\[
 V'_t=\mathbb E'_t[V_{t+1}+P_{p_{t+1}-p'_t}TU_t].
\]
This gives \(v'_t\le v_{t+1}+E_t\).
Comparing with feasible row probabilities \(p'_t,p_{t+1}\) yields
\[
 P_{p'_t}TU_t-V'_t
 \le f(M_{t+1})-f(M'_t)
 \le P_{p_{t+1}}TU_t+V_{t+1}.
\]
Consequently \(D'_t\le E_t+v'_t+v_{t+1}\le2E_t+2v_{t+1}\).
By the triangle inequality \(D'_{t-1}\le D_{t-1}+D_t+D'_t\)
when \(t>0\). No other terms in (4) change. With \(c=1/\sqrt2\),
optimality gives, also at \(t=0\),
\[
 (1-c)D_t+16v_t\le (1+c)D'_t+16v'_t .
\]
Multiply by \(\sqrt{k_t}\) and sum. The terms involving \(v_{t+1}\)
on the right are absorbed on the left since \(c[16+2(1+c)]<16\).
Thus (5) bounds (4) by \(C L\).

For a vector \(g\) determined by a partition of size at most
\(\exp(C_0 k)\), with \(\|g\|_H\le2\),
\[
 \mathbb E\left|\sum_i c_i\xi_i g_i\right|
 \le C\sqrt k\,\mathbb E\|g\|_H+C e^{-k}\quad(k\ge1).
\]
Indeed the maximum absolute sign sum over the possible *normalized*
nonzero vectors has tail at most \(2\exp(C_0 k-x^2/2)\) at \(x\).
Truncate at a sufficiently large multiple of \(\sqrt k\) and
integrate the excess tail using the norm bound two. Apply this
estimate to \(f(M_0)\) and the differences defining \(D_t\) using
(3), then telescope to \(f(Z)=f(M_N)\). This proves (1) from (5),
including when \(N=0\).

### 2.2 Why exponential moments enter the proof

Fix the minimizer of (4). At level \(t\), use the following laws on
rows and columns, including their labels,
\[
 R_{ia}=\mu_i p_{t-1,ia},\qquad
 \rho_{jb}=\nu_j M_{t-1,jb},\qquad
 \gamma_{jb}=\nu_j M_{t+1,jb}.
\]
Regard \(A\) as the matrix indexed by these row and column pairs,
writing \(e\) for a column and \(h\) for a row when convenient.
In this notation \(A(\gamma-\rho)=T(M_{t+1}-M_{t-1})\).
Write \(R z=\sum_h R_h z_h\) for averaging a vector, with powers
inside this average understood coordinatewise.
All sums over \(t\) below run from 0 to \(N-1\) unless indicated.

Use natural logarithms and write
\(B_t={\rm KL}(\gamma\Vert\rho)\). Then
\[
 \sum_t\mathbb E B_t\le2\log v,\qquad
 \sum_t\mathbb E\,{\rm KL}(\mu\pi_t\Vert R)\le2\log u
 \quad(\pi_t=p_{t+1}\ \text{or}\ p'_t).                      \tag{6}
\]
Here \((\mu\pi_t)_{ia}=\mu_i\pi_{t,ia}\). For nested information
the expected relative entropy of the refined conditional law against
the coarser one is the drop in expected Shannon entropy. This follows
by conditioning the cross term on the coarser information. Apply it
separately at each vertex and average. Every one-step drop appears
at most twice in the sum. The intermediate law \(p'_t\) costs at most
the drop all the way to \(p_{t+1}\). Zeros of a conditional probability
remain zero on finer positive-probability atoms. We can always work
on the supports.

In the replacement at level \(t\), record a flag for \(B_t\ge k_t\)
and round \((\min(B_t,k_t)+4^{-t})^{1/2}\) upwards to a dyadic
number \(b_t\). There are \(O(t+1)\) possibilities. In particular
\(\sum_t\mathbb E b_t^2\le C\log(2v)\). The central estimate is
\[
 z_t=\frac{\sqrt{k_t}}{b_t} TU_t,\qquad
 \sum_t\mathbb E\, R\big[\exp(c_0 z_t^2)-1\big]\le C L
 \quad\text{for some absolute }c_0>0.                        \tag{7}
\]
Indeed Jensen and the entropy inequality give
\[
 c_0\|P_{\pi_t}z_t\|_H^2
 \le c_0 (\mu\pi_t) z_t^2
 \le {\rm KL}(\mu\pi_t\Vert R)+\log R\exp(c_0 z_t^2).
\]
The last inequality follows by nonnegativity of relative entropy
against the exponential tilt of \(R\). Use \(\log x\le x-1\),
(6) and Cauchy–Schwarz with \(b_t\). This proves (5) from (7),
even with \(C\sqrt{L\log(2v)}\) on the right. The change of measure
to the new winner probabilities is why an ordinary squared error
estimate alone would be insufficient.

### 2.3 What counts as a code

On an atom of \(\mathcal G_{t-1}\), the laws \(R,\rho\) are known.
Each code below takes at most \(\exp(C k_t)\) values on this atom.
Its index is determined on \(\mathcal G_{t+1}\) with deterministic
tie breaking. Include all the indices and the preceding flag and
bin in \(\mathcal G'_t\), together with \(\mathcal G_{t-1}\).
Their total log size is \(O(k_t)\) beyond the previous partition,
so (3) holds for a sufficiently large absolute \(C_*\) since
\(k_{t-1}=k_t/2\). The code constants do not depend on \(C_*\).

Let \(\mathcal D_t=1-\mathbb E'_t\). Because \(b_t\) is recorded,
\[
 z_t=\mathcal D_t\!\left[\frac{\sqrt{k_t}}{b_t}A(\gamma-\rho)\right].
 \tag{8}
\]
For any recorded approximation to the vector in brackets, \(z_t\)
is also \(\mathcal D_t\) of its error. For an even convex function
\(\Psi\), conditional Jensen gives
\[
 \mathbb E\,R\Psi(\mathcal D_t e/2)\le \mathbb E\,R\Psi(e).
 \tag{9}
\]
We can therefore use different approximations for small errors
and tails, provided they are recorded together. On the flagged atoms
\(|z_t|\le2\) and \(\sum_t\Pr(B_t\ge k_t)\le2\log v\).
It suffices to prove (7) off these atoms. In the rest of the proof
we work off the flag, setting the coded errors to zero on it.

## 3. Controlling the spectra under changing probabilities

For a parent atom define the Euclidean matrix
\[
 T_t^*=\operatorname{diag}(\sqrt R)\,A\,\operatorname{diag}(\sqrt\rho).
\]
The star here denotes this weighted matrix. Its singular values
\(s_{t,i}\) are arranged in nonincreasing order and extended by zeros.
For integers \(\ell\ge0\) put \(k_\ell=2^\ell\), extending \(k_\ell=0\)
for \(\ell<0\), and let
\[
 W_{t,\ell}=\sum_{k_{\ell-1}<i\le k_\ell}s_{t,i}^2.
\]
The matrix has squared Frobenius norm at most one. We need the
stronger fact that for every integer shift \(j\),
\[
 \sum_t\mathbb E W_{t,t+j}\le C L,\qquad
 \sum_{t:t+j\ge0}\mathbb E\, k_{t+j}s_{t,k_{t+j}+1}^2\le C L .
 \tag{10}
\]
The second bound follows from the first by monotonicity within
each block. The first requires care because the row and column
probabilities can be correlated. For instance, let a two-by-two
matrix have its only nonzero entry at \((1,1)\), equal to one.
Start with two uniform laws. Refine to opposite point masses,
choosing their orientation fairly. Each marginal is preserved in
expectation. The top squared singular value drops from \(1/4\) to
zero on both branches.

Write \(F_h(R,\rho)\) for the sum of squares of the largest \(h\)
singular values, including \(F_0=0\). If \(R',\rho'\) are refinements
with conditional means \(R,\rho\), then conditionally
\[
 \mathbb E F_h(R',\rho')\ge F_h(R,\rho)
  -C\mathbb E\big[{\rm KL}(R'\Vert R)+{\rm KL}(\rho'\Vert\rho)\big].
 \tag{11}
\]
To prove it write \(B=T_t^*\) and truncate its singular expansion
at \(h\), obtaining \(Q\). Use the rank-\(h\) variational lower bound
\(F_h(R',\rho')\ge2\langle B',Q\rangle_F-\|Q\|_F^2\), exact at
\(B'=B\). Indeed projecting \(B'\) onto the column space of \(Q\)
then completing the square proves the bound. Expand \(B'-B\)
by changing the two square-root factors. The row term in the
inner product with \(Q\) is
\[
 \sum_i\left(\sqrt{R'_i/R_i}-1\right)\|Q_{i,:}\|_2^2
\]
on positive rows, because truncation is orthogonal projection on
the right singular space. Moreover
\(\|Q_{i,:}\|_2^2\le\|B_{i,:}\|_2^2\le R_i\).
The conditional expectation of the coefficient in parentheses is
\(-\mathbb E(\sqrt{R'_i}-\sqrt{R_i})^2/(2R_i)\).
The column term has the corresponding bound. The absolute value
of the mixed term is at most
\(\|\sqrt{R'}-\sqrt R\|_2\|\sqrt{\rho'}-\sqrt\rho\|_2\)
since \(|A_{he}|\le1\) and \(\|Q\|_F\le1\).
The squared root distances are bounded by relative entropy,
by \(-\log x\ge1-x\) applied to square-root likelihood ratios.
This proves (11).

For (10), telescope \(F_{k_{t+j}}-F_{k_{t+j-1}}\) over \(t\).
The negative term at \(t+1\) uses the refinement of the laws at
\(t\), and by (11) the resulting expected loss is at most a constant
times the one-step entropy drops. The last positive term is at most
one. The summed drops are at most \(\log u+\log v\) as in (6).

## 4. Two elementary coding tools

We use the following packing argument. Suppose there is a fixed
prior law on possible reconstructions. For every target, there is a
law of divergence at most \(C k\) from this prior under which the
error is in a fixed symmetric convex set with probability at least
\(1/2\). Then there is a deterministic code of log size \(O(k)\)
with errors in twice the set. Indeed coarse-graining to an event of
target probability at least half and prior probability \(a\) gives
divergence at least \(\frac12\log(1/a)-\log 2\). Thus each translate
of the set has prior mass at least \(\exp(-C'k)\). Pack by disjoint
translates centered at the possible targets, and use maximality.
Here the possible targets are finite. The argument works for
seminorms and for simultaneous estimates by taking convex sets in
a product space.

**Weighted means.** Given a finite list \(h_e\) in the Hilbert unit
ball and a prior law \(\eta\) on it, one code of log size \(O(k)\)
approximates each target mean under a law \(\theta\) to error at most
\[
              C\sqrt{(1+{\rm KL}(\theta\Vert\eta))/k}.         \tag{12}
\]
The same statement holds for vectors in the coordinatewise unit
cube with the following error criterion over any fixed row law \(R\).
If \(d\) denotes the displayed bound, require
\[
 R\Psi(e/d)\le 1,\qquad \Psi(x)=\exp(x^2)-1-x^2 ,
 \tag{13}
\]
where \(e\) is the vector error. In either situation codepoints
may be chosen among the target means or zero.

For the proof round \(1+{\rm KL}\) up to a dyadic \(h\). If
\(h>k\) use zero, increasing the constant as needed. Otherwise use
\(\lfloor k/h\rfloor\) independent draws under \(\theta\) to
estimate the target mean. Their joint law has divergence at most
\(k\) against draws under \(\eta\). In the Hilbert case the second
moment of the error is at most the inverse draw count. In the cube
case each error coordinate has tail bounded by
\(2\exp(-\lfloor k/h\rfloor x^2/2)\) at \(x\), so integration
and averaging give expected value at most \(1/2\) in (13) with
a sufficiently large constant. Markov and the packing argument
give the two claims after taking the union over bins. The sets
in (13) are convex since \(\Psi\) is even and convex.

**Gaussian coding.** For standard Euclidean coordinates, a target
normal law of mean \(x\) and independent variances \(v_i/k\) has
divergence against the centered normal with variances \(w_i/k\)
given by
\[
 \frac12\sum_i
 \left[\frac{k x_i^2}{w_i}+\frac{v_i}{w_i}-1-\log(v_i/w_i)\right].
 \tag{14}
\]
This follows by integrating the log density ratio. We will apply
the same packing argument to linear images of these random vectors,
using (14) before the map. It lets one record estimates at several
ranks together for the cost of one code.

## 5. The part with bounded probability ratios

In a fixed comparison suppress \(t\) in \(k=k_t\), \(b=b_t\) and
\(B=B_t\). Put \(\delta=\gamma-\rho\). Split it into \(\delta_0\)
where \(\gamma_e/\rho_e\le2\) and \(\delta_g\) where
\(2^g<\gamma_e/\rho_e\le2^{g+1}\), \(g\ge1\).
Put \(m_g=\sum_e\delta_{g,e}\) for \(g\ge1\),
\(m=\sum_{g\ge1}m_g\) and \(x_g=\delta_g/(b\sqrt\rho)\)
coordinatewise on the support. Then
\[
 \|x_0\|_2^2\le C,\qquad
 \sum_{g\ge1}g m_g\le C B,\qquad
 \|x_g\|_2^2\le C\,2^g m_g/b^2\le C\,2^g\quad(g\ge1).        \tag{15}
\]
Indeed \(r\log r-r+1\) dominates a constant times \((r-1)^2\)
on \([0,2]\) and a constant times \(g(r-1)\) on
\((2^g,2^{g+1}]\). Sum under \(\rho\) and use \(B\le b^2\).

The normalized contribution of group \(g\) is
\(\sqrt k A\delta_g/b\). After coordinatewise multiplication by \(\sqrt R\)
it equals \(\sqrt k\,T_t^* x_g\).
For group zero we will control exponential tails at every level.
For integer \(j\ge0\) split the weighted matrix at rank \(k_{t+j}\).
Write the normalized contribution in the original row coordinates
as \(u_{t,j}+h_{t,j}\) for the retained part and tail, dividing
by \(\sqrt R\) on the support. Then by (10) and (15),
\[
 \sum_t\mathbb E\,R h_{t,j}^2
 \le C\sum_t\mathbb E\, k_t s_{t,k_{t+j}+1}^2
 \le C 2^{-j}L .                                             \tag{16}
\]
We construct one code for the retained parts, for **all** \(j\).
Writing \(e_{t,j}=u_{t,j}-\widehat u_{t,j}\), for any fixed
\(\eta>0\) it will satisfy
\[
 \sum_t\mathbb E\, R[\exp(c_1 e_{t,j}^2)-1]
 \le C_\eta\,2^{\eta j} L .                                  \tag{17}
\]
The absolute \(c_1>0\) does not depend on \(\eta\).

Use the right singular coordinates of \(T_t^*\). In block
\(\ell\), consisting of the indices \(k_{\ell-1}<i\le k_\ell\),
set \(v_\ell=\min(1,2^{\ell-t})\). Use a normal law of mean
\(x_0\) and variances \(v_\ell/k\), with prior mean zero and
variances \(1/k\). Its divergence is \(O(k)\) by (14), (15) and
\(\sum_{\ell<t}2^\ell(t-\ell)=O(k)\).
Send this same random vector through all the retained linear maps.
For each row, the resulting centered error has variance at most
one, because the squared norm of a full row of \(T_t^*\) is at
most \(R_h\) and the \(\sqrt k\) factors cancel. The average
variance under \(R\) at rank \(k_{t+j}\) is
\[
 H_{t,j}=\sum_{\ell\le t+j} v_\ell W_{t,\ell}.
\]
For a centered normal of variance \(v\le1\), the expectation of
\(\exp(c G^2)-1\) is at most \(C v\) for a small absolute \(c>0\),
by the Gaussian integral. Therefore with probability at least
half, the sum over \(j\) of the row-averaged exponential excesses
weighted by \(2^{-\eta j}\) is bounded by
\(C\sum_j2^{-\eta j}H_{t,j}\). This threshold depends only on
the parent. There are finitely many distinct maps, since the full
rank is eventually reached. Pack in the symmetric convex set
defined by this sum. Doubling the error only changes \(c\) to
\(c_1=c/4\). This gives log size \(O(k)\).
Finally \(\sum_t\mathbb E H_{t,j}\le C (1+j)L\), by summing
(10) with geometrically decaying coefficients for negative
shifts. This proves (17).

## 6. The part with large probability ratios

Let \(w_t=\sqrt k\, A\sum_{g\ge1}\delta_g/b\), in the original
row coordinates. We record two approximations with different
purposes. For the first error \(e_t^{(4)}\) and the second error
\(e_t^{(2)}\) we prove
\[
 \sum_t\mathbb E\, R\Psi(c_2 e_t^{(4)})\le C L,\qquad
 \sum_t\mathbb E\, R(e_t^{(2)})^2\le C L                      \tag{18}
\]
for some absolute \(c_2>0\). In both cases the conditional log size
is \(O(k)\). If \(m=0\) record zero.

### 6.1 Exponential excess above quadratic order

Use the original columns of \(A\) with prior \(\rho\), target
\(\theta=\sum_{g\ge1}\delta_g/m\) and criterion (13).
Since \(\delta_{g,e}/\rho_e\le 2^{g+1}\) on its support,
\[
 m\,{\rm KL}(\theta\Vert\rho)
 \le C B + m\log(1/m).
\]
Multiply the chosen approximation by \(\sqrt k\,m/b\). Before
rounding this multiplier the error obeys (13) at a scale with
square at most
\[
 C\frac{m^2}{b^2}(1+{\rm KL}(\theta\Vert\rho))
 \le C m(1+\log(1/m)).
\]
The multiplier is at most \(C\sqrt k\), since \(m\le1\) and
\(m\le C B\). Round it to a grid of spacing \(2^{-t}\) with log
size \(O(k)\). The extra pointwise error is at most \(2^{-t}\).
The scale above is bounded by an absolute constant and its fourth
power is \(O(m)\). Use convexity to separate the rounding error
and \(\Psi(a x)\le a^4\Psi(x)\) for \(0\le a\le1\), from its
power series. This yields \(R\Psi(c_2 e_t^{(4)})\le C(m+4^{-t})\)
and the first half of (18) by (6). Using the exponential *without*
subtracting its quadratic term here would leave the potentially
nonsummable cost \(m\log(1/m)\).

### 6.2 The quadratic estimate

Work in the weighted Euclidean output coordinates (multiply by
\(\sqrt R\)). For each \(g\ge1\) split \(T_t^* x_g\) into the
singular blocks
\[
 \ell\le t-4g,\qquad t-4g<\ell\le t+4g,\qquad \ell>t+4g.
\]
We control the **sum** over groups, including the factor
\(\sqrt k\) throughout.

*High blocks.* Omit them. For group \(g\) the norm of this error
is at most
\(C 2^{-3g/2}\sqrt{k_{t+4g}}s_{t,k_{t+4g}+1}\) by (15).
Its squared norm summed over \(t\) in expectation is at most
\(C 2^{-3g} L\) by (10). Sum over \(g\) by the triangle inequality
in the Hilbert space including levels and outcomes.

*Low blocks.* For all low pairs \((g,\ell)\) together, use
independent Gaussian coordinates centered on \(x_g\) restricted
to block \(\ell\), with variances \(2^{\ell-t}/k\).
The centered prior has variances \(2^{6g}/k\) on these same
coordinates. In (14) the mean cost is bounded by
\(C k\sum_{g\ge1}2^{-5g}\), and the variance cost by
\[
 C \sum_{g\ge1}\sum_{0\le\ell\le t-4g}
           2^\ell(6g+t-\ell)\le C k .
\]
Map these coordinates to the sum of the low parts through the
weighted matrix, including the \(\sqrt k\) factor. By independence
the expected squared error is
\[
 \sum_{g\ge1}\sum_{0\le\ell\le t-4g}2^{\ell-t} W_{t,\ell}.
\]
Markov and packing give a deterministic approximation within a
constant times this squared error. Its sum over \(t\) in expectation
is \(O(L)\) by (10) and \(\sum_{g\ge1}\sum_{j\ge4g}2^{-j}<\infty\).

*Middle blocks.* For each column \(e\) and positive integer \(g\)
project \(\operatorname{diag}(\sqrt R)A_{\cdot e}\) orthogonally
onto the middle **left** singular subspace for \(g\), and denote
the projected vector by \(h_{ge}\) and its length by \(d_{ge}\le1\).
The mass
\[
 J_t=\sum_{g\ge1}2^{-g}\sum_e\rho_e d_{ge}^2
     =\sum_{g\ge1}2^{-g}\sum_{t-4g<\ell\le t+4g} W_{t,\ell}
\]
satisfies \(\sum_t\mathbb E J_t\le C L\). The equality follows
by taking the squared Frobenius norm of the corresponding projection
of \(T_t^*\). The bound follows from (10) and
\(\sum_{g\ge1}g2^{-g}<\infty\).

Set \(S=\sum_{g\ge1,e}\delta_{g,e}d_{ge}\le m\).
If \(S=0\) the middle sum is zero. Otherwise apply (12) to the
unit vectors \(h_{ge}/d_{ge}\) with prior and target
\[
 \eta_{ge}=2^{-g}\rho_e d_{ge}^2/J_t,\qquad
 \theta_{ge}=\delta_{g,e}d_{ge}/S
\]
on nonzero entries. The middle contribution is the target mean
times \(\sqrt k S/b\).
One may restrict \(g\) to the finitely many bins occurring under
the descendants of the given parent and renormalize the prior.
This can only decrease the divergence. In the following bound
use the unrestricted \(J_t\).
Writing \(\kappa={\rm KL}(\theta\Vert\eta)\), we have
\[
 S\kappa\le C B + S\log_+(J_t/S).
\]
Indeed expanding the logarithm adds the terms
\(\log(\delta_{g,e}/\rho_e)\), \(g\log2\),
\(\log(1/d_{ge})\) and \(\log(J_t/S)\).
The first two cost \(O(B)\) by (15), and the third costs
\(O(m)\) since \(d\log(1/d)\le1\).
Round the multiplier as in §6.1. The squared error of the code is
bounded by
\[
 C\frac{S^2}{b^2}(1+\kappa)+C4^{-t}
 \le C(B+J_t+4^{-t}),
\]
using \(S\le C B\), \(b^2\ge B\) and
\(S\log_+(J_t/S)\le J_t\).
The multiplier is rounded on a grid of log size \(O(k)\) and
the list of approximants also has log size \(O(k)\). This
completes the quadratic bound after summing (6) and the estimate
for \(J_t\). Divide by \(\sqrt R\) on its support to return to the
original coordinates. This proves (18).

## 7. Combining the codes

Record the code of §5, including all its rank estimates, and the
two codes of §6. Their joint conditional log size is \(O(k_t)\)
as required in §2.3. We show explicitly how to sum their errors.
On the unflagged atoms, for every integer \(j\ge0\),
\[
 z_t=\mathcal D_t e_{t,j}+\mathcal D_t h_{t,j}
           +\mathcal D_t e_t^{(4)}.
\]
We may also replace \(e_t^{(4)}\) by \(e_t^{(2)}\) in this identity.
Both hold because the corresponding approximants are known
on \(\mathcal G'_t\).

Use \(j=0\) and the quadratic approximation first. Equations
(9), (16), (17) and (18) imply
\[
 \sum_t\mathbb E\, R z_t^2\le C L
\]
off the flag, using \(\exp(x)-1\ge x\) for \(x\ge0\).
For an integer \(j\ge1\), if \(|z_t|>\sqrt j\) on any row,
one of the three summands using \(e_t^{(4)}\) exceeds \(\sqrt j/3\)
in absolute value. By (9) and (16), the total measure of this
event for the middle summand, summed over \(t\) and averaged
over signs and rows, is at most \(C 2^{-j}L/j\).
For the first and third summands the corresponding bounds
from (9), (17) and (18) are
\[
 C_\eta 2^{\eta j}L e^{-c_3 j},\qquad C L e^{-c_4 j}
\]
with positive absolute \(c_3,c_4\) independent of \(\eta\).
Here \(\Psi(c\sqrt j)\) grows exponentially for each fixed \(c>0\),
and the finite initial range is absorbed into the constant.
Choose \(0<\eta<c_3/(2\log 2)\). Thus the summed measure of
\(z_t^2>j\) off the flag is at most \(C L e^{-c_5 j}\).
For a sufficiently small fixed \(c_0>0\), sum the exponential
excess over \(j<z_t^2\le j+1\), \(j\ge1\), and use the quadratic
bound on \(z_t^2\le1\). Including the flagged atoms as in §2.3
proves (7). This completes the width lemma and the sampling theorem.

## 8. A matching alphabet obstruction in arity two

This example uses all ordered pairs of distinct vertices with Boolean
tables of maximum one. For \(q=2^{2h}\), \(h\ge1\), a vertex type is
\[
 (l,k,\sigma,w)\in[h]\times[h]\times\{0,1\}\times\{0,1\}^h.
\]
Take equal multiplicities of all types. A label consists of two
binary words \(a,b\) of length \(h\). The table on the directed
pair \((i,j)\) pays one exactly when
\[
 a_i[k_i]=\sigma_i,\qquad
 b_j[l_i]= \langle a_i,w_j\rangle \pmod 2 .                  \tag{19}
\]
Thus the same label at a vertex is used in its two roles. The
sample can choose a separate majority bit for each of the \(h^2\)
pairs \((l,k)\). Checking a proposed word at all column types
makes inconsistent row answers costly.

**Full value.** Temporarily include diagonal pairs, averaging over
all \(n^2\) pairs. Match rows with the same \((l,k)\) and opposite
\(\sigma\). If both first tests hold, the two row words differ,
so their binary inner products differ on exactly half the \(w\)'s.
The two successes sum to at most \(3/2\) on average over columns.
If a first test fails the sum is at most one. The full optimum is
therefore at most \(3/4\). Equality holds with all \(b\)'s zero,
taking \(a_i=0\) for \(\sigma_i=0\) and the \(k_i\)-th basis
word otherwise. Removing diagonal pairs changes the optimum by
at most \(1/n\), either with denominator \(n^2\) or with denominator
\(n(n-1)\).

**Sample value.** For each \(l\), form a word \(u_l\) whose
\(k\)-th bit is the majority of the sampled \(\sigma_i\) at
\((l,k)\), breaking ties deterministically. Use
\(b_j[l]=\langle u_l,w_j\rangle\) modulo two.
Use \(a_i=u_{l_i}\) for each majority row and flip the \(k_i\)-th
bit of that word for each minority row. All first tests hold.
Every majority row earns one on every column. A minority row earns
one exactly when \(w_j[k_i]=0\). For independent uniform draws of
the \(s\) types the expected score conditional on the sampled
\((l,k,\sigma)\)'s, averaged over ordered distinct positions, is
\[
 \frac34+\frac{1}{4s}\sum_{l,k}|D_{lk}|,\qquad
 D_{lk}=\sum_{i:(l_i,k_i)=(l,k)}(2\sigma_i-1).
\]
This identity uses denominator \(s(s-1)\) for \(s\ge2\).
For \(s^2\) multiply by \(1-1/s\).

For one pair of indices the independent summands, including zeros
for the other pairs, have second and fourth moments \(1/h^2\).
With \(x=s/h^2\) this gives
\(\mathbb E D_{lk}^2=x\), \(\mathbb E D_{lk}^4\le x+3x^2\).
By Hölder,
\(\mathbb E|D_{lk}|\ge x/\sqrt{1+3x}\).
Consequently the expected gain over \(3/4\) with denominator
\(s(s-1)\) is at least
\[
 \frac{1}{4\sqrt{1+3s/h^2}}
 \ \ge\ \frac18\min(1,h/\sqrt s).                            \tag{20}
\]
For \(s^2\) the lower bound loses at most \(1/s\).

For each \(h,s\), take \(n\) a sufficiently large multiple of the
type count. Coupling draws of vertices with and without replacement
costs at most \(\binom s2/n\) in expectation or event probability.
Changing one independent draw changes the optimum by at most \(2/s\)
under either normalization, by transporting the same labels at the
sample positions. Bounded differences therefore give a lower tail
at distance \(x\) of at most \(\exp(-s x^2/2)\). As \(s,h\) grow,
the induced optimum exceeds the full value by at least
\(c\min(1,h/\sqrt s)\) with probability tending to one, choosing
\(n\) large enough that the coupling cost tends to zero. The
\(1/s\) loss is negligible in this regime. Extra labels may duplicate
existing labels. In particular the induced optimum needs the joint
order \(\varepsilon^{-2}\log^2 q\) in arity two for growing \(q\)
and small error. Section 9 handles other statistics and sampling
strategies with a separate construction.

**Comparison with the earlier single logarithm.**
[Barak et al., definitions and Theorem 4.1](https://arxiv.org/pdf/0911.5526#page=10)
normalize by the original total predicate norm, here \(n(n-1)\).
They multiply sampled predicates by \((n/s)^2\). Thus if \(V_s\)
uses the divisor \(s(s-1)\), their sampled statistic equals
\((1-1/s)V_s/(1-1/n)\). Under their
[Definition 8.1 and Theorem 8.2](https://arxiv.org/pdf/0911.5526#page=20)
both slot degrees are \(\Delta=n-1\), with every predicate norm one.
For fixed small error their displayed dependence would allow
\(s=C_\varepsilon\log q\). At every such constant, with
\(h\to\infty\), the sampled optimum tends to one in probability
and in expectation while the full optimum tends to \(3/4\).
Indeed under independent draws the expected number of pairs of
rows sharing \((l,k)\) is \(\binom s2/h^2=O_\varepsilon(1)\),
and sampling without replacement only decreases it. All rows outside such
collisions can be made perfect by (19). This contradicts a uniform
single-log interpretation even for the expectation statement used
in their proof. Their arity is fixed in this example. The
[July 2013 author copy](https://www.dsteurer.org/paper/subsample.pdf#page=20)
also displays a single logarithm. The conclusion concerns those
parameter statements, leaving fixed alphabets and weaker
polylogarithmic formulations untouched.

**Width check.** For \(u=v=2^h\) use \(h^2\) rows \((l,k)\),
columns all \(w\) uniformly, and the tests in (19) with fixed
\(\sigma=1\). Choose \(h\) messages \(u_l\) whose bits indicate
the positive signs in the corresponding rows. For the resulting
column labels, a positive row has maximum one. A negative row
must use a different word to pass its first test, so its maximum
is exactly \(1/2\). With \(c_i=1/h\) the expected signed sum is
\(h/4\), matching the logarithmic order of (1) on the diagonal
\(u=v\).

**A direct check for free games.** Let the two independent uniform
questions be \((l,k,\sigma)\) and \(w\) in the same ranges as
above. The answers are \(a,b\in\{0,1\}^h\), respectively. Use
(19). The full value is \(3/4\). Subsample only the first question
set without replacement, obtaining \(s\) of its \(2h^2\) elements.
If \(C_S\) pairs \((l,k)\) have both signs present, the value is
exactly \(1-C_S/(2s)\). Each complete pair costs at least half
a success by the full-value argument. Use the majority strategy,
choosing an arbitrary sign on complete pairs, to attain equality.
In particular
\[
 \mathbb E\,\omega(G_S)=1-\frac{s-1}{4(2h^2-1)}.              \tag{21}
\]
For fixed small error and \(s=O_\varepsilon(h)\) this tends to one.
This contradicts the single-log answer-size dependence of
[Aaronson, Impagliazzo and Moshkovitz, arXiv Theorem 45](https://arxiv.org/pdf/1401.6848#page=33)
and [Theorem 42 of the author copy](https://www.scottaaronson.com/papers/ammm.pdf#page=33).
Sampling the second question set independently can only increase
the expected optimum, since a fixed strategy on the first subgame
restricts without bias. This also tests the two-sided statement
in their [Corollary 46](https://arxiv.org/pdf/1401.6848#page=35).
The counterexample concerns the quantitative subsampling claim.
The complexity-class consequence only needs polynomial sample size
in input bit lengths and inverse accuracy, as discussed by
[Bernasconi et al., §6.1](https://arxiv.org/pdf/2608.00203#page=25).

## 9. A matching bound for any estimator given inspected vertices

The preceding example has visible pairs of constraints. A different
estimator might use a few collisions to infer a correction. Here is
a second family for which **every** estimator needs
\(\Omega(r\varepsilon^{-2}\log^2 q)\) distinct vertices, even if
each new index can be chosen after all answers so far. The oracle
may disclose every table on inspected vertices for free. Assume
there is no side information about hidden vertex types. As usual
in a worst-case lower bound, \(n\) can be arbitrarily large.

Fix \(r\ge2,\ q=2^h,\ h\ge1,\ 0<\varepsilon\le1/64\), and
a rational \(\delta\in[32\varepsilon,48\varepsilon]\). Use
arithmetic on binary vectors modulo two. Each vertex has one
length-\(h\) answer word. A fraction \(1/r\) of the vertices
are of the first kind, with type \((x,y,\sigma)\) and answer \(a\).
Here \(x,y\) are independently uniform on the **nonzero**
length-\(h\) words and \(\sigma\) is a bit. The remaining vertices
are of the second kind, with type \(w\) uniform on all length-\(h\)
words and answer \(b\).

An ordered \(r\)-tuple of distinct vertices pays zero unless
exactly one vertex \(i\) is of the first kind. In this case use
the first second-kind vertex \(j\) in tuple order. Pay one if
and only if
\[
  y_i^\top a_i=\sigma_i,\qquad
  a_i^\top w_j=x_i^\top b_j.                                 \tag{22}
\]
Under the null, \(\sigma\) is independent and fair. In an
alternative indexed by a binary \(h\times h\) matrix \(F\),
the bit satisfies
\[
 \Pr_F(\sigma=x^\top F y\mid x,y)=(1+\delta)/2.
\]
For each of these laws make a deterministic population with
exactly the corresponding frequencies, using the same sufficiently
large common denominator \(n\). Uniformly permute the indices.

On contributing tuples, \((i,j)\) is a uniform independent pair
from the two kinds by symmetry. The fraction of all ordered tuples
that contribute, counting collisions as zeros, is
\[
 \alpha_{n,r}
 =\frac{r(n/r)\,[n(1-1/r)]_{r-1}}{n^r}
 \longrightarrow (1-1/r)^{r-1}\ge e^{-1},
\]
where \([m]_a\) denotes a falling factorial. Take \(n\) large enough
for \(\alpha_{n,r}\ge1/3\). Thus a constant fraction of the tuples
test the answers of the first kind even though they constitute
only a \(1/r\) fraction of the population.

Conditional on contributing, the null optimum is \(3/4\).
Pair rows with the same \(x,y\) and opposite bits.
If both first tests pass, their \(a\)'s differ and the second
tests conflict on half the columns. Equality is attained with all
\(b=0\) and each row taking \(a=0\) or any word with \(y^\top a=1\)
as required. For the alternative choose \(b_j=F w_j\).
Each row with \(\sigma_i=x_i^\top F y_i\) uses
\(a_i=F^\top x_i\), passing both tests on every column. For
the other rows add any vector with inner product one against
\(y_i\), giving success on half the columns. This attains
\(3/4+\delta/4\). After multiplying by \(\alpha_{n,r}\) the
null and alternative optima differ by more than \(2\varepsilon\).

It remains to bound the information available. We may reveal each
inspected vertex's entire type, which suffices to answer every
query. Under a uniform permutation the next unused type has the
without-replacement law regardless of the choice of unused index.
Thus a transcript with at most \(s\) distinct vertices can be
simulated from an ordered list of \(s\) types and independent
strategy randomness. For each population, replacing the list by
independent draws costs at most \(\binom s2/n\) in total variation.

For the independent experiment use a uniform mixture over all
matrices \(F\). A type of the second kind has likelihood ratio
one. A type of the first kind has likelihood ratio
\[
       1+\delta(-1)^{\sigma+x^\top F y}.
\]
If \(F,F'\) are independent uniform matrices, \(G=F+F'\) is
uniform. The second moment of the mixture likelihood ratio over
\(s\) observations is
\[
   \mathbb E_G(1+\delta^2 c_G/r)^s,\qquad
   c_G=\mathbb E_{x,y}(-1)^{x^\top G y}.                       \tag{23}
\]
Indeed, in a product of two likelihood ratios the two linear
terms vanish under a fair bit, and the quadratic term occurs only
with probability \(1/r\). For \(y\) with \(Gy\ne0\), the average over nonzero \(x\) is
\(-1/(2^h-1)\). Hence \(c_G\le\Pr(Gy=0)\le2^{-\operatorname{rank}G}\).
There are at most \(2^{2h\lfloor h/4\rfloor}\) matrices of rank
below \(h/4\), by factoring them through a space of dimension
\(\lfloor h/4\rfloor\). For \(s\delta^2\le c r h^2\), subtracting
one from (23) gives an upper bound
\[
 2^{-h^2/2}(\exp(c h^2)-1)+\exp(c h^2 2^{-h/4})-1 .
\]
This is \(O(c)\) uniformly for sufficiently small \(c>0\), since
\(h^2 2^{-h/4}\) is bounded and the first term is at most
\(c h^2\exp(-[(\log 2)/2-c]h^2)\).
By Cauchy–Schwarz the total variation is at most half the square
root of this bound. Choose \(c\) small and \(n\) sufficiently large
so the total variation after both coupling costs is below \(1/3\).
An estimator succeeding with probability \(2/3\) on every instance
would distinguish these laws with both errors at most \(1/3\)
by thresholding in the gap. This is impossible. The proof permits
arbitrary feedback, repeated queries, and stopping early.

For general \(q\ge2\) take \(h=\lfloor\log_2 q\rfloor\) and
duplicate labels. The same argument works for a fixed success
probability strictly above \(1/2\) and a worst-case expected
inspection budget. Truncate at a sufficiently large constant times
the budget and choose the total variation bound sufficiently small.

### Fixed population size

The preceding construction gives a lower bound independent of the
upper-bound proof. Using (1), one can remove the large denominator
condition. For \(n\ge C_0 r^2\), \(q\ge2\) and
\(0<\varepsilon\le1/64\), the vertex lower bound becomes
\[
             \Omega(\min(n,r\varepsilon^{-2}\log^2 q)).
\]
In particular at any fixed \(r\ge2\) the finite-population order
matches the upper bound, up to constants depending on \(r\).

To see this, use \(m=\lfloor n/r\rfloor\) vertices of the first
kind at a uniform subset of indices. Draw their types independently
under each hypothesis, and independently draw the other \(n-m\)
types uniformly. The contributing fraction
\((rm/n)[n-m]_{r-1}/n^{r-1}\) is at least \(1/3\) for \(C_0\)
sufficiently large. Indeed it is at least
\((1-r/n)(1-1/r)^{r-1}(1-r^2/(2n))\) by factoring out \(1-1/r\)
and using \(\prod(1-x_i)\ge1-\sum x_i\) for \(0\le x_i\le1\).

For the two question populations, the conditional optimum on
contributing tuples is the empirical value of the two-player
free game (22). The free-game argument in §10, applied to the
two question laws with \(m,n-m\) independent draws, bounds its
expected absolute error by \(C h\sqrt{r/n}\). It works for any
finite probability laws since the symmetrization with replacement
only needs identical distributions. The population values satisfy
the preceding \(3/4\) and \(3/4+\delta/4\) bounds.

Fix a sufficiently large absolute \(A\), then choose \(C_0\)
large compared with \(A^2\). Set
\[
 h=\min\{\lfloor\log_2 q\rfloor,
        \lfloor\sqrt{n/r}/(64 A)\rfloor\},\qquad
 \varepsilon_0=\max(\varepsilon,A h\sqrt{r/n}).
\]
Thus \(h\ge1\), \(\varepsilon_0\le1/64\). Use
\(\delta=32\varepsilon_0\). By Markov's inequality under each
law, with probability at least \(0.99\) the empirical value
on contributing tuples is within \(\varepsilon_0/4\) of its
corresponding population value. The two ranges of full optima
then have gap greater than \(2\varepsilon\).

On the observation side the ordered list of types remains
sufficient. The kind indicators are drawn without replacement.
Conditional on them, the sampled types are independent for a
fixed hypothesis. Let \(M\) be the number of first-kind vertices
in \(s\) inspections (padding shorter strategies). In place of
(23) we have \(\mathbb E_{G,M}(1+\delta^2 c_G)^M\).
For \(x\ge0\),
\[
 \mathbb E(1+x)^M=\sum_{\ell=0}^s\binom s\ell
       x^\ell [m]_\ell/[n]_\ell\le (1+x/r)^s.
\]
Use this with \(x=\delta^2 2^{-\operatorname{rank} G}\).
The same second-moment calculation gives total variation below
\(1/4\) for \(s\le c r h^2/\varepsilon_0^2\), contradicting a
test with both errors at most \(1/3+0.01\). This budget has the
claimed order by the choices of \(h,\varepsilon_0\).

## 10. Scope, transfers and search limits

* **Free games.** In a product of \(r\) independent uniform question
  sets, answers from \([q_1],\ldots,[q_r]\), independently sample
  \(s\) questions for each player. With replacement, keep sample
  multiplicities. Without replacement, cap at that player's set
  size. The expected absolute value error is at most
  \(C r\log(2\prod_j q_j)/\sqrt s\). Replace one question law
  at a time, conditioning on all other sampled sets. For each
  choice of the other strategies the best response in the varying
  role is the mean of a maximum as in (1), with \(u=q_i\), columns
  given by the other question tuples, and \(v=\prod_{j\ne i}q_j\).
  Allowing all column distributions includes those from the other
  strategies. The change of the maximum is bounded by the supremum
  of the absolute difference of these means. Symmetrize as in §1
  or flip independent pairs for draws with replacement. To bound
  absolute signs one can add a column action of zero payoff in each
  block. This proves the result by telescoping, with no lower bound
  on question-space size. It gives squared logarithms in the sample
  size at inverse-square accuracy. Compare
  [Bernasconi et al., Theorem 6.1](https://arxiv.org/pdf/2608.00203#page=25).
  The two-player lower bound also follows from §9. Use first-kind
  vertices as one question set and second-kind vertices as the
  other. Even giving away all second-kind types leaves (23) with
  the factor \(1/r\) replaced by one for observations of the first
  set. Thus in the worst case \(\Omega(\varepsilon^{-2}\log^2 q)\)
  first-player questions are necessary when both alphabets have
  size \(q\), even for an adaptive estimator.

* **High probability.** The same one-vertex bound as in the
  [sampling review](referee-sampling.md) gives an upper tail above
  the expectation in (2) of at most
  \(\exp[-s^2 x^2/(2r^2\min(s,n-s))]\) at distance \(x\) for
  \(s<n\). A transposition changes a fraction at most \(r/s\)
  of the tuples, with absolute changes at most two. Reveal the
  smaller of the sample and complement and couple completions
  for two possible next vertices by a transposition. Each Doob
  increment then has conditional range length at most \(2r/s\).
  For Bernoulli retention of expected size \(s\), conditional on
  the size the subset is uniform. To use the denominator \(s^r\)
  instead of the realized size to power \(r\), a relative size
  error \(O(\varepsilon/r)\) suffices. At constant success
  probability this costs \(O(r^2/\varepsilon^2)\) in expected
  size by the binomial variance, within the displayed order.
* **Integral images.** For several simultaneous payoffs, (2)
  concerns fractional images. On \(m\) vertices, independent
  rounding preserves each expected payoff and displaces the
  vector by \(O(r\sqrt{\log(2d)/m})\) in some realization by
  bounded differences and a union bound. Another bound is
  \(O(r^2(d+1)/m)\), independent of \(q\). While there are at
  least \(d+1\) fractional rows, choose a two-entry transfer in
  each of \(d+1\) such rows. A nonzero linear combination kills
  all \(d\) first derivatives. Move to a random feasible endpoint
  of maximal displacement in one of the two directions with
  probabilities preserving the current mean. Each move removes
  a positive entry, so there are finitely many steps. The expected
  sum of squared Euclidean displacements is at most \(m\) by the
  martingale square identity. For one step \(\Delta\), the
  second-order Taylor remainder per payoff is at most
  \(\binom r2(\sum_i\|\Delta_i\|_1/m)^2
  \le 2\binom r2(d+1)\|\Delta\|_2^2/m^2\), by differentiating
  along a segment of simplex rows. Thus some path has the stated
  total displacement after rounding the last at most \(d\) rows
  arbitrarily. For fixed \(d\), this also preserves the order of
  (2) with a polynomial arity factor, since
  \(1/s\le\sqrt{2(1/s-1/n)}\) for \(s<n\). At \(s=n\) match
  directly. No arbitrary quotas or side constraints are imposed.
* **Convex losses.** The proof of (1) also applies to
  \(f_i(z)=\phi_i((Tz)_{i,\cdot})\) when \(\phi_i\) is convex
  and 1-Lipschitz in the maximum norm on all of \(\mathbb R^u\).
  Subtract \(\phi_i(0)\) first, which does not change the expected
  supremum. At the terminal score choose a supporting affine
  minorant. Its slope has \(\ell_1\) norm at most one, so represent
  it as a probability distribution \(Y_i\) on the \(2u\) signed
  coordinates, and double the score rows accordingly. Also carry
  the conditional mean of the affine intercept, adding it to
  \(P_{p_t}TM_t\) in §2.1. Each conditional affine function is
  still a minorant. The intercept is a martingale and cancels
  from the conditional product identity. In each comparison of
  the two scores use the same minorant at both points, so its
  intercept cancels there too. This is the only change to the
  proof besides using \(2u\) in the entropy.
* **Prior work.** I checked the cited CSP preprints and searched
  the two recent titles, identifiers, large-arity and large-alphabet
  subsampling, free games, and later work on hindsight gain.
  On the width side, [Tewari and Chaudhuri, §8 and Theorem 12](https://arxiv.org/pdf/1603.01860#page=7)
  treat more general maximum-norm Lipschitz losses for a single
  \(\ell_1\) budget with logarithms involving the number of
  examples in the covering estimates. [Foster and Rakhlin,
  Theorem 1 and Proposition 1](https://arxiv.org/pdf/1911.06468#page=2)
  consider vector contraction in terms of maximum coordinate-class
  complexity. General classes can require a square-root dimension
  factor. Here the score family has shared column distributions
  and the maximum, or convexity, supplies the two-sided affine
  comparison. I did not find an earlier proof of the joint upper
  and lower orders for the induced CSP estimator. Search coverage
  can miss recent work, errata or results indexed under different
  terminology. The checks most worth independent review are the
  replacement of one partition at a time, (11) for dependent
  refinements, simultaneous coding over ranks, and the conversion
  from (18) to the exponential estimate (7).

## 11. Small exact checks

I ran the following exhaustive checks with the root uv lock at
`a654dde`. All lists are generated here. No data split or sampling
is involved. The first check enumerates all second-player answer
functions, optimizes the first player's responses exactly, and tests
(21) at every sample size for \(h=1,2\). It found 4 and 100 distinct
row-score vectors. The second checks the correlation bound under (23)
for all 2, 16 and 512 binary matrices of dimensions 1, 2 and 3.
All assertions passed. These checks exercise the examples only.

```bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked --offline python - <<'PY'
from fractions import Fraction as F
from itertools import combinations, product

def dot(x, y):
    return (x & y).bit_count() % 2

for h in (1, 2):
    D = range(2**h)
    questions = list(product(range(h), range(h), (0, 1)))
    values = {
        tuple(max(sum(dot(a, w) == (b[w] >> l & 1) for w in D)
                  for a in D if (a >> k & 1) == sign)
              for l, k, sign in questions)
        for b in product(D, repeat=len(D))
    }
    for s in range(1, len(questions) + 1):
        scores = [max(sum(v[i] for i in S) for v in values)
                  for S in combinations(range(len(questions)), s)]
        assert F(sum(scores), len(scores)*s*len(D)) == 1-F(s-1, 4*(2*h*h-1))
    print(h, len(values), len(questions))

for h in (1, 2, 3):
    D = range(1, 2**h)
    for mat in product(range(2**h), repeat=h):
        images = [sum(dot(row,y) << i for i,row in enumerate(mat)) for y in D]
        size = len(set(images) | {0})
        corr = F(sum((-1)**dot(x,v) for x in D for v in images), len(D)**2)
        assert corr <= F(1, size)
    print(h, 2**(h*h))
PY
```

I also checked (11) with constant two for 500 simulated refinements,
using all ranks and the NumPy version pinned in the same lock. This
is a numerical check of the inequality on finite instances. The
argument in §3 is what supplies the uniform bound. The run printed
`500 refinements passed`.

```bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked --offline python - <<'PY'
import numpy as np

def divergence(p, q):
    return np.sum(p*np.log(p/q), axis=-1)

rng = np.random.default_rng(37)
for trial in range(500):
    nr, nc = rng.integers(2, 12, size=2)
    A = rng.uniform(-1,1,size=(nr,nc))
    p = rng.dirichlet(np.ones(nr),size=5)
    q = rng.dirichlet(np.ones(nc),size=5)
    w = rng.dirichlet(np.ones(5))
    p0, q0 = w @ p, w @ q
    B = np.sqrt(p[:,:,None]*q[:,None,:])*A
    B0 = np.sqrt(p0[:,None]*q0[None,:])*A
    F = np.cumsum(np.linalg.svd(B,compute_uv=False)**2,axis=1)
    F0 = np.cumsum(np.linalg.svd(B0,compute_uv=False)**2)
    assert np.all(w @ F + 2*(w @ (divergence(p,p0)+divergence(q,q0))) >= F0 - 1e-12)
print("500 refinements passed")
PY
```
