# One-sided satisfiability testing under vertex sampling

25 December 2026 · Internal mathematical review of [the arity draft](arity.md)
at SHA-256 `ad02d2ef8a76dcf9d928a42bc8c403aff7be8cfdd4ec87e54e1f50e5e8e022ef`.
The first argument checks the proposed capped-loss proof. B improves
the arity exponent using the centered projection estimates in
§§2.2–2.3 of that draft. C independently removes one logarithm of
inverse accuracy by allocating auxiliary observations with a mutual
information budget. D combines those two arguments. E checks the
lead researcher's subsequent proposal for removing the remaining
accuracy logarithm and gives a refinement in the arity. F removes
one logarithm of the arity from E. B–F are proposed arguments
for review.

## What is estimated

Use one Boolean constraint per ordered tuple of distinct vertices,
with missing constraints always satisfied. On a set of \(m\) vertices
let \(D_m\) denote the minimum number violated divided by \(m^r\).
Zero on collisions is essential for a **violation** kernel. Subtracting
the optimum satisfaction score from one would instead give a nonzero
defect even on a complete, always-accepting instance. Put
\[
 Q=\log(2q),\qquad B=\log(2r),\qquad L=\log(e/\varepsilon),
 \quad r,q\ge2,\quad 0<\varepsilon\le1.
\]
Sample a uniform set of \(s\) vertices without replacement and accept
precisely when \(D_s=0\). This accepts every satisfiable instance. It
suffices to prove
\[
 \mathbb E\left|(D_s\wedge\varepsilon)-
                 (D_n\wedge\varepsilon)\right|\le\varepsilon/3.
 \tag{1}
\]
Indeed a false acceptance at \(D_n\ge\varepsilon\) costs exactly
\(\varepsilon\) in (1). The same estimate, with a smaller absolute
constant, distinguishes \(D_n\le c\varepsilon\) from
\(D_n\ge\varepsilon\) for any fixed \(c<1\) by thresholding.
Only the case \(c=0\) with the zero threshold is one-sided here.

I get (1) at each of the following sufficient sizes, rounded up and
capped at \(n\), with a sufficiently large absolute multiplier.
\[
 \begin{array}{ll}
 \text{A. Independent blocks} &
        r^3 Q^2(B+L)^2/\varepsilon,\\[2pt]
 \text{B. Two ranges of scores} &
        r^2 Q^2\big[\sqrt{rL}+B^2 L^2\big]/\varepsilon,\\[2pt]
 \text{C. Mutual information} &
        r^3 Q^2(B+L)/\varepsilon,\\[2pt]
 \text{D. Combined} &
        r^2 Q^2\big[\sqrt{r L}+L\big]/\varepsilon,\\[2pt]
 \text{E. Score decomposition} &
        r^3 Q^2 B/\varepsilon,\\[2pt]
 \text{F. Centered estimates within each window} &
        r^3 Q^2/\varepsilon.
 \end{array}                                                    \tag{2}
\]
The first proof is short and self-contained. In particular its
logarithm of inverse accuracy is independent of the alphabet.
The second improves the leading arity exponent to \(5/2\) at fixed
accuracy. The third gives the single-logarithm upper bound asked
for as an intermediate goal by Kushnir and Shapira for graph coloring.
The fourth needs B.1–B.3 and C.1, with the fine-scale sum from B.4.
The fifth uses only A and the information identity (13) of C.1.
It matches the alphabet and accuracy powers of the lower bound
simultaneously at **any fixed arity**. The sharper of D and F
depends on the parameters.
None proves the quadratic arity upper bound suggested
by [the lower bound in §4](arity.md).

## A. Audit of the independent-block proof

On a fixed parent of size \(m\), thin to a uniform subset \(S\) of
size \(l\in[m/2,m]\). Write \(u_i=1/m,\ u'_i=\mathbf1_{i\in S}/l\),
\(w=(1-t)u+tu'\) and \(\eta=1-t>0\). Symmetrize the violation tables
over simultaneous permutations of names and labels to get
\(0\le K\le1\). For a deterministic labeling put \(x(i,a_i)=w_i\)
with other entries zero. Write
\[
 \theta=\mathbb E_{x^r}K,\qquad
 p_{ia}=\mathbb E_{x^{r-1}}K((i,a),\cdot),\qquad
 f_i=\min_a p_{ia}.
\]
At a minimizing labeling, changing only label \(a_i\) to \(a\) changes
the objective by \(r w_i(p_{ia}-p_{i,a_i})\). Thus
\(p_{i,a_i}=f_i\), and \(\mathbb E_w f=\theta\). The minimum over
labelings, capped at \(\varepsilon\), is a minimum of finitely many
polynomials including the constant. Its derivative is zero or
\(r\langle u'-u,f\rangle\) almost everywhere, with \(\theta\le
\varepsilon\) whenever the latter branch is used. Continuity covers
the endpoint. In taking a supremum before averaging over \(S\), use
**all** such labelings satisfying the best response condition and
all probability weights in \([\eta/m,2/m]\) with
\(\theta\le\varepsilon\). This class depends only on \(m,K,\eta\).
Add zero if necessary. In uniform root mean square norm,
\(\|f\|_m^2\le\mathbb E_w f/\eta\le\varepsilon/\eta\).

**One resolution.** Use \(b\) independent blocks of \(r-1\) labeled
draws from \(x\), the same blocks at all coordinates. Estimate each
\(p_{ia}\) by its block average and take the minimum \(\hat f_i\).
The positive part of \(\hat f_i-f_i\) has second moment at most
\(f_i/b\) by the variance of the true minimizing action. If \(f_i=0\)
the whole error vanishes. Otherwise, for \(0<z\le f_i\), the chance
of negative error of magnitude at least \(z\) is at most
\[
 q\exp[-b z^2/(2f_i)] .
\]
For each action use the lower Chernoff bound for a bounded
nonnegative mean \(p\) at \(v=f_i-z\), then the monotonicity of
\((p-v)^2/p\) for \(p\ge v\). The bound follows directly from
\(e^{-\lambda y}\le 1-y+y e^{-\lambda}\) on \([0,1]\).
Integrate the minimum of this bound and one for the squared error.
Consequently
\[
 \mathbb E(\hat f_i-f_i)^2\le C Q f_i/b,\qquad
 \mathbb E\|\hat f-f\|_m^2\le C\varepsilon Q/(\eta b).          \tag{3}
\]
There is no extra \(1/b^2\) term. Using a two-sided bound around
each action's own mean and summing it would lose this fact.

The density of one labeled draw relative to the uniform law on
\([m]\times[q]\) is at most \(2q\). Thus the prior on all auxiliary
draws gives probability at least
\(\tfrac12(2q)^{-b(r-1)}\) to the ball of outputs given by Markov
at twice (3). Pack disjoint balls, doubling radii for covering and
taking the centers in the true class. This gives a log list size
\(CbrQ\). The bounded likelihood ratio suffices directly. The list
is a proof device, with no such auxiliary access needed by the tester.

**Chaining.** For a deterministic list of \(N\) vectors of uniform
root mean square norm at most \(R\),
\[
 \mathbb E_S\max_h|\langle u'-u,h\rangle|
       \le C R\sqrt{\log(2N)/m}.                               \tag{4}
\]
To verify (4), replace \(u\) by an independent empirical copy by
Jensen. Given the union and intersection of the subsets, pair the
remaining vertices uniformly, orient each pair by an independent
fair sign, and use the two oriented lists. By permutation symmetry
this reproduces the conditional uniform split. The sum of squared
coefficients for \(h\) is bounded by \(2mR^2/l^2\). Apply the
exponential moment bound to the two signs of each list element.
An arbitrary residual of norm \(R\) costs \(O(R)\) deterministically.

Start at \(b_0=\lceil Q\rceil\) and double to the first \(b_J\)
at least \(m/(rQ)\). At the first level use the class radius, then
apply (4) to differences of centers for the same target, using twice
the previous covering error. Each level, and the last residual, cost
at most \(C Q\sqrt{r\varepsilon/(\eta m)}\).
Multiplying by \(r\), integrating \(\eta^{-1/2}\), and summing over
nested uniform thinnings from \(n\) through the reverse of the
doubling sizes from \(s\) to \(n\) gives
\[
 C r Q\sqrt{r\varepsilon/s}\log(2+s/(r Q^2)).
\]
Indeed the series with terms \(2^{-j/2}(1+j)\) converges. At the first
size in (2) this is at most \(\varepsilon/3\) for a sufficiently
large multiplier, as the square root of the multiplier dominates
its logarithm. The cap is exact. I found no gap in this proof.

## B. A smaller power of the arity

The obstacle in (3) is the factor \(r\) in the cost of each block.
For a small optimal loss, separate scores much larger than the loss
from the remaining centered scores. The former have little total
mass by relative entropy. The latter need the centered projection
bound only from a much finer starting resolution. All expectations
over \(i\) below use \(w\) unless indicated otherwise.

### B.1. Radius after removing the high scores

Use \(g_i=f_i-\theta\) in the derivative, since constants cancel.
Write \(h_i=(f_i-2\varepsilon)_+\), and put \(H=\min(L,r)\).
Then
\[
 \begin{split}
 \|g-h\|_m^2 &\le C\eta^{-1}\varepsilon^2 H/r,\\
 \mathbb E_w[f\mathbf1_{f>3\varepsilon/2}]
       &\le C\varepsilon H/r,\\
 \mathbb E_w[f\log(f/\varepsilon)\mathbf1_{f>3\varepsilon/2}]
       &\le C\varepsilon L/r.                                \tag{5}
 \end{split}
\]
At \(\theta=0\) everything vanishes. Otherwise tilt \(x^r\) by
\(K/\theta\). The relative entropy to \(x^r\) is at most
\(\log(1/\theta)\), since \(K\le1\). Its \(r\) marginals have
density \(f_i/\theta\) relative to \(x\), by symmetry and the active
label condition. Subtracting their summed relative entropy leaves
the nonnegative divergence to the product of the marginals. Hence
\[
 \mathbb E_w[f\log(f/\theta)-f+\theta]
       \le \theta\log(1/\theta)/r\le \varepsilon L/r .
\]
For \(f>3\varepsilon/2\) the integrand dominates
\(c f(1+\log(f/\varepsilon))\). It also dominates
\((\min(f,2\varepsilon)-\theta)^2/(4\varepsilon)\) on the full
range by convexity and the second derivative up to \(2\varepsilon\).
The trivial bounds on mass and on the clipped range give \(H\).
Also \(\|h\|_m^2\le \varepsilon/(\eta r)\), since \(h\le|g|\)
and the \(r\) orthogonal first projections of \(K\) have total
variance at most \(\mathbb E K^2\le\theta\).

### B.2. Cover the high scores at coarse resolutions

Take \(b=\lceil Q\rceil 2^j\) blocks as in (3), independently
repeating the estimate \(J=C B\) times with \(J\) a multiple of
eight. Take the order statistic of rank \(J/8\) (smallest first),
called \(T_i\), and output \(\hat h_i=(T_i-2\varepsilon)_+\).
This ensures
\[
 \mathbb E(\hat h_i-h_i)^2
 \le C a_i\min(f_i^2,Q f_i/b),\qquad
 a_i=\mathbf1_{f_i>3\varepsilon/2}+r^{-2}.                     \tag{6}
\]
Here are details for the small means, which matter at the coarsest
resolutions. Each \(\hat f_i\) is nonnegative with mean at most
\(f_i\). For \(f_i\le3\varepsilon/2\), its chance of exceeding
\(2\varepsilon\) is at most \(3/4\). With any one repetition
excluded, at least \(7J/8-1\) of the remaining repetitions must
exceed that threshold for the output to be positive. This event
has probability at most \(e^{-cJ}\) and is independent of the
excluded estimate. Bound \((T_i-f_i)^2\) by eight times the average
squared error, then use (3) term by term with that event. This gives
the \(Q f_i/b\) term. Without the event the same bound works for
larger means. To get the \(f_i^2\) term, integrate the squared upper
tail of \(T_i\) above \(8f_i\) using
\(2^J(f_i/z)^{7J/8}\) at \(z\ge8f_i\). Below that point use the
probability of positive output for small means and one otherwise.
The negative error is bounded by \(f_i\) and is zero for small
means. Taking the multiplier in \(J\) large proves (6).

Define
\[
 A_j=\mathbb E_w[a_i\min(2^j f_i^2,f_i)].
\]
The packing argument gives log list size \(C 2^j r Q^2 B\) and
radius \(C\sqrt{A_j/(\eta 2^j)}\). **For a common cover**, replace
\(A_j\) by a uniform bound. By (5), on the high-score set,
\(\min(2^j f,1)/(1+\log(f/\varepsilon))\) is at most
\(C/(1+\log_+(2^{-j}/\varepsilon))\). To check this, for
\(2^j\varepsilon<1\) the ratio increases up to \(f=2^{-j}\)
and then decreases. Otherwise use one. The \(r^{-2}\) term on
the complementary set has \(f\le3\varepsilon/2\). Thus one can use
\[
 \bar A_j=\frac{C\varepsilon L}
                   {r[1+\log_+(2^{-j}/\varepsilon)]}.
                                                               \tag{7}
\]
In particular there is no interchange of summation and a supremum
over the targets in this cover.

### B.3. Centered estimate at fine resolutions

For \(b\ge C rB\) there is a list for \(g\) of log size at most
\(C b Q^2\) and radius
\[
 C\eta^{-1/2}\left(\sqrt{B\varepsilon/b}+r/b\right).
                                                               \tag{8}
\]
Here \(b\) counts individual observations up to the factor \(O(Q)\),
in contrast to blocks in B.2. I give the changes to
[§§2.2–2.3 of the draft](arity.md). Their notation \(h\) for an
action is replaced below by \(z=(i,a)\). Use the upper confidence
score for minimization, i.e. add the nonnegative penalty to
\(Y_z=U(K^z)-U(K)\). The mean of \(Y_z\) is \(p_z-\theta\).
Let \(s_z\) be the norm of its linear influence as in (11) there.
The active-label bound becomes
\(\mathbb E_{z\sim x}s_z^2\le C\theta\). This follows from the same
orthogonal decomposition, whose total energy is at most \(\theta\).
The first line of (15) there thus gives the desired integrated
positive error at the minimizing action.

For the negative error we must bound the shortfall below
**the true minimum** \(g_i\). For a single batch \(N\ge2r\), its
unpenalized shortfall has second moment at most
\[
 C\left[r(f_i+\theta)/N+r^2/N^2\right].                         \tag{9}
\]
Indeed split it into \((U(K)-\theta)_+\) and
\((f_i-U(K^z))_+\). The first has second moment at most \(r\theta/N\)
by the orthogonal expansion. When \(p_z\le2f_i\) use the analogous
variance bound for the second term. When \(p_z>2f_i\), the
probability of falling below \(f_i\) is at most
\(\exp(-cNp_z/r)\). To see this, the U-statistic is the conditional
mean over a random permutation of the batch average on disjoint
\((r-1)\)-blocks. Jensen transfers the negative exponential moment
bound from independent blocks. Multiply by \(f_i^2\le p_z^2\) and
maximize to obtain \(C r^2/N^2\).

The penalty only decreases this shortfall and (13) of the draft
also bounds its probability of being positive by \(1/32\).
Consequently the second line in its (14) holds for the shortfall
below \(g_i\) with (9) in place of \(C D_N(z)\), by exactly the
same median tail integral. With the same independent gates and
dyadic \(d_0\) as there, if \(d_0<B_{\max}\) use the original bound
relative to the action's own score. It gives at most \(C r^2/(q b^2)\)
since \(s_z^2 b/r^2\le C d_0\) and the exponential factor absorbs
\(d_0\). Here \(B_{\max}\) is the large dyadic multiple of order \(B\)
in the gate argument. When \(d_0=B_{\max}\), use the median version
of (9) at \(N=\lfloor b/d_*\rfloor\). For \(d_*=B_{\max}\) the
exponential factor is \(e^{-c B_{\max} Q}\). For a smaller selected
value the independent last gate failed with probability at most
\(C e^{-c B_{\max} Q}\). Both bounds absorb \(q r B_{\max}^2\),
so the selected shortfall has second moment at most
\[
 (C/q)\left[(f_i+\theta)/b+r^2/b^2\right].
\]
Summing over the actions and averaging over \(i\) proves (8) by
the packing argument. In using the draft one only needs
\(b\ge 2r B_{\max}\) to make all its batches legitimate. The
stronger assumption \(b\ge C r^{3/2}\) in its (9) was sufficient
for that purpose.

### B.4. Join the covers

Set \(b_* = C r^{3/2}/(\varepsilon\sqrt H)\), rounded up.
Since \(\varepsilon\sqrt{\min(L,r)}\le1\), this is at least
\(C r^{3/2}\). Use the coarse lists through the first \(j_*\ge0\)
with \(2^{j_*}r B\ge b_*\). They have log size at most
\(C b_* Q^2\) through that point. Start at zero and use (4),
first with the radius of \(h\), then with consecutive differences
for the same target. The total coarse cost is at most
\[
 \frac{C Q}{\sqrt{\eta m}}\left[\sqrt{\varepsilon B}
          +\sum_{j=0}^{j_*}\sqrt{rB\bar A_j}\right]
 \le C Q\sqrt{\frac{\varepsilon B L}{\eta m}}
                       (\sqrt L+B).
                                                               \tag{10}
\]
For the last step, sum the inverse square roots in (7) up to
\(2^j\asymp1/\varepsilon\) by integration, then use
\(j_*\le\log_2(1/\varepsilon)+C B\). This estimate avoids a
third power of \(L\) in the sample bound.

Jump directly from the last coarse center to the first fine center
at \(b_*\). Use the two covering errors plus the first bound in (5).
The coarse error costs at most the last term already counted in
(10). The new radius in (5) costs
\[
 \frac{C Q}{\sqrt{\eta m}}\sqrt{b_*}\,
       \varepsilon\sqrt{H/r}
 \le C Q\sqrt{\frac{\varepsilon}{\eta m}}\,(rH)^{1/4}.
\]
Double \(b\) from \(b_*\) to the first size at least \(m/Q^2\),
applying (8) and (4) to successive differences. Include the initial
fine error and final deterministic residual. The sum is bounded by
\[
 C Q\sqrt{\frac{\varepsilon}{\eta m}}
 \left[(rH)^{1/4}
       +\sqrt B\,\log(2+m/(b_* Q^2))\right].
\]
Indeed \(\sum r/\sqrt b\le C r/\sqrt{b_*}\). After integrating the
derivative and doubling as in A, replace \(m\) by \(s\), remove
\(\eta^{-1/2}\), and multiply by \(C r\). At the second size in
(2) the last logarithm is \(O(B+\log(2L))\) for a fixed multiplier.
Squaring the sum in brackets including (10) costs at most
\(C[\sqrt{rL}+B^2 L^2]\). For example
\(B^3 L\le B^2 L^2\) if \(L\ge B\), and otherwise
\(B^3 L\le B^4\le C\sqrt r\). A sufficiently large multiplier
gives (1). The proof uses no fine-scale width lemma.

## C. Information allocated across resolutions

There is a different way to chain (3). A code can pay for the
information an auxiliary sample supplies **about the next resolution**
given the previous resolution. An information budget across resolutions
then replaces one of the two logarithms in A. This argument is
independent of B and the width claims of the other drafts.

### C.1. A lemma for learning a vector from auxiliary observations

Take an arbitrary finite family of vectors \(F\) on \(m\) rows with
\(\|F\|_m^2\le R^2\). Each target comes with a law for a single
observation \(Z\) in a finite space. Assume that its relative entropy
to one common prior is at most \(D\), and from \(b\) independent
observations one fixed estimator \(T_b\) satisfies
\[
      \mathbb E\|T_b-F\|_m^2\le V/b,\qquad b=1,2,\ldots.
\]
Let \(k_0\ge 8D>0\), \(k_t=2^t k_0\), and let \(N\) be the least
nonnegative index with \(k_N\ge m\). For independent fair signs,
\[
 \mathbb E\max_F m^{-1/2}\sum_i \xi_i F_i
       \le C\left(R\sqrt{k_0}+\sqrt{N V D}\right).              \tag{11}
\]
One may include zero if it comes with a valid observation law, or
first subtract a fixed target to introduce zero and double the
radius, translating all the estimators. For absolute values one
then uses sign symmetry and bounds the fixed target separately.

**Proof.** Write \(X=\xi\) and choose a maximizing target \(F(X)\)
at each sign vector. Use arbitrary finite random variables in a
Markov chain
\[
 X=G_N\longrightarrow G_{N-1}\longrightarrow\cdots
       \longrightarrow G_0\longrightarrow G_{-1}=\mathrm{constant},
 \qquad I(X;G_t)\le k_t .
\]
Such chains exist, since \(I(X;X)=m\log 2\). The intermediate
channels may randomize. Set
\(F_t=\mathbb E[F\mid G_t]\), \(v_t^2=\mathbb E\|F-F_t\|_m^2\).
Choose a chain within \(\delta>0\) of the infimum of
\(\sum_{t=0}^{N-1}\sqrt{k_t}v_t\). For any such chain the left
side of (11) is bounded by
\[
     C\sum_{t=0}^N\sqrt{k_t}v_{t-1}.                            \tag{12}
\]
Indeed \(\mathbb E\|\mathbb E[X\mid G_t]\|_2^2\le 2I(X;G_t)\)
in the ordinary Euclidean norm by binary relative entropy and
subadditivity of entropy. In the pairing of \(X\) against
\(F_t-F_{t-1}\) replace \(X\) by \(\mathbb E[X\mid G_t]\)
using the Markov property, then apply Cauchy–Schwarz. The mean
squared norm of the difference in the uniform norm is
\(v_{t-1}^2-v_t^2\) by conditional independence. The constant
initial mean has zero expected pairing.

Write \(Z^b=(Z_1,\ldots,Z_b)\) for the first \(b\) observations
of an infinite sequence, independent of the chain given \(X\)
and conditionally i.i.d. from its target law. For \(0\le t<N\) put
\[
 J_t(b)=I(Z^b;G_{t+1}\mid G_{t-1}),\qquad
 U_t(b)=I(X;Z^b\mid G_t)/b.
\]
The chain rule gives \(J_t(b)/b=U_{t-1}(b)-U_{t+1}(b)\). Each
\(U_t\) is nonnegative, bounded by \(D\), and nonincreasing in
both \(t\) and \(b\). The bound follows by comparing the conditional
law of \(Z^b\) given \(X\) to the product prior. Monotonicity
in \(t\) follows from data processing. For monotonicity in \(b\),
use
\[
 U_t(b)=H(Z^b\mid G_t)/b-H(Z_1\mid X).
\]
The successive increments of the first entropy are nonincreasing
by conditional exchangeability and conditioning reducing entropy.
Thus for **any** nondecreasing positive integers \(b_t\), even
on a subsequence of levels, telescoping separately on the two
parities gives
\[
                  \sum_t J_t(b_t)/b_t\le 2D.                  \tag{13}
\]

Let \(a_t\) be the largest integer \(b\) with \(J_t(b)\le k_t/4\),
allowing infinity. There is at least one such integer, since
\(J_t(1)\le D\), and \(J_t(b)\) is nondecreasing. We claim
\[
                        \sum_{t<N} k_t/a_t\le 32D.             \tag{14}
\]
Group indices by a chosen minimizer of \(a_u\) over \(u\ge t\),
breaking ties by the largest such \(u\) and ignoring infinite
minima. The selected \(u\)'s have nondecreasing \(a_u\).
Each group's sum is at most \(2k_u/a_u\). Apply (13) at the
selected levels with lengths \(a_u+1\) and use
\(k_u<4J_u(a_u+1)\) and \((a_u+1)/a_u\le2\).
This gives (14).

**Change only level \(t\).** Preserve the joint distribution of
the chain with \(G_t\) omitted. In the new channel send
\(G'_t=(G_{t-1},W_1,W_2)\) from \(G_{t+1}\), where the \(W_j\)
are independent draws from the conditional law of \(Z^b\) given
\(G_{t+1}\), independent also of everything else given that
variable. Generate \(G_{t-1}\) by the original two-step channel
and simply read it out of \(G'_t\). All other channels and all
other distortions are unchanged. The draws use the posterior
mixture given the child. Each draw resamples its own latent target.
For \(b\le a_t\) the new channel is admissible, because
\[
 I(X;G'_t)\le I(X;G_{t-1})
      +I(G_{t+1};W_1,W_2\mid G_{t-1})
   \le k_t/2+2J_t(b)\le k_t.
\]
The second bound uses conditional independence and subadditivity.

Estimate \(F\) by the average of \(T_b(W_1),T_b(W_2)\).
Conditional on \(G_{t+1}\) the error about \(F_{t+1}\) has a squared
bias averaging at most \(V/b\), by Jensen applied to the original
\(T_b(Z^b)-F\). The variance of a single draw averages at most
\((v_{t+1}+\sqrt{V/b})^2\) by comparison to \(F_{t+1}\).
The two-draw average halves that variance. The error of \(F\)
about \(F_{t+1}\) is orthogonal to this new estimate given
\(G_{t+1}\). Hence, by the triangle inequality in the direct sum
of the three squared-error terms,
\[
 v'_t\le \sqrt{3/2}\,v_{t+1}+C\sqrt{V/b}.
\]
Near-optimality gives \(\sqrt{k_t}v_t\le\sqrt{k_t}v'_t+\delta\).
Let \(b\) rise to \(a_t\), taking limits when infinite. Summing
and moving the shifted term to the left is legitimate because
\(\sqrt{3/2}/\sqrt2<1\) and \(v_N=0\).
By Cauchy–Schwarz and (14) the resulting sum is at most
\(C\sqrt{NVD}+C N\delta\). Apply (12) and let \(\delta\) tend to
zero. This proves (11), including \(N=0\) by (12).

### C.2. Application to testing

At any fixed \(m,\eta\), use (3) and regard a block of \(r-1\)
labeled observations as one draw. Thus \(D=rQ,\ V=C Q\varepsilon/
\eta,\ R^2=\varepsilon/\eta\). Although the weight class in A is
infinite, retaining one attaining target per sign vector suffices,
or use arbitrarily close maximizers. Take \(k_0=8rQ^2\) in (11).
For absolute values the fixed-target term costs at most \(R\).
If the class is empty the derivative is zero. The exchange-pair
argument in A applies (11) to each oriented list. Its signed
supremum is bounded by the full-list one by inserting independent
mean-zero signs on unused coordinates and applying Jensen. After
integration and the usual geometric sum the result is
\[
 \mathbb E|(D_s\wedge\varepsilon)-(D_n\wedge\varepsilon)|
   \le C rQ\sqrt{(r\varepsilon/s)\log(2+s/(rQ^2))}.
\]
This proves the third sample size of (2). No finiteness or
cardinality bound on the public description of the randomized
channels was needed. They only bound the expected signed supremum.

## D. Combining the two arguments

In B we needed a common covering radius at every coarse scale.
The information argument permits using errors **averaged over the
same random target at every scale**. Also we can end the coarse
part when \(b\asymp Q/\varepsilon\). A larger gap in code sizes at
the join is harmless if the last coarse error is already at most
the first radius in (5).

### D.1. A truncated version of C.1

Choose any \(F=F(X)\) and finite \(G_N\) generated by a fixed channel
from \(X\) with \(I(X;G_N)\le k_N\). The auxiliary sequence used
to compute \(J_t\) is conditionally independent of this channel
given \(X\). The same argument as in C.1 gives
\[
 \mathbb E m^{-1/2}\langle X,F_N\rangle
 \le C\left[R\sqrt{k_0}+\sqrt{k_N}v_N+
       \sum_{t<N}\sqrt{k_t}\,e(b_t)\right],                    \tag{15}
\]
where \(e(b)^2=\mathbb E\|T_b(Z^b)-F\|_m^2\) and
\(b_t=\min(a_t,M)\) for a chosen positive integer \(M\).
More precisely take the supremum of the final sum over chains
within \(\delta\) of the infimum in C.1 and let \(\delta\downarrow0\).
The uniform bound below applies before that limit.
Indeed (12) now applies to the pairing with \(F_N\), the replacement
argument uses only the unconditional mean square error of the
estimator, and the right shift retains the last term involving
\(v_N\). By (14),
\[
             \sum_{t<N} k_t/b_t\le 32D+k_N/M.                 \tag{16}
\]
If \(k_0\ge 8D\lceil Q\rceil\), then
\(a_t\ge\lceil Q\rceil\) by \(J_t(b)\le b D\). With
\(M=2^{j_0}\lceil Q\rceil\) group the terms by
\(2^j\lceil Q\rceil\le b_t<2^{j+1}\lceil Q\rceil\).
Use the estimator at the left endpoint on each group, ignoring
extra observations. Within a group the sum of square roots of
the \(k_t\)'s is bounded by a constant times the square root of
their sum by geometric growth. Thus (16) and Cauchy–Schwarz give
the following bound on the last sum in (15), writing
\(n_j=2^j\lceil Q\rceil\).
\[
       C\sqrt{(D+k_N/M)\sum_{j=0}^{j_0} n_j e(n_j)^2}.        \tag{17}
\]
This uses the actually employed left-endpoint estimates in (15).
If there are no intermediate levels the sum is zero.

### D.2. The high scores

Take \(F=h\) of B.1 for targets \(x=x(X)\) maximizing the signed
pairing with the **full** centered score \(g\). For the estimator
in (6) set \(J\) to a sufficiently large multiple of
\(1+\log(r/H)\), rounded up to a multiple of eight. The same proof
replaces \(r^{-2}\) in \(a_i\) by \(H/r\), since the small-mean
factor there is \(C e^{-cJ}\). One observation now consists of
\(J\) independent blocks, thus \(D=J r Q\). Choose
\[
 j_0=\lceil\log_2(1/\varepsilon)\rceil,\quad
 M=2^{j_0}\lceil Q\rceil,\quad k_0=8D\lceil Q\rceil,\quad
 N=j_0.
\]
The fixed terminal channel \(G_N\) is an independent sample of
\(M\) observations conditional on \(X\). Its mutual information
is at most \(M D\le k_N\). In particular
\(v_N\le e(M)\le C\varepsilon\sqrt{H/(\eta r)}\) by (5)–(6)
and \(\mathbb E_w f\le\varepsilon\). The radius is
\(R=\sqrt{\varepsilon/(\eta r)}\).

To evaluate (17), the sum with the same target at each level
satisfies
\[
 \begin{split}
 \sum_j n_j e(n_j)^2
 &\le \frac{C Q}{\eta}
   \mathbb E_X\mathbb E_w\!
       \left[a_i f_i\sum_{j=0}^{j_0}\min(2^j f_i,1)\right]\\
 &\le \frac{C Q}{\eta}
   \mathbb E_X\mathbb E_w\!
       \left[a_i f_i(1+\log_+(f_i/\varepsilon))\right]
 \le \frac{C Q\varepsilon L}{\eta r}.
 \end{split}                                                  \tag{18}
\]
The middle inequality follows by summing a geometric series up
to \(2^j f_i=1\) and counting subsequent levels. The last uses
(5) on the large means and \(a_i=H/r\) elsewhere.
So (15)–(18) bound the normalized pairing with \(F_N\) by
\(C Q\sqrt{\varepsilon J L/\eta}\), including the two endpoint
terms.

### D.3. The join

Choose \(g^0\) the first fine center for \(g\) at
\(b_*=C r^{3/2}/(\varepsilon\sqrt H)\) as in B.4. Apply the
conditional-sign argument of (12) to the joint observation
\((G_N,g^0)\), of mutual information at most
\(k_N+C b_* Q^2\le C' b_* Q^2\). This last comparison follows from
\(J\le C\sqrt{r/H}\). By the triangle inequality
\[
 \left(\mathbb E\|g^0-F_N\|_m^2\right)^{1/2}\!
 \le C\eta^{-1/2}
       \left(\sqrt{B\varepsilon/b_*}+r/b_*
                    +\varepsilon\sqrt{H/r}\right)
\]
using (8), (5) and \(v_N\). Thus pairing \(g^0-F_N\) costs at
most \(C Q\sqrt{\varepsilon/\eta}\,[\sqrt B+(rH)^{1/4}]\).
The fine differences and residual are exactly as in B.4, with
the signed sum normalized by \(\sqrt m\) in place of \(m\).
For absolute values use the bounds on the expected signed maximum
and the expected negative minimum and add a fixed member's mean
absolute pairing. It costs at most
\(\sqrt{\varepsilon/(\eta r)}\). Return to exchange pairs as in C.2.

After integrating and doubling, this proves the bound
\[
 C r Q\sqrt{\varepsilon/s}
  \left[\sqrt{JL}+(rH)^{1/4}+
              \sqrt B\log(2+s/(b_* Q^2))\right]
\]
on the left of (1). For \(L\le r\),
\(J L\le C\sqrt{rL}\), and for \(L\ge r\), \(J L\le C L\).
At the fourth sample size in (2) the logarithm is
\(O(B+\log(2L))\) at a fixed multiplier. Its squared contribution
is bounded by \(C\sqrt{rL}\) since \(B^3\le C\sqrt r\),
\(B\le C\sqrt r\), and \(\log^2(2L)\le C\sqrt L\). Increasing
the multiplier proves (1).

## E. Removing the accuracy logarithm

The lead researcher suggested using a chain of posterior samples and
decomposing each nonnegative score by its size. I checked that the
construction works. Its simplest form gives \(O(r^5 Q^2/\varepsilon)\).
I give that deduction in E.3 and improve it by retaining a short
sequence of conditional means for each piece in E.4. Neither part
uses a centered estimator or an alphabet-specific width lemma.

### E.1. A fixed chain with a summable information budget

As before, \(X\) consists of the \(m\) fair signs, and one target
\(f=f(X)\) is selected for each realization. One observation \(Z\)
is a block of \(r-1\) labeled draws from its \(x\), with divergence
at most \(D=rQ\) to the common prior. With
\(u_j=64^{-j}\), take \(b_j=b_0 64^j\), where \(b_0\ge Q\) is
an integer multiple of three. At any finite depth \(T\), let
\(G_{T+1}=X\). Working backwards, draw \(G_t\) from the law of
\(Z^{b_t}\) given \(G_{t+1}\), independently of everything already
constructed conditionally on \(G_{t+1}\). Equivalently draw a new
latent \(X'\) from the conditional distribution given \(G_{t+1}\),
then take \(b_t\) independent observations at that target. These
channels are well-defined by induction. Use \(G_{-1}\) constant.
For computing mutual information keep a fresh sequence \(Z^b\)
independent of the entire chain given \(X\).

For \(k_t=I(X;G_t)\), data processing and the construction give
\[
 k_t\le I(G_{t+1};G_t)
      =I(G_{t+1};Z^{b_t})
      =J_t(b_t)+I(G_{t-1};Z^{b_t})\le J_t(b_t)+k_{t-1}.
\]
Here \(J_t\) is as in C.1. The equality on the right uses the
Markov chain \(Z^{b_t}\to X\to G_{t+1}\to G_{t-1}\).
Divide by \(b_t\), sum, and apply (13) to get
\[
                    \sum_{t=0}^T k_t/b_t\le (128/63)D.          \tag{19}
\]
The unconditional law of \(G_t\) is that of \(Z^{b_t}\), but its
coupling to \(X\) differs. Thus a direct substitution of \(G_t\)
into the error bound for observations at \(X\) would be invalid.

### E.2. Scores at a given size

Use continuous piecewise linear functions \(\psi_j\) on \([0,1]\)
that are one at \(u_j\), zero at the adjacent grid points, and
zero outside the resulting interval. At \(j=0\) there is only
the lower adjacent point. Set \(g_j(z)=z\psi_j(z)\).
These are nonnegative and sum to \(z\), with value zero at
\(z=0\). The terms after index \(J\) sum to at most \(u_J\).
Any consecutive sum \(g_I=\sum_{j\in I}g_j\) has a common absolute
Lipschitz bound, because within each interval the two active
slopes of the \(\psi_j\)'s are bounded by \(C/z\). Write
\(\bar f=\mathbb E_X m^{-1}\sum_i f_i\le\varepsilon/\eta\).

At \(z=f_i\), use the estimator \(T\) obtained by taking the median
of three independent minima in (3), on thirds of \(b_t\) blocks.
Its mean squared error is \(O(Qz/b_t)\). For \(y>0\)
\[
 \Pr(|T-z|\ge y)\le C\min(1,(Qz/(b_t y^2))^2),                \tag{20}
\]
by Chebyshev and two independent failures. For \(t\ge j\), the
mean absolute error \(e_{j,t}(z)\) of \(g_j(T)\) satisfies
\[
 e_{j,t}(z)\le
 \begin{cases}
 C\sqrt{Q/b_0}\,8^{-(t-j)}\sqrt{z u_j},
                 & z\ge u_j/128,\\
 C(Q/b_0)^2 64^{-2(t-j)} z^2/u_j,
                 & z<u_j/128 .
 \end{cases}                                                  \tag{21}
\]
Use Lipschitz continuity in the first case. In the second, a
positive estimate requires \(T\ge u_j/64\), and \(g_j\le64u_j\),
so (20) suffices. In particular (21) is valid for the top index
and for zero losses.

Let \(H_{j,t}=\mathbb E[g_j(f)\mid G_t]\) with coordinatewise
application. Put \(d_{j,t}=\mathbb E\|g_j(f)-H_{j,t}\|_{1,m}\),
where the norm is the average absolute value. Write \(e_{j,t}\)
for the bound in (21) integrated over \(X\) and a uniform coordinate.
Then \(d_{j,T+1}=0\) and
\[
                     d_{j,t}\le 3d_{j,t+1}+2e_{j,t}.           \tag{22}
\]
Indeed the true target differs from its conditional expectation at
the child by \(d_{j,t+1}\). The distance between that expectation
and its conditional expectation at the parent is at most twice the
error of approximating it by \(g_j(T(G_t))\), by conditional Jensen.
This last error is at most \(d_{j,t+1}+e_{j,t}\) under the posterior
resampling coupling. The child and resampled target have the original
joint law. The Markov property identifies the iterated expectation
with \(H_{j,t}\).

For an integer \(\ell\ge0\) take \(T=J+\ell\). Iterating (22)
and summing (21) yields
\[
       \sum_{j=0}^J d_{j,j+\ell}
             \le C\sqrt{Q/b_0}\,8^{-\ell}\bar f.               \tag{23}
\]
The time sums converge since \(3/8<1\). For each \(z>0\),
\(\sum_{u_j\le128z}\sqrt{zu_j}\le C z\), and
\(\sum_{u_j>128z}z^2/u_j\le C z\), both geometric.

### E.3. The original proposal and endpoint issues

Pair \(H_{j,j}\) with \(X\) using the conditional-sign inequality
of (12). By Jensen and \(g_j^2\le64u_jg_j\), the sum of the
normalized pairings is bounded by
\[
 C\sum_j\sqrt{k_j u_j\,\mathbb E_X m^{-1}\sum_i g_j(f_i)}
                 \le C\sqrt{D b_0\bar f}                      \tag{24}
\]
by (19) and Cauchy–Schwarz. For the signs normalized by \(1/m\)
divide this bound by \(\sqrt m\). The errors in this latter
normalization cost only the left side of (23) at \(\ell=0\)
plus \(u_J\), since the signs have absolute value one.

Two choices are needed for a uniform result. A fixed proportional
error at each thinning would accumulate with the number of
thinnings, and a direct integration of \(1/\eta\) would diverge.
At a parent of size \(m\) choose
\[
 b_0\asymp A r^2 Q (m/s)^{1/2}\eta^{-1/2},
 \qquad u_J\le A^{-1}\varepsilon(s/m)^{1/4}/r
\]
with \(A\) a sufficiently large absolute constant. Round \(b_0\)
up to a multiple of three. Multiplying by the derivative factor
\(r\), the two bounds become
\[
 C\left[
 \sqrt A\, r^{5/2} Q\sqrt{\varepsilon/s}
             + A^{-1/2}\varepsilon\right]
             (s/m)^{1/4}\eta^{-3/4}.
\]
They are integrable and summable over nested thinnings. As in C.2
the absolute supremum costs a constant factor and a fixed member
term, and both oriented lists are bounded by the full list by
Jensen, with \(m/l\le2\). Taking \(A\) large, then taking \(s\)
a sufficiently large multiple of \(r^5 Q^2/\varepsilon\), proves
(1). These choices verify the proposed strategy with no truncation
of the interpolation path.

### E.4. Reduce the power of the arity

Instead keep \(b_0\asymp Q\) and use
\[
 \ell=\left\lceil\log_8(A r(m/s)^{1/4}\eta^{-1/4})\right\rceil
\]
with the same \(J\) as above. The residue (23) has the needed
size. Expand \(H_{j,j+\ell}\) as \(H_{j,j}\) plus its consecutive
differences. The first terms are covered by (24). At each time
\(0\le t<T\) collect the differences whose indices belong to
\[
 I_t=\{0\le j\le J:\ j\le t<j+\ell\}.
\]
They are precisely the change in the conditional mean of
\(F^{(t)}=g_{I_t}(f)\) between \(G_t\) and \(G_{t+1}\).
In particular the \(L^2\) norm of this change, averaged over the
signs, channel and uniform row, is bounded by the corresponding
root mean squared error \(v_t^{(t)}\) of predicting \(F^{(t)}\)
from \(G_t\). This uses the same Markov orthogonality as (12).

Here is a localized bound for that prediction error. If \(I_t\)
is empty set \(M_t=0\) and omit the term. Otherwise write
\(a=\min_{j\in I_t} u_j/64\) and
\(c=\max_{j\in I_t}64u_j\), and put
\[
 M_t=\mathbb E_X \frac1m\sum_i f_i
       \left[\mathbf1_{\{a/2\le f_i\le2c\}}+
              \frac{f_i}{a}\mathbf1_{\{f_i<a/2\}}+
              \frac{c}{f_i}\mathbf1_{\{f_i>2c\}}\right].
\]
The last ratio is taken only where its indicator holds. Then
\[
 v_t^{(t)}\le C\sqrt{Q M_t/b_t},\qquad
          \sum_{t<T} M_t\le C(1+\ell)\bar f.                 \tag{25}
\]
For the first inequality estimate \(g_{I_t}\) by applying it to
the three-block median at any resolution \(p\ge t\). Its mean
squared error is at most \(C Q M_t/b_p\). On the middle range
use Lipschitz continuity. For \(z<a/2\), the error is bounded by
\(2|T-z|\mathbf1_{\{|T-z|\ge a/2\}}\) before squaring. Integrate
(20) to get \(C (Qz/b_p)^2/a^2\), bounded by
\(C(Qz/b_p)(z/a)\) because \(b_p a\ge b_0/64\).
For \(z>2c\), the amplitude \(c\) and
\(\Pr(|T-z|\ge z/2)\le C Q/(b_p z)\) give mean squared error at
most \(C(Qz/b_p)(c/z)^2\). For fixed \(t\), the root mean squared error
\(v_p^{(t)}\) at channel \(G_p\) satisfies
\[
 v_p^{(t)}\le 2v_{p+1}^{(t)}+C\sqrt{Q M_t/b_p}.
\]
Use the estimator on \(G_p\), and compare the true target and
posterior resample through their common conditional mean at
\(G_{p+1}\). Both conditional errors have norm \(v_{p+1}^{(t)}\).
Iterate from \(v_{T+1}^{(t)}=0\) using \(2/8<1\). This proves
the first claim. For the second, enlarge the interval \([a,c]\)
to \([64^{-t-1},64^{\ell-t}]\). For a fixed \(z>0\) the middle
range then occurs at most \(\ell+O(1)\) times. The remaining
two ratios form geometric tails. Enlarging the interval increases
the bracket, which proves the second claim.

By (12), (19) and (25), the sum of the normalized pairings with
all these differences is at most
\[
 C\sum_{t<T}\sqrt{k_{t+1} Q M_t/b_t}
       \le C\sqrt{D Q(1+\ell)\bar f},
\]
since \(b_{t+1}/b_t=64\). Returning to \(1/m\) normalization and
adding (24) and the residual, the derivative is therefore bounded
in expectation by
\[
 C r Q\sqrt{\frac{r(1+\ell)\varepsilon}{m\eta}}
       +\frac{C\varepsilon}{A}(s/m)^{1/4}\eta^{-3/4}.
\]
Here \(1+\ell\le C[\log(2Ar)+\log(m/s)+\log(1/\eta)]\).
Integration and summation give
\(C r Q\sqrt{r\varepsilon\log(2Ar)/s}+C\varepsilon/A\).
This proves the fifth size in (2).

## F. Removing the logarithm of the arity

Here is a further refinement of E.4 using B.3. The number of times
that a score occurs in a window is \(\ell\). It will only multiply
the first-projection energy term, which is smaller by a factor of
order \(r/B\). The other error term now decreases quadratically
in the inverse batch size and adds geometrically for each score.

### F.1. One-coordinate estimate

At resolution \(p\ge0\) write \(u=64^{-p}\) and use
\(C r\lceil Q\rceil/u\) independent labeled draws from \(x\).
Also supply \(\theta\) rounded down to the grid of spacing \(u\).
Write \(z=f_i\) and \(s_i=s_{(i,a_i)}\) for the active linear
influence norm of B.3. We can construct \(V_i\in[0,1]\) with
\[
 \mathbb E(V_i-z)^2
       \le C\left[(B s_i^2+z+\theta)u/r+u^2\right].            \tag{26}
\]
To verify this use B.3 with its \(b=C_1 r/u\), taking the minimum
of the penalized centered estimates before adding the rounded
\(\theta\) and clipping. The rounding itself costs at most \(u^2\).
The positive error is bounded at the active action by the first
line of (15) of [the arity draft](arity.md). For the negative error
sum the last display of B.3 over actions.

There is one adjustment at small \(b\). Use a dyadic maximum
\(B_{\max}\asymp C_2\min(B,\log(2/u))\) in the gates of the draft.
Choose \(C_2\) large before \(C_1\), so that \(b\ge 2r B_{\max}\)
by boundedness of \(u\log(2/u)\). All the median batches are then
legitimate. For \(d_0<B_{\max}\) the old estimate applies, and for
\(d_0=B_{\max}\) with \(B\le\log(2/u)\) use (9) just as in B.3.
In the remaining case with \(d_0=B_{\max}\), the proof of the
second line of (15) of the draft, **before** absorbing its exponential
factor, bounds the wrong-side mean squared error for each action by
\[
 \frac Cq\left(r^2/b^2+s_{ia}^2/b\right)e^{-c B_{\max}}
 \le \frac{C'}q(u^2+u)e^{-c B_{\max}}\le C''u^2/q.
\]
Here \(s_{ia}^2\le Cr\) suffices. This proves (26) at every
resolution, with \(O(bQ)\) observations as before.

### F.2. Information and approximation

Use the same construction as E with \(b_p=n_0 64^p\) counting
**single** labeled observations, \(n_0=C_3 r\lceil Q\rceil\).
The new \(G_p\) contains, with the resampled observations, the
rounded \(\theta\) of the **resampled target** at spacing \(u_p\).
The fresh sequence in (13) contains only single labeled observations.
The additional coordinate in \(G_p\) costs at most
\(\log(1+64^p)\) in the upper bound for \(k_p\) in E.1 by the
chain rule for information. Since that extra cost divided by
\(b_p\) is summable, (19) becomes
\[
              \sum_{p=0}^T k_p/b_p\le C Q,\qquad
              \sum_{p=0}^T k_p u_p\le C r Q^2.               \tag{27}
\]
All estimates of E.2 and (23) still hold, using a portion of the
observations divided into \(\lceil Q\rceil/u_p\) blocks up to a
fixed factor. The part of the pairing in (24) is now at most
\(C Q\sqrt{r\bar f}\) by (27).

Fix a nonempty \(I_t\) of E.4 with its \(a,c\), and \(p\ge t\).
In addition to (26), form the three-way median \(T_i\) of E.2
at resolution \(p\) from separate blocks, ensuring
\(\Pr(|T_i-z|\ge y)\le C(z u_p/y^2)^2\). Estimate \(g_{I_t}(z)\)
by
\[
 \mathbf1_{\{a/2\le T_i\le2c\}}\,
               g_{I_t}(\min(V_i,2T_i)).
\]
If \(a/4\le z\le4c\), the error while the gate passes follows
from (26), Lipschitz continuity and
\(\left|\min(V_i,2T_i)-z\right|\le |V_i-z|+(z-2T_i)_+\).
The last term has second moment at most \(C u_p^2\) by the
median tail. If the gate fails while the target is nonzero,
then \(a\le z\le c\), so \(|T_i-z|\ge z/2\), again costing
at most \(C u_p^2\) in expectation after squaring.
If \(z<a/4\), a nonzero estimate has size at most
\(2T_i\le4|T_i-z|\) on \(|T_i-z|\ge a/4\). Integration of the
fourth-power tail costs at most \(C u_p^2(z/a)^2\).
If \(z>4c\), use size at most \(c\) and \(|T_i-z|\ge z/2\),
costing \(C u_p^2(c/z)^2\).

Write \(\mathcal E\) for averaging over \(X\) and a uniform row.
Set
\[
 \begin{split}
 P_t&=\mathcal E\left[(B s_i^2+z+\theta)
                                \mathbf1_{\{a/4\le z\le4c\}}\right],\\
 R_t&=\mathcal E\left[\mathbf1_{\{a/4\le z\le4c\}}+
          (z/a)^2\mathbf1_{\{z<a/4\}}+
          (c/z)^2\mathbf1_{\{z>4c\}}\right],
 \end{split}
\]
with the last ratio used only where defined, and both quantities
zero for an empty \(I_t\). The mean squared error just proved is
at most \(C[(u_p/r)P_t+u_p^2R_t]\). The posterior comparison in
E.4 thus gives
\[
           (v_t^{(t)})^2\le C[(u_t/r)P_t+u_t^2 R_t].          \tag{28}
\]
Indeed each of the two root mean squared errors decreases by at
least a factor eight per step before the factor two in the
recursion.

### F.3. Summation

By the window count in (25) and the active energy bound in B.3,
\(\sum_t P_t\le C(1+\ell)B\varepsilon/\eta\).
For the second quantity,
\(\sum_t u_t R_t\le C\bar f\). For a fixed \(z>0\), the middle
range and the range \(z>4c\) have \(u_t\le256z\) since
\(a\ge u_t/64\), so those terms sum geometrically. In the
remaining range
\(u_t(z/a)^2\le C\min(u_t,z^2/u_t)\) also sums to \(C z\).
Zero scores contribute zero. By (27), (28) and Cauchy–Schwarz
the normalized pairing with the differences in E.4 costs at most
\[
 C\sqrt{\sum_{t<T} k_{t+1}u_t}
     \sqrt{\sum_{t<T}(v_t^{(t)})^2/u_t}
 \le C Q\sqrt{[r+(1+\ell)B]\varepsilon/\eta}.
\]
Here \(u_t/u_{t+1}=64\). Return to the derivative, use the same
\(\ell,J\) and residual as E.4, and integrate and sum as there.
Since \(B^2\le C r\), the final bound in (1) is at most
\[
 C r Q\sqrt{[r+B\log(2Ar)]\varepsilon/s}
       +C\varepsilon/A.
\]
Choose \(A\) first and then the sample multiplier to obtain the
sixth bound in (2). This improvement relies on the **elementary**
centered estimate, including the one-coordinate tail adjustment
in B.3 and F.1.

## Comparisons and scope

* [Blais and Seth, Theorem 1, precise form](https://arxiv.org/pdf/2403.18777#page=16)
  give \(O(qr^3\log^2(qr/\varepsilon)/\varepsilon)\) in the present
  parameter names. They use one predicate per unordered set and a
  binomial deletion scale. Copying a predicate to all orderings
  converts their promise to ordered loss at least
  \(\varepsilon[n]_r/n^r\). For \(n\ge C r^2\) this is at least
  \(\varepsilon/2\). Smaller populations can be read in full at
  the costs above. The converse for the lower bound uses conjunction
  as explained in [the earlier review](referee-arity.md).
* [Bernasconi et al., Definition 1.3 and discussion](https://arxiv.org/pdf/2608.00203#page=5)
  use the ordered power scale and discuss possible nearly linear
  arity dependence. Their [Theorem 6.2](https://arxiv.org/pdf/2608.00203#page=27)
  gives \(\widetilde O(r^{12}\log^2(q)/\varepsilon^7)\) for
  one-sided testing by independent repetitions. The lower bound
  in §4 of the draft rules out near-linear arity in this generality.
  The cap in (1) avoids a repetition cost for the new upper bounds.
* [Gishboliner and Shapira, Problem 2.8](https://arxiv.org/pdf/2508.16878#page=10)
  specifically ask about graph \(q\)-colorability. Use \(r=2\),
  equality as the forbidden pair on edges, and zero loss on nonedges.
  The first bound alone gives \(O(\log^2(2q)L^2/\varepsilon)\)
  vertices, answering the polylogarithmic-alphabet, nearly
  inverse-linear-accuracy subquestion affirmatively. The lower bound
  for arbitrary predicates does not settle optimal dependence for
  graph coloring. C improves this to \(O(\log^2(2q)L/\varepsilon)\)
  and E to \(O(\log^2(2q)/\varepsilon)\).
  On the graph scale of \(\varepsilon n^2\)
  monochromatic edges the ordered loss is \(2\varepsilon\).
  A random coloring leaves only a \(1/q\) expected fraction of
  monochromatic edges, so nonvacuous error ranges change with \(q\).
* The graph-specific comparisons are important here.
  [Kushnir and Shapira, Theorems 1.1–1.2 and Conjecture 1.3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol392-approx-random2026/html/LIPIcs.APPROX-RANDOM.2026.35/LIPIcs.APPROX-RANDOM.2026.35.html)
  give a lower bound \(\Omega(\log q/\varepsilon)\) and an upper
  bound \(O(q L/\varepsilon)\) for the canonical sample complexity,
  and conjecture the lower order. Their second intermediate goal
  asks for a single \(L\) together with polylogarithmic alphabet
  dependence. [Xu, v2, Theorem 1.1](https://arxiv.org/pdf/2610.31489v2#page=2)
  gives \(O(q\log q/\varepsilon)\), settling the fixed-\(q\)
  dependence. C meets the single-\(L\) intermediate goal by itself.
  E gives both intermediate goals simultaneously, with power two on
  \(\log(2q)\). One logarithm of the number of colors remains between
  this bound and the conjecture. The arbitrary binary CSP lower bound
  applies to a larger class than graph coloring.
* The fixed-arity and fixed-alphabet additive estimates in
  [Bei and Wu, Theorem 3](https://arxiv.org/pdf/2611.03468#page=6)
  concern a different accuracy regime. The recent application
  [Testing Implies Distance Estimation with Polynomial Loss](https://arxiv.org/abs/2611.04276)
  concerns conversion from graph testing to estimation. Searches
  through December 2026 for dense CSP satisfiability, one-sided
  testing, growing arity, alphabet dependence, and graph colorability
  did not locate a directly matching bound. This is a limited
  literature comparison, with no claim of priority.

All bounds count vertices. Exhaustive solution of the induced
subproblem may take exponential time. No benchmark, splitting
assumption or computational-efficiency claim is involved.

## Finite verification of the resampling step

On the same input version as this note, CPython 3.12.16, root lockfile
SHA-256 prefix `fbc425c3b208`. The following self-contained diagnostic
uses 256 choices of conditional Bernoulli parameters for a uniform
four-state \(X\). It evaluates all posterior channels at four sizes
\(1,2,4,8\). Counts are sufficient statistics of these ordered blocks,
so they preserve the mutual information. The ratio two makes
enumeration easier and changes the factor in (19) to four. It checks
1,024 information transitions and 3,072 instances of (22) with single
sample-minimum estimates. The latter recurrence allows any statistic.
Probabilities and mean absolute errors are exact fractions. Only
the entropy evaluations use floating point, with tolerance \(10^{-12}\).
Another 1,750 exact-fraction cases check the omitted hat tail, the
window mass in (25) and the geometric sum of \(u_t R_t\) in F.3.
There are no external data, splits, random seeds or fitted parameters.
The checks passed. They do not establish the asymptotic inequalities.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked --offline python -B -W error - <<'PY'
from fractions import Fraction as F
from itertools import product
from math import comb, log
from sys import version

def information(joint):
    px = list(map(sum,joint))
    py = list(map(sum,zip(*joint)))
    assert sum(px)==sum(py)==1
    return sum(float(cell)*log(float(cell/(p*q)))
               for p,row in zip(px,joint) for q,cell in zip(py,row) if cell)
def counts(b,p):
    return [comb(b,j)*p**j*(1-p)**(b-j) for j in range(b+1)]
def independent_pair(A,B):
    return [[sum(4*a*b for a,b in zip(x,y)) for y in zip(*B)] for x in zip(*A)]
def multiply(A,T):
    return [[sum(a*t for a,t in zip(row,col)) for col in zip(*T)] for row in A]
def condmean(A,Fx):
    return [sum(a*x for a,x in zip(col,Fx))/sum(col) if sum(col) else 0
            for col in zip(*A)]
def err(A,Fx):
    return sum(a*abs(x-h) for col,h in zip(zip(*A),condmean(A,Fx))
               for a,x in zip(col,Fx))
def hat(z,j):
    u = F(1,64**j)
    d = 63*u if z>u else 63*u/64
    return z*max(0,1-abs(z-u)/d)

def check(P):
    b=[1,2,4,8]
    Z=[[[p/4 for p in counts(k,t)] for t in P] for k in b]
    G=[None]*4+[[[F(i==j,4) for j in range(4)] for i in range(4)]]
    kt=[0]*4
    budget=0
    jsum=0
    for t in reversed(range(4)):
        joint=independent_pair(G[t+1],Z[t])
        channel=[[c/sum(row) for c in row] if sum(row) else [0]*len(row)
                 for row in joint]
        G[t]=multiply(G[t+1],channel)
        assert list(map(sum,zip(*G[t])))==list(map(sum,zip(*Z[t])))
        kt[t]=information(G[t])
    for t in range(4):
        new=information(independent_pair(G[t+1],Z[t]))
        old=information(independent_pair(G[t-1],Z[t])) if t else 0
        assert -1e-12 <= new-old and kt[t] <= new-old+(kt[t-1] if t else 0)+1e-12
        budget+=kt[t]/b[t]
        jsum+=(new-old)/b[t]
        for j in range(3):
            fx=[hat(min(p,1-p),j) for p in P]
            target=[hat(F(min(i,b[t]-i),b[t]),j) for i in range(b[t]+1)]
            e=sum(w*abs(x-h) for x,row in zip(fx,Z[t]) for w,h in zip(row,target))
            assert err(G[t],fx) <= 3*err(G[t+1],fx)+2*e
    assert budget<=2*jsum+1e-12 and jsum<=2*information(Z[0])+1e-12

for P in product([F(0),F(1,128),F(1,3),F(1)],repeat=4):
    check(P)
print(version.split()[0],"laws",4**4,"levels",4**5,"L1",3*4**5)

checks=0
for J,d in product(range(7),range(1,6)):
    u=lambda i: F(1,64**i)
    for j,scale in product(range(1,11),[F(1,4),F(1),F(4),F(16),F(63)]):
        z=scale*u(j)
        assert 0<=z-sum(hat(z,i) for i in range(J+1))<=u(J)
        M=R=0
        for t in range(J+d):
            a=u(min(t,J)+1)
            c=64*u(max(t-d+1,0))
            M+=min(1,z/a if z<a/2 else c/z if z>2*c else 1)
            R+=u(t)*((z/a)**2 if z<a/4 else (c/z)**2 if z>4*c else 1)
        assert M<=d+7 and R<=1024*z
        checks+=1
print("window checks",checks)
PY
~~~
