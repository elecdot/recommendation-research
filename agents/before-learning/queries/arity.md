# Arity in dense CSP sampling

25 December 2026 · Internal proof for review. The normalization here is
one bounded table on each ordered tuple of distinct vertices, with
missing tuples zero and denominator \(n^r\), as in
[Bernasconi et al., Definition 2.1](https://arxiv.org/pdf/2608.00203#page=7).
These are proposed proofs, without a priority claim.

## Results

Let \(r,q\ge2\). For additive estimation of the scalar optimum at
success probability \(2/3\), the following bounds hold, with absolute
constants. The lower bound assumes \(n\ge C_0r^2\) and sufficiently
small \(0<\varepsilon\le c_0\).

\[
\begin{aligned}
 s_{\rm lower}&=\Omega\!\left(\min\{n,
           r^{5/2}\log^2(2q)/\varepsilon^2\}\right),\\
 s_{\rm upper}&=O\!\left(\min\{n,
 \frac{r^2\log^2(2q)}{\varepsilon^2}
      [\sqrt r+\log(2r)\log^2(2/\varepsilon)]\}\right).
\end{aligned}                                                     \tag{1}
\]

The upper bound uses the induced optimum on a uniform subset, even
for signed tables in \([-1,1]\). The lower bound uses Boolean tables
and allows adaptive choices of distinct vertices and unrestricted
computation on all revealed types. The statistician can see all
tables whose vertices have been inspected. No information about
uninspected types is supplied.

**Full joint order, conditional on a local coding estimate.**
Section 5 gives a longer argument matching the first line of (1)
for all the stated parameters, using the exponential estimate
(7) of [the alphabet draft](alphabet.md). The new parts of
this extension still need independent review.

Without that extension the arity and alphabet order is sharp for
any fixed sufficiently small accuracy and, uniformly, throughout
\(\log(2/\varepsilon)\lesssim r^{1/4}/\sqrt{\log(2r)}\).
This includes inverse-polynomial accuracy as \(r\) grows. For very
small accuracy the second term of the upper bound can be wasteful.
Section 3 gives a separate \(O(r^4\log^2(2q)/\varepsilon^2)\) bound
conditional on the width lemma in [alphabet.md](alphabet.md). The
lower and first upper bounds in (1) do **not** use that lemma.
Section 4 gives a two-sided satisfiability testing lower bound of
\(\Omega(\min\{n,r^2\log^2(2q)/\varepsilon\})\).

The new lower bound uses two effects. A threshold near a binomial
mean amplifies a change in the density of active vertices by
\(\sqrt r\). A forbidden row-column pair is seen through order
\(r^2\) opportunities in one tuple. Their balance allows order
\(r^{3/2}\) independent groups of columns. The upper bound comes
from estimating centered first projections of a symmetric kernel
at its own maximizing labels. The relevant error has terms
\(\sqrt{\log(2r)/b}\) and \(r/b\) at a coding cost proportional to \(b\).
At the first useful resolution \(b\asymp r^{3/2}\), the latter term
matches the radius \(1/\sqrt r\).

## 1. A lower bound for every estimator

### 1.1 An experiment with two independent sets of hidden words

All word arithmetic is over the binary field. Take \(m\) row vertices
at uniformly hidden names. Divide most of the \(n-m\) remaining
vertices into \(2M\) equally sized pools indexed by
\((t,g)\in\{1,2\}\times[M]\), with unused vertices inert.
Randomly permute all names. A pool contains a fixed list of
length-\(h\) words \(w\) such that
\[
 \Pr_w(d\cdot w=1)\ge1/4\quad(d\ne0).
\]
Such a list of any length at least \(C h\) exists by independent
uniform draws, Hoeffding and a union bound. The same list works
in all pools. Each column label is an \(h\)-bit word \(b\).

For each of the two sides a row draws an independent uniform
\(z_t=(g_t,\ell_t)\in[M]\times[h]\) and an independent uniform
nonzero word \(y_t\). It also has bits \(\sigma_1,\sigma_2\).
Under the null these are independent fair bits. Under the alternative
choose independent uniform hidden words \(f_{t,z}\) for all sides and
indices, once for the whole experiment. The density of the pair of
bits relative to fair bits is
\[
 1+\delta(-1)^{\sigma_1+\sigma_2+
                   f_{1,z_1}\cdot y_1+f_{2,z_2}\cdot y_2},
 \qquad 0<\delta\le1 .                                          \tag{2}
\]
Rows are independent given the hidden words. Under the planted law
the two individual bits remain fair. Both equations
\(f_{t,z_t}\cdot y_t=\sigma_t\) hold with probability
\((1+\delta)/4\), and their sum holds with probability
\((1+\delta)/2\).

The column test for a row word \(a_t\) against a column of pool
\((t,g_t)\) is
\[
                         a_t\cdot w=b[\ell_t].                 \tag{3}
\]
For any choice of column labels, at most one word at a given
\((t,z)\) passes on **more** than \(7/8\) of the columns. Two
different words disagree on at least \(1/4\). Choose that word if
it exists, and any word otherwise, to form a list of representatives
\(u_{t,z}\). Every word different from its representative fails on
at least \(1/8\) of the pool. Conversely any prescribed list can
pass everywhere by using \(b[\ell]=u_{t,(g,\ell)}\cdot w\).
This is the hash test of [the free-game review](referee-freegames.md)
with an extra group index and two separate sides.

**Information bound.** Put \(P=M h^2\). If \(N\) is the number of
rows in an ordered list of \(s\) inspections, the second moment of
the alternative likelihood under the null is
\[
             \mathbb E(1+\delta^2 X_1X_2)^N,                  \tag{4}
\]
where \(X_1,X_2\) are independent, each an average of \(Mh\)
independent copies of
\[
 W=\frac{\mathbf 1_{\{d=0\}}-2^{-h}}{1-2^{-h}},
 \qquad d\text{ a uniform word}.
\]
Indeed square the mixture likelihood with independent lists
\(f,f'\) and average the two signs. The nonconstant term factors
over the two sides. Averaging over the nonzero \(y\)'s gives the
displayed variable for \(d=f_{t,z}+f'_{t,z}\). This proves (4)
conditional on the sampled kinds, whose law is common. Conditional
on the kinds, the columns have the same law in both experiments
and are independent of the row information. An adaptive strategy
can be simulated from this list and private randomness by uniform
permutation of the types, padding early stops if necessary.

We have \(\mathbb E W=0\), \(|W|\le1\), and
\(\mathbb E W^2\le2^{1-h}\). For \(|\lambda|\le h(\log2)/2\)
Taylor's formula gives
\(\mathbb E e^{\lambda W}\le1+C\lambda^2 2^{-h/2}\).
For larger \(|\lambda|\) use \(e^{|\lambda|}\).
Thus \(\mathbb E e^{\lambda W}\le e^{C\lambda^2/h}\)
and \(\Pr(|X_t|>v)\le2e^{-cPv^2}\).
For \(x\ge0\) the hypergeometric expansion gives
\(\mathbb E(1+x)^N\le(1+(m/n)x)^s\), since the probability that
any \(j\) specified positions are rows is at most \((m/n)^j\).
Using \(X_1 X_2\le(X_1^2+X_2^2)/2\), (4) is at most
\[
  \left[\mathbb E\exp\{s(m/n)\delta^2 X_1^2/2\}\right]^2.
\]
Integration of the preceding tail shows that this is \(1+O(c_1)\)
when \(s(m/n)\delta^2\le c_1 P\) and \(c_1\) is sufficiently small.
Hence the total variation between the two transcript laws is less
than \(1/4\). The two independent sides in (2) matter here, especially
with fixed \(h\) and many groups.

### 1.2 The payoff for estimation

Take \(m=\lfloor n/2\rfloor\). First suppose \(r\) is above a
sufficiently large absolute constant. A row may be inactive or
active with words \((a_1,a_2)\) satisfying
\(a_t\cdot y_t=\sigma_t\) on both sides. This requires only
\(1+2^{2h-2}\) labels, also sufficient for column labels. At
\(h=1\) the two words are forced on activation, so a binary
alphabet suffices. Extra labels duplicate existing options.

Reserve a constant \(b_0\) of the tuple slots, and split the
remaining slots into \(k\) and \(l\) nearly equal parts. Use the
first part to count active rows and the second to check columns.
A defect is a pair of an active row in the first part and a column
from either of its two requested pools in the second part which
fails (3). The Boolean table pays as follows.

* If the names in the reserved slots occur in increasing order,
  pay for at least \(\lceil k/8\rceil\) active rows in the first part.
* Otherwise pay for absence of defects.

Under uniform distinct tuples the mode is independent of all the
other positions, with threshold probability \(\lambda=1/b_0!\).
We take \(b_0\) sufficiently large and \(r\ge2b_0+8\). Thus
\(k,l\asymp r\) with bounds independent of \(b_0\). The payoff
conditional on distinctness is exactly
\[
          \lambda B(a)+(1-\lambda)(1-\Pr(\text{defect})),      \tag{5}
\]
where \(a\) is the number of active rows and \(B(a)\) is the
hypergeometric threshold probability on \(k\) draws from \(n\)
with \(a\) successes. The full score multiplies (5) by
\([n]_r/n^r\ge1-\binom r2/n\), writing \([n]_r\) for the falling
factorial.

**Threshold slopes.** Uniformly for \(0\le a<n\),
\[
 0\le B(a+1)-B(a)\le C\sqrt r/n.
\]
For \(|a/n-1/8|\le c/\sqrt r\) the difference is also at least
\(c'\sqrt r/n\). To see this, promote one failure to success.
The difference is \(k/n\) times the probability of exactly
\(j=\lceil k/8\rceil-1\) successes from \(k-1\) draws among the
remaining \(n-1\) vertices. This mass is at most a constant times
the binomial mass with parameter \(a/(n-1)\), by replacing the
two numerator falling factorials by powers and using
\([n-1]_{k-1}\ge c(n-1)^{k-1}\). The reverse comparison holds
when the parameter is bounded away from zero and one, by the same
product estimate in each numerator. The binomial mass is largest
at \(j/(k-1)\), where it is of order \(k^{-1/2}\) by Stirling.
A change of the parameter by \(O(k^{-1/2})\) from this interior
maximum costs at most a constant factor by Taylor expansion of
the log mass. This proves both estimates with \(n\ge C_0r^2\).

**Cost of dishonest activation.** Assume \(M\le r^{3/2}\).
With probability above \(0.999\), each side and group is requested
by at most \(C n/M\) rows. Indeed the counts are binomial with
mean \(m/M\), so the exceptional probability is at most
\(2M e^{-c n/M}\), small uniformly by increasing \(C_0\).
On this event, fix arbitrary labels and their representatives.
Call an active row bad if at least one answer differs from its
representative. Let \(d\) be the number of bad rows divided by
\(n\). Then
\[
              \Pr(\text{defect})\ge c_2\min\{1,\sqrt r\,d\}.
                                                                    \tag{6}
\]
For each bad row retain only its edges to failing columns on one
bad side. The directed graph so obtained has \(E\asymp n^2 d/M\)
edges and both degrees at most \(C n/M\). Count these edges in
the \(k\times l\) slot pairs by \(Z\). Its mean is
\(kl E/[n]_2\asymp r^2 d/M\). Two slot pairs using four
different positions contribute at most \(C(\mathbb E Z)^2\)
to the second moment. Those sharing one position contribute at
most \(C r^3 E(n/M)/[n]_3\le C(r/M)\mathbb E Z\).
The identical pairs contribute \(\mathbb E Z\). For \(d>0\)
Cauchy–Schwarz gives
\[
 \Pr(Z>0)\ge c\min\{1,r^2d/(M+r)\},
\]
which implies (6). The event used here controls every choice of
labels simultaneously.

**Separation.** Put \(a_0=\lfloor m/4\rfloor\) and
\(t=A\sqrt{P/n}\) for a large absolute \(A\). Under the null,
with probability at least \(0.999\), the fraction of rows
matching both equations of any prescribed representative list
is at most \(1/4+t\), simultaneously. This follows by Hoeffding
and a union bound over \(2^{2P}\) lists. Therefore
\(a\le a_0+1+mt+nd\). The threshold increment from the bad
rows is at most \(C\min(1,\sqrt r\,d)\). Choose \(b_0\) so
\(\lambda C\le(1-\lambda)c_2\). By (6) their entire gain is
absorbed by the defect term. The null optimum conditional on
distinct tuples is at most
\[
           (1-\lambda)+\lambda B(a_0)+C\lambda\sqrt r\,t .    \tag{7}
\]
Under the alternative use the planted representatives and activate
precisely the rows matching both equations. Every column test
passes. With probability at least \(0.999\) the matching fraction
is at least \((1+\delta)/4-t\) by Hoeffding. Provided
\(\delta\ge8t\) and \(\delta\le c_3/\sqrt r\), the lower
slope bound gives the conditional score at least
\[
           (1-\lambda)+\lambda B(a_0)+c_4\lambda\sqrt r\,\delta .
                                                                    \tag{8}
\]
Only the first \(\lfloor m\delta/8\rfloor\) increments need the
lower slope. All rounding errors are absorbed since
\(\delta\gtrsim1/\sqrt n\) and \(C_0\) is large.

### 1.3 Parameters and fixed population

Let \(H\) be the largest integer with \(1+2^{2H-2}\le q\),
so \(H\asymp\log(2q)\). Fix a large absolute \(D\), and then
a sufficiently large absolute \(K\), and put
\[
 T=\lfloor n/(K r)\rfloor,\quad
 M=\min\{\lfloor r^{3/2}\rfloor,T\},\quad
 h=\min\{H,\lfloor\sqrt{T/M}\rfloor\},\qquad
 \delta=D\max\{\varepsilon/\sqrt r,\sqrt{P/n}\}.
\]
Take \(C_0\) large enough that \(T\ge1\). Then
\(P=Mh^2\asymp\min\{r^{3/2}\log^2(2q),n/(K r)\}\)
and the column lists have length at least \(C h\).
Choose \(D\) to ensure (8) exceeds (7) by more than
\(2\varepsilon\) even after multiplying both by \([n]_r/n^r\).
This also ensures \(\delta\ge8t\). Increasing \(K\) and reducing
\(c_0\) ensure \(\delta\le c_3/\sqrt r\).
An estimator with success \(2/3\) on every instance yields a test
by thresholding between the two ranges. Both test errors are at
most \(1/3+0.002\). This contradicts the variation bound from
(4) for \(s\le c_1 P/\delta^2\). This budget is of order
\(\min\{n,r^{5/2}\log^2(2q)/\varepsilon^2\}\).
For the bounded range of smaller arities, use the direct
finite-population proof in [the free-game review](referee-freegames.md).
All constants remain absolute.

## 2. An upper bound from centered projections

### 2.1 The class needed by the scalar optimum

On a population of size \(m\), symmetrize the table by averaging
over permutations of the labeled positions and put zero on all
collisions. Denote the resulting symmetric kernel on
\(\mathcal H=[m]\times[q]\) by \(K\). It takes values in
\([-1,1]\). For a probability \(x\) on \(\mathcal H\) write
\[
 \theta_x=\mathbb E_{x^r}K,\qquad
 g_x(h)=\mathbb E_{x^{r-1}}K(h,\cdot)-\theta_x,\qquad
 f_x(i)=\max_a g_x(i,a).
\]
At weights \(w_i>0\) summing to one, the optimum of \(\theta_x\)
over \(\sum_a x_{ia}=w_i\) has a deterministic labeling
maximizer by multiaffinity. For such a maximizer,
\(g_x(i,a_i)=f_x(i)\) at its own labels, by changing just that
label. This property will be called the best response condition.

For \(0<\eta\le1\), let \(\mathcal F_\eta\) contain the \(f_x\)
with deterministic labels satisfying the best response condition
and \(\eta/m\le w_i\le2/m\). With \(\|\cdot\|_m\) the uniform
root mean square norm on the \(m\) vertices, the class has radius
at most \((r\eta)^{-1/2}\) about zero. Indeed the sum of the \(r\)
orthogonal first projections of \(K\) has variance
\(r\mathbb E_x g_x^2\le1\).

Here is the covering estimate. For \(b\ge C r^{3/2}\) there is
a deterministic list of log size at most
\(C b\log^2(2q)\) such that every \(f_x\in\mathcal F_\eta\)
is approximated in \(\|\cdot\|_m\) to error at most
\[
         C\eta^{-1/2}
          \left(\sqrt{\log(2r)/b}+r/b\right).                \tag{9}
\]
The construction uses a lower estimate of each action score.
Large-variance actions might spuriously win a maximum.
At active labels the averaged variance is small by symmetry.
We first prove the estimates that allow for this asymmetry.

### 2.2 Estimation of a centered projection at one coordinate

All auxiliary draws in this section are independent with law \(x\).
For a symmetric kernel \(L\) of order \(j\), let \(U(L)\) be its
average over all \(j\)-subsets of a batch of \(N\) observations.
Order zero means a constant. Write \(g_L\) for its centered first
projection and \(L^h=L(h,\cdot)\). On one batch define
\[
            \widehat g_L(h)=U(L^h)-U(L).
\]
For any such kernel bounded in absolute value by one and
\(N\ge2j\), we have
\[
     \mathbb E\|\widehat g_L-g_L\|_{L^2(x)}^2\le C/N .        \tag{10}
\]

For details, expand
\(L=\sum_{D\subseteq[j]} L_{|D|}(X_D)\) into its orthogonal
projections, with constant term \(L_0\). This expansion follows
by expanding the product of the commuting operators
\(E_i+(1-E_i)\), where \(E_i\) integrates slot \(i\).
Every positive-order component has mean zero in each argument.
Thus distinct sets of coordinates give orthogonal terms and
\(\sum_a\binom ja\|L_a\|_2^2\le1\).
Averaging a fixed order \(a\) over all \(N\) observations gives
variance \(\|L_a\|_2^2/\binom Na\). In the difference
\(\widehat g_L(h)-g_L(h)\), the order \(a\ge1\) terms are
\[
 -\binom{j-1}{a-1} U(L_a)
       +\binom{j-1}a U(L_{a+1}(h,\cdot)).
\]
An out-of-range term is omitted. Their integrated variances add,
including orthogonality in \(h\). Relative to the corresponding
kernel energies, their factors are
\[
 \frac{\binom{j-1}{a-1}^2}{\binom Na\binom ja}
 \le \frac{a^2}{j^2}(j/N)^a,\qquad
 \frac{\binom{j-1}a^2}{\binom Na\binom j{a+1}}
 \le \frac{a+1}{j}(j/N)^a .
\]
Both are \(O(1/N)\) since \(j/N\le1/2\). This proves (10).

For \(L=K\), at a fixed \(h\) including off-support coordinates,
write
\[
   v_h=(r-1)g_{K^h}-r g_K,\qquad s_h=\|v_h\|_{L^2(x)}.
\]
The following three estimates will be used.
\[
 \sup_h s_h^2\le C r,\qquad
 \mathbb E_{h\sim x}s_h^2\le C,\qquad
 \mathbb E(\widehat g_K(h)-g_x(h))^2
      \le s_h^2/N+C r^2/N^2.                                 \tag{11}
\]
The first follows by the first-projection variance bound for each
kernel separately. For the second, on the support of \(x\) one has
\(v_h=(r-1)K_2(h,\cdot)-g_K\), so orthogonality and the second
projection energy bound suffice. For the third, the degree-one
part on the batch is the empirical mean of \(v_h\).
For either kernel of order \(j=r-1,r\) the sum of higher-order
variances is at most \((j/N)^2\), since
\(\binom ja/\binom Na\le(j/N)^a\) for \(a\ge2\). This argument
uses the expansion of \(K^h\) in its own right and works for every
fixed \(h\).

There is also a data-based nonnegative \(\widehat s_h\) with
\[
               \mathbb E(\widehat s_h-s_h)^2\le C r^2/N.       \tag{12}
\]
Estimate the two projections defining \(v_h\) on a new batch
of size \(N\) by (10), then take the empirical root mean square
of this estimated function on another independent batch of size
\(N\). The empirical norm of the function error has expected
square \(O(r^2/N)\) by independence. For the true function, use
\((\sqrt z-s_h)^2\le(z-s_h^2)^2/s_h^2\) on its empirical second
moment and \(\mathbb E v_h^4\le16r^2s_h^2\). If \(s_h=0\) this
last error is zero. The triangle inequality proves (12).

### 2.3 Taking a maximum without paying a logarithm of the arity on the \(r/b\) term

Put \(D_N(h)=s_h^2/N+r^2/N^2\). From three independent batches
of size \(N\), use
\[
  L_N(h)=\widehat g_K(h)
                -C_*\big(\widehat s_h/\sqrt N+r/N\big).
\]
With a sufficiently large absolute \(C_*\), (11), (12) and
Chebyshev give
\[
 \Pr(L_N(h)>g_x(h))\le1/32,\qquad
 \mathbb E(L_N(h)-g_x(h))^2\le C D_N(h).                      \tag{13}
\]
Indeed outside probabilities at most \(1/64\) each, the raw
estimation error is at most \(C(s_h/\sqrt N+r/N)\) and
\(s_h\le\widehat s_h+C r/\sqrt N\).

Take a dyadic maximum \(B\asymp\log(2r)\) with a sufficiently
large constant. For \(d=1,2,4,\ldots,B\) let
\(N_d=\lfloor b/d\rfloor\ge2r\) and let \(J_d\) be an odd integer
of order \(d\log(2q)\) with a sufficiently large constant.
Let \(L_d^*\) be the median of \(J_d\) independent copies of
\(L_{N_d}\), and \(S_d^*\) the median of \(J_d\) independent
copies of \(\widehat s_h\) from (12) at size \(N_d\).
Use independent data for the entire \(L^*\) and \(S^*\) families.
Within either family the **same** data can be repartitioned for
different \(d\)'s and used at every \(h\). Thus the total number
of observations is \(O(b\log(2q))\).

For any fixed \(h,d\) the median has
\[
 \begin{split}
 \mathbb E(L_d^*-g_x(h))^2 &\le C D_{N_d}(h),\\
 \mathbb E(L_d^*-g_x(h))_+^2
             &\le C e^{-c J_d} D_{N_d}(h),\\
 \Pr\{|S_d^*-s_h|>A r/\sqrt{N_d}\}&\le C e^{-c J_d}.
 \end{split}                                                 \tag{14}
\]
For the first bound use at most twice the mean squared error
of the individual estimates. For the second, the probability that
the positive error squared exceeds \(z\) is at most
\(2^{J_d}\min(1/32,C D_{N_d}(h)/z)^{J_d/2}\), by (13).
Integrate at a split \(z=32 C D_{N_d}(h)\), taking \(J_d\ge5\).
The last bound follows from (12) with a large \(A\) and the same
majority argument.

At coordinate \(h\) choose \(d_*\) as the largest dyadic \(d\)
passing \(S_d^*\ge2A r/\sqrt{N_d}\), defaulting to one.
Use \(L(h)=L_{d_*}^*(h)\). This gives
\[
 \begin{split}
 \mathbb E(L(h)-g_x(h))^2
    &\le C(B s_h^2/b+r^2/b^2),\\
 \mathbb E(L(h)-g_x(h))_+^2
    &\le (C/q)(1/b+r^2/b^2).                                \tag{15}
 \end{split}
\]

Here are the details of the selection. Write
\(w=s_h\sqrt b/r\). For \(d>C w^2\) with \(d>1\),
selection implies a failed accuracy event in (14), so
\(\mathbb E d_*^2\le C(1+B w^2)\) by summing over dyadic
values, using \(d^2\le C B w^2\) below the cutoff.
The independent first family and (14) give the first bound in
(15). For the second let \(d_0\) be the largest dyadic at most
\(\min(B,c' w^2)\), or one if none, with \(c'\) sufficiently
small. When \(d_0>1\), the gate at \(d_0\) passes except with
probability at most \(C e^{-cJ_{d_0}}\). The expectation in the
second line of (15), by independence, is bounded by
\[
 C\frac{r^2}{b^2}
    \mathbb E[e^{-cJ_{d_*}}(d_* w^2+d_*^2)]
 \le \frac{C}{q}\frac{r^2}{b^2}(1+w^2)e^{-c'' d_0}.
\]
For \(d_*\ge d_0\) this follows by exponential decay, and for
\(d_*<d_0\) by the failed gate at \(d_0\). If \(d_0<B\) then
\(w^2\le C d_0\). If \(d_0=B\), use
\(r^2 w^2/b^2=s_h^2/b\le C r/b\) and choose the constant in
\(B\) sufficiently large. This proves (15).

Form \(\widehat f(i)=\max_a L(i,a)\). For the positive part of
the error squared, sum the second line of (15) over the \(q\)
actions. For the negative part use the first line at the active
label, then integrate over the vertices using
\(w_i\ge\eta/m\) and (11). The result is
\[
      \mathbb E\|\widehat f-f_x\|_m^2
        \le C\eta^{-1}(B/b+r^2/b^2).
\]
To get the list in (9), use the product of uniform laws on
\(\mathcal H\) as a common prior on the auxiliary observations.
Their actual product law has divergence at most
\(C b\log^2(2q)\) from the prior because \(x_{ia}\le2/m\).
The estimator is a function of observations and the fixed kernel.
By Markov an error ball of the indicated radius around \(f_x\)
has actual probability at least half. Binary data processing
then gives prior mass at least \(\exp[-C b\log^2(2q)]\) to
that ball. A maximal disjoint packing of these balls gives the
desired covering at twice the radius. These auxiliary observations
are only used to prove the existence of a cover.

### 2.4 From the cover to vertex sampling

Thin uniformly from \(m\) to \(l\in[m/2,m]\). Put
\(w_i=1/m\), \(w'_i=\mathbf1_{i\in S}/l\).
Along \(w(t)=(1-t)w+t w'\), the optimum is the maximum of
finitely many polynomials. For almost every \(0<t<1\) its
derivative is that of an attaining labeling, namely
\[
        r\sum_i(w'_i-w_i) f_x(i),\qquad
          f_x\in\mathcal F_{1-t}.                           \tag{16}
\]
The constant term cancels since the weights sum to one. The
symmetry of \(K\) accounts for the factor \(r\). The class depends
only on the original population and \(t\), so we can bound the
derivative by a fixed supremum and integrate. The endpoint with
zero weights is handled by continuity.

For fixed \(\eta\) symmetrize the process
\(\sum_i(w'_i-w_i)f(i)\) using an independent uniform subset
in place of \(w\) and Jensen. Conditional on the intersection,
union, and a uniform matching of the symmetric difference,
independent orientations generate the two lists of exchanged
vertices. For any fixed vector \(g\), the conditional signed
sum has variance proxy at most
\(2m\|g\|_m^2/l^2\le8\|g\|_m^2/m\). Hence the expected
maximum absolute sum over a list of size \(L\) and radius \(R\)
is at most \(C R\sqrt{\log(2L)/m}\) by the exponential
moment bound. Any residual has absolute sum at most
\(C\|g\|_m\) by Cauchy–Schwarz.

Put \(Q=\log(2q)\), \(b_0'=C r^{3/2}\), and
\(b_j'=2^j b_0'\). Use (9) at these resolutions up to the
first \(J\ge0\) with \(b_J'\ge m/Q^2\). Start from zero.
The first level costs at most
\(C\eta^{-1/2}Q r^{1/4}/\sqrt m\) by the class radius.
At level \(j\ge1\) take all differences of consecutive
approximants used for a common target, of radius at most twice
the preceding error. Their contribution is at most
\[
  C\eta^{-1/2}\frac Q{\sqrt m}
          \left(\sqrt{\log(2r)}+r/\sqrt{b_j'}\right).
\]
The final residual satisfies the same bound at level \(J\),
including \(J=0\), by \(b_J'\ge m/Q^2\). Summing and
integrating (16), using \(\int_0^1 (1-t)^{-1/2}\,dt=2\),
gives an expected absolute change at most
\[
 C\frac{r Q}{\sqrt m}
 \left[r^{1/4}+\sqrt{\log(2r)}
           \log\!\left(2+\frac{m}{Q^2 r^{3/2}}\right)\right].
                                                                    \tag{17}
\]
Use nested uniform restrictions with sizes obtained by doubling
from \(s\) to \(n\), truncating the last step, then taking the
subsets in reverse order. The sum of (17) over these steps is
bounded by the same expression with \(m=s\) and a larger
absolute constant, by geometric decay even with the logarithm.
At the uncapped sample size in (1), the logarithm is
\(O(\log(2r)+\log(2/\varepsilon))\) for a fixed choice of
multiplicative constant. Use \(\log^{3/2}(2r)\le C r^{1/4}\).
Taking the multiplicative constant sufficiently large makes the
bound at most \(\varepsilon/3\), since its square root dominates
its logarithm. Markov gives success at least \(2/3\).
At the population cap sampling is exact.

## 3. A separate bound with no logarithm of inverse accuracy

This section assumes the proof of (1) in
[the alphabet draft](alphabet.md), using its SHA-256
`2b1f497b082d35641545ffa519c936cd42a8545f9b89888b83d75e0aa4dcf447`.
Here is a reduction that leaves that lemma unchanged as a black box.
For a finite set of columns \(e\) with probability \(\rho\), consider
the scores \(\max_{a\le q}\sum_e z_e A_{iae}\),
\(|A_{iae}|\le1\), for all probability laws \(z\le D\rho\).
Their signed width is at most
\(C\log(2q(1+D))\|c\|_2\).

One proof uses the entropy accounting in the draft. Treat \(z\)
as a single simplex variable with its actual column index set.
The only use of its cardinality in §§2–7 is the total entropy
drop of its nested conditional means in (6). This is at most
\(\mathbb E\operatorname{KL}(Z\Vert\rho)\le\log D\), by
subtracting the nonnegative divergence of the initial mean.
Every subsequent occurrence of \(\log(2v)\) as an entropy bound
can therefore use \(\log(2D)\).

Alternatively, to use only the **statement** of the width lemma,
let each block be a list of \(k=\lceil D\rceil\) independent
columns drawn from \(\rho\), with the induced product probability
on the lists. In a list accept each position independently with
probability \(z_e/(D\rho_e)\) at a realized \(e\), and take the
first accepted position, or an additional zero action if none.
This prescribes a probability law on the \(k+1\) actions in
each block, common to all rows. The selected column has sublaw
\([1-(1-1/D)^k]z\), and the bracket is at least \(1-e^{-1}\).
Positive homogeneity of the maximum proves the stated bound.
The zero action also permits the usual passage to absolute values
by sign symmetry.

For the derivative (16) one may use uncentered scores since the
constant cancels. Take \(e\) to be an ordered list of \(r-1\)
labeled vertices, \(\rho\) the uniform product law on these lists,
and \(z=x^{r-1}\). Since \(x_{ia}\le2/m\), one has
\(D=(2q)^{r-1}\). The two oriented lists of exchanged vertices
give two applications of the width bound with coefficient norm
at most \(\sqrt{m}/l\). Integrating (16) and doubling as above
bounds the expected absolute error by
\(C r^2\log(2q)/\sqrt s\). Thus the order
\(\min(n,r^4\log^2(2q)/\varepsilon^2)\) suffices.
The improvement over thinning by factors \(1+O(1/r)\) comes
from paying the **logarithm** of the density ratio and preserving
unit total mass at every point of the interpolation.

## 4. Satisfiability testing

Under the same information model, distinguishing satisfiable
Boolean instances from instances requiring at least
\(\varepsilon n^r\) constraint deletions takes
\[
               \Omega(\min\{n,r^2\log^2(2q)/\varepsilon\})
                                                                    \tag{18}
\]
vertices, also for two-sided error. Use
[the ordered convention of Bernasconi et al., Definition 1.3](https://arxiv.org/pdf/2608.00203#page=5).
The arity factor here concerns that normalization.
[Blais and Seth, Theorem 1](https://arxiv.org/pdf/2403.18777#page=2)
use a binomial normalization and different parameter names.

For \(r\ge3\), take \(M=\lfloor(r-1)/2\rfloor\) and
\[
 m=\max\{K M,\lceil D\varepsilon n/r\rceil\},\qquad
 h=\min\{H',\lfloor\sqrt{m/(K M)}\rfloor\},\qquad
 \delta=1,
\]
where \(H'\) is the largest integer with \(2^{2H'-1}\le q\).
Here \(K,D\) are large absolute integers and \(C_0\) is large
and \(c_0\) small enough that \(rm/n\le1/8\).
The experiment in §1.1 again has sufficiently long column lists.
Use the same two tests (3). All row labels now denote pairs
satisfying just the sum equation
\[
         a_1\cdot y_1+a_2\cdot y_2=\sigma_1+\sigma_2 .
\]
There are exactly \(2^{2h-1}\) such pairs, enough also for the
column labels. There is no inactive row option. A distinct tuple
accepts identically unless it has exactly one row and hits both
of that row's requested pools in its other positions. In that
case require the column test for the first hit of each side.

The alternative satisfies every constraint using the hidden words.
Under the null, with probability above \(0.999\), every list of
representatives satisfies the sum equation on at most \(3/4\)
of the rows, since a union bound costs \(2^{2P}\) and
\(P=M h^2\le m/K\). For every remaining row a nonrepresentative
answer fails on at least \(1/8\) of one requested pool. Conditional
on both hits, the first column from each pool is uniform within
it, by symmetry. The probability of both hits given exactly one
row is bounded below by an absolute constant. In fact the pool
size \(L=\lfloor(n-m)/(2M)\rfloor\) satisfies
\((r-1)L/(n-m)\ge0.99\) by the population bound. The union
bound on missing either pool gives success at least
\(1-2e^{-0.99}\). The fraction of all tuples with exactly one
row and all vertices distinct is
\[
     (rm/n) [n-m]_{r-1}/n^{r-1}\ge c\,rm/n
\]
by the product estimate. This fraction and the two-hit probability
are the same for every row. Consequently the null requires
deleting at least \(c' (rm/n)n^r\ge\varepsilon n^r\) constraints
for \(D\) large enough. Apply (4) with \(\delta=1\).
The budget \(nP/m\) has the order in (18) since
\(P\asymp\min(M\log^2(2q),m/K)\).
For \(r=2\) use [the direct proof in the free-game review](referee-freegames.md).
For an algorithm defined only under the promise, cap the budget
and extend its behavior off the promise arbitrarily, adding the
exceptional mass to its error in the testing reduction.

## 5. Proposed removal of the remaining accuracy logarithm

**Further proof for independent checking.** This section uses the
exponential coding estimate (7) of [alphabet.md](alphabet.md).
It is logically separate from §§1–4. Subject to that estimate, the
argument below gives the fully matching upper bound
\[
              O(\min\{n,r^{5/2}\log^2(2q)/\varepsilon^2\}).
                                                                    \tag{19}
\]
The main extra ingredient is an asymmetric version of the width
argument. For an ordinary maximum of \(u\) linear forms with
column entropy budget \(D\ge1\), it costs
\[
 C\sqrt{D\log(2u)
             [1+\log(1+D/\log(2u))]}.
\]
The weighted version below also discounts actions that very rarely
win. Both features matter in applying the result to centered
projections. I give details of this longer route so that the
simpler proof in §2 can be assessed independently.

The route to (19) has three steps.

1. Gaussian coupling controls the sum of the coding errors at
   different resolutions, provided the coordinate weights used
   at each resolution are determined by the preceding level and
   only increase. Equations (20)–(24) do not use the alphabet
   draft.
2. In (25)–(29) apply that estimate to the running maxima of the
   conditional probabilities of the winning actions. The
   exponential estimate from the alphabet draft handles unusually
   large increases in those probabilities.
3. Equation (30) is the desired sign bound. Use the elementary
   cover of §2 down to a resolution polynomial in the arity.
   Beyond that resolution use centered empirical projections,
   clipped around estimates recorded at that resolution. Rare
   tails admit a series expansion in bounded tables. A difference
   of two convex maxima keeps the uncompressed scores available
   on the small set of rows where the estimates are inaccurate.

### 5.1 Gaussian quantization and a change of law

For a finitely supported Euclidean random vector \(X\) put
\[
  W(X)=\sup\mathbb E\langle G,X\rangle ,
\]
the supremum over couplings with a standard Gaussian. Translation
of \(X\) leaves this unchanged. Two elementary facts are useful.

**Quantization.** If \(\|X\|\le R\), there is a partition into
at most \(\exp(C k)\) cells, for any \(k\ge1\), of mean distance
to the corresponding conditional means at most
\[
              C W(X)/\sqrt k + C R e^{-k}.                     \tag{20}
\]
For a probability law \(P\) in place of the Gaussian, with finite
first moment, the analogous coupling supremum is
\[
     \min_{b}\left\{\mathbb E_{H\sim P}
      \max_x(\langle H,x\rangle-b_x)+\mathbb E b_X\right\}.    \tag{21}
\]
Here the \(x\)'s range over the positive-mass support. For clarity,
subtract the smallest \(b_x\) from all entries. The objective
then tends to infinity with the largest entry, so it has a minimum.
The set of possible unconditional choice probabilities from
randomized maximizers is compact convex, by grouping \(H\) by
its finite set of ties. It contains the law of \(X\) at the
minimum. Otherwise separation gives a negative directional
derivative, since the derivative of a pointwise maximum is the
maximum derivative on the ties. This constructs the required
coupling and proves duality.

For standard Gaussian \(P\), translate \(b\) so the expected
maximum in (21) is zero. Then \(b_x\ge0\),
\(\mathbb E b_X=W(X)\), and the Gaussian expected maximum
of \(\langle G,x\rangle\) over \(b_x\le v\) is at most \(v\).
A separated list of \(L\ge2\) vectors at pairwise distance
at least \(d\) has Gaussian expected maximum at least
\(c d\sqrt{\log L}\). Indeed compare the centered Gaussian
scores to independent normals of variance \(d^2/2\).
Interpolate their covariance matrices and use the smooth maximum
\(\beta^{-1}\log\sum_i e^{\beta x_i}\). Gaussian integration
by parts gives derivative \(\beta/4\) times the expected sum
of the increases in pairwise squared distances weighted by the
products of the two softmax probabilities. It is nonnegative.
Let \(\beta\to\infty\) and use the elementary independent
normal maximum estimate, obtained by integrating the normal tail
(or bounding the probability of exceeding
\(\sqrt{\log L}\) for large \(L\) after standardization, and
using the two-variable case for small \(L\)).
Therefore each dyadic bin of \(b_x\) between \(R e^{-k}\)
and \(R e^k\), including a lowest bin down to zero, has a cover
of size \(\exp(Ck)\) at radius \(C v/\sqrt k\) with \(v\) its
upper endpoint. The remaining upper tail costs at most
\(2e^{-k}W(X)\) in mean distance by Markov. There are \(O(k)\)
bins, and replacing centers by conditional means costs at most
a factor two. This proves (20), with the zero case immediate.

**Distorted Gaussian.** Suppose \(P\) has density at most \(e^d\)
relative to the standard Gaussian. For \(a\ge1\),
the coupling supremum for \(P\) in (21) is at least
\[
       W(X)- C\sqrt{a+d}\,\mathbb E\|X\|-C R e^{-a}.          \tag{22}
\]
We recall a short concentration proof. For a Lipschitz function
\(F\) with constant \(L\), interpolate between two independent
standard Gaussians by \(G\sin t+G'\cos t\), \(0\le t\le\pi/2\).
At each \(t\) the velocity is an independent standard Gaussian.
Jensen in the independent endpoint and then along the integral
of the derivative bounds the centered moment generating function
by \(\exp(\pi^2 L^2\lambda^2/8)\). Smooth approximation suffices
for general Lipschitz functions. Consequently tails are bounded
by \(2e^{-c v^2/L^2}\). In particular a set of Gaussian mass
at least \(e^{-b}\), \(b\ge1\), has a \(C\sqrt b\)-neighborhood
of mass at least \(1-e^{-b}\), by applying both tails to distance
from the set.

For arbitrary dual prices let
\(F(z)=\max_x(\langle z,x\rangle-b_x)\) and
\(F_-(z)=\max_x(\langle z,x\rangle-b_x-C\sqrt{a+d}\|x\|)\).
If \(P(F\le s)>e^{-2(a+d)}\), then
\(\Pr(F(G)\le s)\ge e^{-3(a+d)}\). By the neighborhood
bound, \(\Pr(F_-(G)\le s)\ge1-e^{-2(a+d)}\)
for a sufficiently large constant. Hence at every threshold
the distribution function of \(F(H)\) is at most that of
\(F_-(G)\) plus \(e^{-2(a+d)}\). Integrate this comparison
within \(C' R\sqrt{a+d}\) of \(\mathbb E F(G)\).
Outside, the only losses concern the lower tail of \(F(H)\),
controlled by Gaussian concentration times \(e^d\), and the
upper tail of \(F_-(G)\le F(G)\). Thus
\(\mathbb E F(H)\ge\mathbb E F_-(G)-C R e^{-a}\).
Apply (21), using the prices \(b_x+C\sqrt{a+d}\|x\|\)
for the Gaussian, to prove (22).

### 5.2 A predictable weighted coding estimate

Fix nested finite partitions \(\mathcal G_t\) at levels
\(T-1,\ldots,N\), with \(k_t=2^t\), \(T\ge1\), and
\(\log|\mathcal G_t|\le C_* k_t\). The first partition is
called the root partition. Unless specified otherwise, the
deterministic data below can depend on the root atom. Let \(Z\)
be a random probability vector revealed at level \(N\), with
\(\mathbb E\operatorname{KL}(Z\Vert\rho)\le D\) for a root-known
prior \(\rho\), \(D\ge1\). Put
\(M_t=\mathbb E[Z\mid\mathcal G_t]\).
Let \(A\) be a matrix with entries in \([-1,1]\).
For \(T\le t<N\) let \(\alpha_t\) be nonnegative coordinate
weights on its output, known at \(\mathcal G_{t-1}\), increasing
coordinatewise along each path, with
\(\mathbb E\sum_h\alpha_{t,h}\le U\), \(U\ge1\).
Write \(a_t=\sum_h\alpha_{t,h}\), and
\(\|v\|_\alpha^2=\sum_h\alpha_h v_h^2\).

For any integer \(l\ge0\), there are codes at levels
\(t\ge\max(T,l)\), functions of \(\mathcal G_{t+1}\), with
conditional log size at most \(C k_t 2^{-l}\) on each parent
\(\mathcal G_{t-1}\), such that
\[
 \sum_{t\ge\max(T,l)}^{N-1}\sqrt{k_t}\,
    \mathbb E\|A(M_{t+1}-M'_t)\|_{\alpha_t}
 \le C(C_*)\,(1+l)2^{l/2}\sqrt{D U}.                         \tag{23}
\]
Here \(M'_t\) is the conditional mean after observing the parent,
this code, and any further information between the parent and
\(\mathcal G_{t+1}\). The code size constant is independent of
\(C_*\).

**A budget for conditional Gaussian maxima.** On a parent at
level \(t-1\), write
\(X=\operatorname{diag}(\sqrt{\alpha_t}) A M_{t+1}\).
For any partition \(C\) of its children (the atoms at \(t+1\)),
let \(W_C\) be the average of \(W(X\mid C)\) and
\(d_C=\mathbb E\|X-\mathbb E[X\mid C]\|\) on this parent.
For integers \(j\ge0\) and \(t\ge\max(T,l+j)\), define
\[
  P_{tj}=\max_C\{W_C-\delta\sqrt{2^{t-l-j}}\,d_C\},
\]
where \(\delta>0\) is a small fixed constant. Single-child
cells show \(P_{tj}\ge0\). We claim
\[
    \sum_{t\ge\max(T,l+j)}^{N-1}\mathbb E P_{tj}
       \le C(C_*,\delta)(1+l+j)\sqrt{D U}.                    \tag{24}
\]

To prove it, take one residue class of \(t\) modulo
\(L=l+j+L_0\), where \(L_0\ge3\) is a sufficiently large
constant depending only on \(C_*,\delta\). Choose a maximizing
partition \(C\) on each selected parent. Generate a path with
the prescribed marginal law, coupling it to an accumulated
Gaussian vector \(H\), initially zero. Between selected steps
use the ordinary conditional transition, independently of the
Gaussian history given the reached node. At a selected step
\(t\), from the reached parent do the following.

1. Choose the cell of \(C\) with its conditional probability,
   independently of the Gaussian history given the parent.
2. Add a fresh independent centered Gaussian to \(H\), of
   diagonal covariance \(\alpha_t-\alpha_u\), where \(u=t-L\)
   is the preceding selected step. At the first step subtract zero.
3. Conditional on the parent and chosen cell, couple the child
   with its correct conditional law to the accumulated \(H\)
   using the maximizing coupling in (21). Use the standardized
   \(H\) on the positive coordinates of \(\alpha_t\), and
   target \(X-\mathbb E[X\mid C]\). Children with coincident
   targets can be sampled by their conditional probabilities.

For the first selected step the standardized vector is Gaussian.
At a later one, let \(B\) be the reached child at level \(u+1\).
Conditional on the current parent and cell, the standardized vector
has density at most \(1/\Pr(B)\) against the standard Gaussian.
Indeed the path to \(B\) fixes all the preceding covariance
increments. The joint law of the Gaussian increments
and this path is dominated by the product Gaussian
law for that fixed path, since all transition probabilities are
at most one. Conditioning divides by \(\Pr(B)\). Subsequent
ordinary transitions and the cell draw are independent of the old
increments given the path. Convolution with the new independent
increment gives the asserted domination after standardization,
also when some coordinates had variance zero before.

Thus the expected gain at this step,
\(\mathbb E\langle H,A(M_{t+1}-M_{t-1})\rangle\), is bounded
below by the expectation of
\[
 W_C-C\sqrt{k_u+\log(1/\Pr(B))}\,d_C-C\sqrt{a_t}\,e^{-k_u}
\]
by (22), since the centered vector has radius \(2\sqrt{a_t}\).
Indeed the extra difference between cell and parent means has
zero expected pairing with \(H\) by independence of the cell.
At the first selected step the gain is exactly \(\mathbb E W_C\).
Since \(\log|\mathcal G_{u+1}|\le2 C_* k_u\),
\[
  \Pr\{\log(1/\Pr(B))>2 C_* k_u+x\}\le e^{-x}.
\]
Using \(d_C\le2\sqrt{a_t}\) and Cauchy–Schwarz, the random
coefficient can be replaced by \(C(C_*)\sqrt{k_u}\) at expected
cost at most \(C\sqrt U e^{-c k_u}\). This follows by integrating
the last tail above \((2C_*+2)k_u\). Choose \(L_0\) so this
deterministic coefficient is at most
\(\delta\sqrt{2^{t-l-j}}\). The exceptional costs sum to
\(O(\sqrt U)\) in the residue class.

The sum of gains is exactly \(\mathbb E\langle H_{\rm end},AZ\rangle\).
Expand the martingale of the \(M_t\)'s in its selected two-level
increments and the intervening ordinary increments. Future Gaussian
increments have conditional mean zero, the ordinary transitions
give zero expected pairing with previous increments, and the
root term also has zero pairing. For each fixed column \(e\),
conditional Gaussian moment bounds at the fresh draws give
\[
 \mathbb E\left[\exp\{\lambda\langle H_{\rm end},A_{\cdot e}\rangle
                -\lambda^2 a_{\rm end}/2\}\mid\mathcal G_{T-1}\right]
       \le1,
\]
where \(a_{\rm end}\) is the last selected weight sum. The
variance added in direction \(A_{\cdot e}\) is at most the
increase of that sum. Average under the root prior and use
the entropy inequality for \(Z\), followed by Jensen. We obtain
\[
   \mathbb E\langle H_{\rm end},AZ\rangle
       \le D/\lambda+\lambda U/2\le C\sqrt{D U}
\]
at the optimal positive \(\lambda\). Summing the residue classes
proves (24).

**Successive quantization.** Within each parent start from one
cell, then for \(j=t-l,t-l-1,\ldots,0\) refine the current
partition \(C\) by (20) in each cell with \(k=2^{t-l-j}\).
The new mean error is at most
\[
 C P_{tj}/\sqrt k + C\delta d_C+C\sqrt{a_t}e^{-k}.
\]
The joint conditional log size is \(O(2^{t-l})\). Choose
\(\delta\) so \(\beta=C\delta<1/4\). Multiply the final error
by \(\sqrt{k_t}\), iterate this inequality, and sum over
\(t\) in expectation. The terms from the maxima cost at most
\[
 C(C_*)2^{l/2}\sqrt{D U}
       \sum_{j\ge0}\beta^j 2^{j/2}(1+l+j)
 \le C(C_*)(1+l)2^{l/2}\sqrt{D U}
\]
by (24). The initial errors cost \(O(2^{l/2}\sqrt U)\)
by \(d_C\le2\sqrt{a_t}\) and geometric decay. The same holds
for the exponential terms by summing
\(\sum_{v\ge0}2^{v/2}e^{-2^v}<\infty\) with \(v=t-l-j\).
Any further refinement increases the expected distance to the
conditional mean by at most a factor two, by conditional Jensen
applied to the old residual. This proves (23).

### 5.3 Weighted maxima with several column laws

Here and below use independent signs \(\xi_i\) on a finite set \(I\), weights \(c_i\)
with \(\sum_i c_i^2=1\), \(\mu_i=c_i^2\), and the corresponding
root mean square norm \(\|\cdot\|_\mu\). Take a fixed root
partition of the sign space of log size at most \(C_0 k_{T-1}\).
On each root atom consider one or two functions, each of the form
\[
 F_i(Z)=\max_{a\le u}\left[
     b_{ia}+\sum_j \lambda_j d_{j,ia}(A^j Z_j)_{ia}\right],
 \qquad |A^j_{he}|\le1,\quad 0\le d_{j,h}\le B_j .             \tag{25}
\]
Here \(h=(i,a)\), \(B_j\ge1\), and each \(Z_j\) is a probability
law on a finite list of columns. All coefficients are root-known.
There can be finitely many components, with constants uniform in
their count. Assume all these maxima are bounded in absolute value
by a fixed constant on the product of the relevant simplices.
The terminal \(Z_j\)'s can depend arbitrarily on the signs.
For each function choose terminal one-hot winners \(Y_i\). Assume
for each component, for root-known priors \(\rho_j\),
\[
 \mathbb E\operatorname{KL}(Z_j\Vert\rho_j)\le D_j,\qquad
 \mathbb E\sum_i\mu_i d_{j,iY_i}^2\le1,\qquad D_j\ge1 .       \tag{26}
\]
The second expression uses the selected action index. The bounds
\(B_j,D_j\), the scalar coefficients \(\lambda_j\) and the integer
allocations below are fixed across roots. Multiple
functions can have distinct copies of these data, even when some
laws are shared. Give each component an integer \(l_j\ge0\)
such that \(\sum_j2^{-l_j}\le C\), with an absolute constant
and counting both functions.

Write \(F\) for the first function, or the first minus the second.
Let \(f^0\) be any bounded root-known vector and suppose
\(\mathbb E\|F(Z)-f^0\|_\mu\le e_0\). Then
\[
 \begin{split}
 \mathbb E\left|\sum_i c_i\xi_i(F_i(Z)-f_i^0)\right|
 \le C\left[1+\sqrt{k_T}e_0+
    \sum_j |\lambda_j|(1+l_j)2^{l_j/2}
       \sqrt{D_j U_j L_j}\right],\\
 U_j=\log(euB_j^2),\qquad
 L_j=1+\log(1+B_j^2(D_j+\log(2u))/U_j).
 \end{split}                                                 \tag{27}
\]
The constant may depend on the fixed bounds and root cardinality
constant. For a single unweighted action family on a trivial root,
take \(T=1\), \(f^0=0\). This gives the asymmetric width stated
at the beginning of §5 by choosing the terminal laws to maximize
the signed sum.

**Proof.** Use the one-level optimization in
[alphabet.md, §2.1](alphabet.md), now from \(T\) to
\(N=\max(T,\lceil\log_2|I|\rceil)\) on a fixed root and summed
over both functions. To specify the reduction, write
\(M_t=\mathbb E[Z\mid\mathcal G_t]\), and separately for
each function \(p_t=\mathbb E[Y\mid\mathcal G_t]\).
Let \(S(Z)\) denote the vector of affine scores inside that maximum,
and \(P_p\) the operator averaging the actions in each row under
\(p_i\). Put
\[
 V_t=\mathbb E[F(Z)\mid\mathcal G_t]-P_{p_t}S(M_t)
\]
for each individual function. This is nonnegative, vanishes at
\(N\), and bounds the Jensen gap
\(\mathbb E[F(Z)\mid\mathcal G_t]-F(M_t)\) coordinatewise.
For that function put \(v_t=\mathbb E\|V_t\|_\mu\),
\(d_t'=\mathbb E\|F(M_{t+1})-F(M_t)\|_\mu\).
Minimize the sum over functions and \(T\le t<N\) of
\(\sqrt{k_t}(d_t'+16v_t)\) among nested partitions with the
given root, full disclosure at \(N\), and log sizes at most
\(C_* k_t\) for large enough absolute \(C_*\).

At each \(t\) make a competing partition between its original
neighbors. Write \(M'_t,p'_t\) for the two new conditional means.
For a given function define \(E_t\) as the sum over
\(\pi=p_{t+1},p'_t\) of
\[
       \mathbb E\|P_\pi[S(M_{t+1})-S(M'_t)]\|_\mu .
\]
The conditional product identity bounds the new \(v_t\) by
\(v_{t+1}+E_t\). Evaluating each maximum at the other feasible
probabilities bounds the new \(d_t'\) by \(2E_t+2v_{t+1}\).
The preceding increment can grow by at most the sum of the old
and new \(d_t'\). Thus exactly as in the cited reduction the
minimized cost is at most \(C\sum_t\sqrt{k_t} E_t\), summing
over functions too. Indeed with \(c=1/\sqrt2\) the left
coefficients after absorption are \(1-c\) and
\(16-c(16+2(1+c))\), both positive. The initial term at \(T\)
has no preceding increment in this objective.

For the signed process start from the difference of the two
maxima at \(M_T\) minus \(f^0\). Its expected norm is at most
\(e_0\) plus the two \(v_T\)'s by conditional Jensen, because
the two functions use the **same** partition. Then add the
increments through \(N\). A bounded vector \(g\) measurable on
a partition of log size \(O(k)\) satisfies
\[
 \mathbb E\big|\textstyle\sum_i c_i\xi_i g_i\big|
       \le C\sqrt k\,\mathbb E\|g\|_\mu+C e^{-k}.
\]
Apply the subgaussian maximum bound to the finite list of
normalized nonzero vectors, truncating at \(C\sqrt k\) and
integrating the remaining tail. This proves the reduction to
bounding the replacement costs, also when \(N=T\).

**Coding one component.** Drop its index \(j\), and denote a row
and action pair by \(h\). Define
\[
 \alpha_{t,h}=\mu_i d_h^2\max_{T-1\le s\le t-1}p_{s,h}.
\]
These are increasing predictable weights. Their expected total
is at most \(C U\). Indeed conditional on a root with
\(p_{T-1,h}=p_h\), the nonnegative martingale maximal bound
\(\Pr(\sup_s p_{s,h}>x)\le\min(1,p_h/x)\) gives expected
maximum at most \(p_h(1+\log(1/p_h))\).
Multiply by \(\mu_i d_h^2\), sum and average. The measure with
masses \(\mu_i d_h^2\) and root probabilities has total at most
\(uB^2\). Weighting it by \(p_h\) gives total at most one by
(26). Jensen for \(-p\log p\) gives the claimed result.

For \(t<l\) no code is needed. The trivial contribution in
expectation per level is at most a constant before the
\(\sqrt{k_t}|\lambda|\) factor, by Jensen and (26) applied
to either \(\pi\). For the remaining levels include the code
in (23), and also the exponential code described next. All
components' codes will be joined in the competing partition.
The total extra conditional log size is \(O(k_t)\) since
\(\sum_j2^{-l_j}\) is bounded. Thus the total remains
\(\le C_* k_t\) for a sufficiently large fixed \(C_*\), since
the parent uses at most half the allowed size. The code size in
(23) was independent of \(C_*\).

**Use of the exponential estimate.** Write
\(R_h=\mu_i p_{t-1,h}\). With \(K_t=2^{t-l}\), the constructions
in [alphabet.md, §§2.2–7](alphabet.md) give codes of conditional
log size \(O(K_t)\), and positive recorded scales \(b_t\), such
that
\[
 z_t=\frac{\sqrt{K_t}}{b_t} A(M_{t+1}-M'_t),\quad
 \sum_t\mathbb E b_t^2\le C D,\qquad
 \sum_t\mathbb E R[\exp(c z_t^2)-1]\le C(D+\log(2u)).        \tag{28}
\]
To specify this invocation precisely, treat \(Z\) as a single
simplex variable on its columns. The expected entropy drop from
its first conditional mean to the terminal law is at most
\(\mathbb E\operatorname{KL}(Z\Vert\rho)\le D\), by the
conditional relative entropy identity. This replaces \(\log v\)
in (6) there. The row entropy drop is at most \(\log u\).
Use the original parent and child, and shift the dyadic rank and
rounding indices from \(t\) to \(t-l\). The spectral telescoping
and the entropy estimates apply on any contiguous interval of
nonnegative indices, with first parent allowed to be nontrivial
and end spectral mass at most one. Equivalently, repeat the
initial parent at any missing earlier levels, conditioning on
its atoms. The matrix may be root-known since all estimates
condition on the parent. The competing partitions can contain
additional codes, as the centering identity (8) and conditional
Jensen (9) there only require that the stated estimates, flags
and scales be recorded. No optimality of the filtration is used
in that exponential estimate.

For either \(\pi\), Jensen bounds the squared norm at a realization
by the average of the squared component errors with weights
\(\mu_i d_h^2\pi_h\). Where \(\pi_h\le2p_{t-1,h}\), use
twice \(\alpha_{t,h}\) and (23). On the remaining coordinates
put \(\chi_h=\mu_i d_h^2\pi_h\mathbf1_{\pi_h>2p_{t-1,h}}\).
Then
\[
 \sum_t\mathbb E\sum_h \chi_h\log(\pi_h/p_{t-1,h})\le C U,
 \qquad M:=\sum_t\mathbb E\sum_h \chi_h\le C U.             \tag{29}
\]
For \(a>2b\), \(a\log(a/b)\le C[a\log(a/b)-a+b]\).
The bracket is always nonnegative, and its expectation between
nested conditional probabilities telescopes coordinatewise.
Intermediate probabilities \(p'_t\) cost at most the full
two-step drop and each one-step drop occurs at most twice.
Thus the first expression is bounded by
\(C\mathbb E\sum_h\mu_i d_h^2 p_h\log(1/p_h)\) at the root,
already bounded above. This proves (29).

Apply the entropy inequality on the single measure space of
levels, outcomes and coordinates restricted to those large
ratios. Use \(\chi/M\) as probability and
\(\mu_i d_h^2p_{t-1,h}\) on the same restriction as reference
measure, always including the sign probabilities. Its total
mass is at most \(M\), and the integrated exponential excess
is at most \(C B^2(D+\log(2u))\) by (28). Therefore
\[
 c\sum_t\mathbb E\sum_h\chi_h z_{t,h}^2
 \le C U+ M\log\left(1+C B^2(D+\log(2u))/M\right)
 \le C U L .
\]
At \(M=0\) the estimate is immediate. Cauchy–Schwarz with
\(b_t\) from (28) costs at most
\(C 2^{l/2}\sqrt{D U L}\) in the sum of weighted norms.
Together with (23), the trivial initial levels and the triangle
inequality over components, this proves (27).

### 5.4 Application to the centered score problem

We now prove the bound
\[
 \mathbb E\sup_{f_x\in\mathcal F_\eta}
    \left|m^{-1/2}\sum_i\xi_i f_x(i)\right|
       \le C\eta^{-1/2} r^{1/4} Q,\qquad Q=\log(2q).          \tag{30}
\]
Fix a maximizing choice of \(x\) for each sign vector. Compactness
holds by taking the finite union over deterministic labelings
with the closed weight and best response conditions. In (27)
take \(c_i=m^{-1/2}\). All the following choices can be made
deterministically for the selected finite list of targets.

**Coarse approximation.** Put \(b=(2r)^{16}\). Up to this
resolution the proof of (17) gives expected signed maximum
\(C\eta^{-1/2}Q[r^{1/4}+\log^{3/2}(2r)]\) for the final
approximants \(f^0\) alone, with normalization as in (30).
Indeed use the same dyadic nets through resolution comparable
to \(b\), with no residual and with the independent sign
variance proxy \(\|g\|_m^2\). A fixed enlarged constant in
\(b\) is harmless if necessary in (9). We have
\[
             \|f_x-f^0\|_m\le
                   C\eta^{-1/2}\sqrt{\log(2r)/b}.            \tag{31}
\]
Use class elements for the net centers as in the packing proof.

For each target we will record as well estimates \(c_h\in[-2,2]\)
of \(g_x(h)\), and \(s_h^0\in[0,C\sqrt r]\) of \(s_h\), with
\[
  |s_h^0-s_h|\le1,\qquad
  |c_h-g_x(h)|\le C(1+s_h)/\sqrt b                           \tag{32}
\]
on every action of all but a fraction \(\rho_*=(2r)^{-40}\)
of the rows. Here \(h=(i,a)\). To see this use medians of
\(C\log(2rq)\) copies of (11) and (12) on batches of size
\(b\), clipping the estimates to the stated ranges.
The single-copy failure probabilities are at most \(1/32\)
by Chebyshev and the choice of \(b\), increasing the absolute
multiplicative constant if needed. The median and union bounds
give expected exceptional row fraction at most \(\rho_*/2\).
The event that at most \(\rho_*\) of rows fail has probability
at least half. Against uniform auxiliary observations the joint
divergence is \(O(b Q\log(2rq))\), so each target has a
successful set of observations of prior mass at least
\(\exp[-C b Q\log(2rq)]\).

To produce common estimates without a union bound over targets,
pack the actual pairs \((g_x,s(x))\) by disjoint
sets of estimates successful in (32). Choose a maximal disjoint
family. It has the above exponential cardinality bound by prior
mass. Any other pair shares a successful estimate with a center.
Off the union of the two exceptional sets, its true \(s_h\)
differs from the center's by at most two and its true \(g_x(h)\)
by at most \(C'(1+s_h)/\sqrt b\). Use the **true center
values** for the recorded estimates. Thus (32) holds with two in
place of one, larger absolute constants, and \(2\rho_*\)
exceptional rows. No knowledge of the exceptional set is recorded.

Record these two estimates and \(f^0\) in the root partition
with \(k_T\asymp b Q\log(2rq)\). In particular the first cost
in (27) from (31) is at most \(C\eta^{-1/2}Q\log(2r)\).
We call the rows where the final version of (32) holds good.

**A bounded main term and a rare residual.** For a list \(W\)
of \(b\) labeled observations put
\(Y_h(W)=U(K^h)-U(K)\). It has mean \(g_x(h)\) when the law
is \(x^b\). Let
\[
    \tau_h=C_1\log(2r)(1+s_h^0)/\sqrt b,\qquad
    B_*=(2r)^{80}.
\]
For every action on a good row,
\[
     \Pr_{x^b}(|Y_h-c_h|>\tau_h)\le B_*^{-2}.                 \tag{33}
\]
Here and below \(C_1\) is a sufficiently large absolute constant.
For details, the first-order term of \(Y_h-g_x(h)\) is a mean of
centered variables of variance \(s_h^2\) bounded by \(4r\).
At tail parameter \(p=C\log(2r)\) its deviation is at most
\(C(s_h\sqrt{p/b}+rp/b)\) off probability \(2e^{-p}\),
by the scalar Bernstein bound. This bound follows by expanding
the centered exponential series, using
\(\mathbb E|v|^j\le(4r)^{j-2}\mathbb E v^2\) for \(j\ge2\),
then optimizing the exponential Markov bound for the sum.

For completeness the higher-order terms can be handled by
counting. For an order-\(a\) canonical projection of a bounded
kernel, the pointwise bound is \(2^a\) by inclusion-exclusion.
For even \(p\) expand the \(p\)-th moment of its average over
ordered distinct \(a\)-tuples in a batch. A coordinate appearing
exactly once in the \(ap\) slots kills the expectation by
centering. The remaining patterns use at most \(ap/2\) batch
indices and there are at most \((ap)^{ap} b^{ap/2}\) assignments,
by encoding the equality pattern and then its distinct indices.
With denominator \([b]_a^p\) the \(L^p\) norm is at most
\((C ap/\sqrt b)^a\). After the binomial coefficients for either
kernel are included, the sum for \(a\ge2\) is
\(O((rp/\sqrt b)^2)\), since \(\binom ra\le(er/a)^a\).
This is \(O(1/\sqrt b)\) at our choice of \(b\), increasing
its fixed multiplier as needed. Markov at \(e\) times that norm,
(32), and a sufficiently large even \(p\asymp\log(2r)\)
prove (33).

Use the main score
\[
 c_h+\tau_h\,\mathbb E_{x^b}
           \operatorname{clip}((Y_h-c_h)/\tau_h,-1,1).
\]
The two missing terms are four times the expectations of
\((\pm(Y_h-c_h)-\tau_h)_+/4\), with opposite signs.
Each such variable takes values in \([0,1]\) and has mean at
most \(B_*^{-2}\) on good rows. We represent each small mean
by a series of bounded expectations with rapidly decreasing
coefficients.

**Representation of a small mean.** Start from either variable
\(V_0\) above. Put \(m_j=B_*^{3^j}\), \(j\ge0\).
Given \(V_j\), use \(m_j\) independent input blocks, taking
conditionally independent Bernoulli variables with probabilities
the values of \(V_j\) on those blocks. If \(R\) is the count
of successes, set
\[
 A_j=\mathbb E[\min(R,4)/4\mid\text{input blocks}],\qquad
 V_{j+1}=\mathbb E[(R-4)_+/m_j\mid\text{input blocks}].
\]
These are deterministic table entries in \([0,1]\), and
\(p_j=\mathbb E V_j\) satisfies
\[
 p_j=(4/m_j)\mathbb E A_j+p_{j+1},\qquad
 p_{j+1}\le m_j^4 p_j^5 .
\]
For the second inequality use \((R-4)_+\le\binom R5\)
and the binomial factorial moment. If \(p_j\le m_j^{-2}\)
then \(p_{j+1}\le m_{j+1}^{-2}\). The number of input
observations for \(A_j\) is
\(n_j=b\prod_{i=0}^j m_i\le b m_j^{3/2}\).

Add the corrections for \(j=0,\ldots,J\) to the main score,
using the difference of the two \(A_j\)'s with coefficient
\(16/m_j\) and law \(x^{n_j}\). Call the resulting affine score
\(G_h\), where affine refers to the separate product laws as
column probabilities. For all good rows and all actions,
\[
                  |G_h-g_x(h)|\le e_J:=8 m_{J+1}^{-2}.       \tag{34}
\]
All coefficients are root-known and all resulting scores are
uniformly bounded even at arbitrary simplex inputs. The raw score
\(g_h=g_x(h)\) itself can be written as a linear form in \(x^r\)
with entries bounded by two, subtracting the full kernel from
the one with its first argument replaced by \(h\).

**Suppressing the raw score except on exceptional rows.**
It would be costly to insist on (34) simultaneously at all
vertices. Put \(\gamma=\sqrt{e_J}\) and charge each action the
same small cost in both the raw and approximate scores,
\[
 g'_h=g_h-\gamma(1+s_h^0),\qquad
 G'_h=G_h-\gamma(1+s_h^0).
\]
Use the two convex maxima
\[
 P_i=\max(0,\max_a[G'_{ia}-g'_{ia}]-e_J),\qquad
 F_i=\max(\max_a G'_{ia},\max_a g'_{ia}+P_i-e_J).
\]
After distributing the second maximum, these have at most
\(q^2+2q+1\) actions each. Their difference differs from
\(\max_a g'_{ia}\) by at most \(e_J\) at **every** row.
Indeed \(\max_a G'_{ia}\le\max_a g'_{ia}+P_i+e_J\), and the
second branch gives the reverse lower bound after subtracting
\(P_i\). Thus their difference has uniform error at most
\(e_J+C\gamma\sqrt r\) from \(f_x\).

On a good row choose the zero action for \(P_i\) and the first
branch for \(F_i\), both optimal by (34). The raw score has
zero coefficient at both chosen actions. Furthermore the
maximizing action \(a\) of \(G'\) satisfies
\[
               s^0_{ia}\le s^0_{i,a_i}+2e_J/\gamma,            \tag{35}
\]
because \(a_i\) maximizes the true \(g\), and (34) holds at
both actions. This is the purpose of charging the small cost.
It controls the estimated variance even if several true actions
tie. All coefficients are determined on the root atom.

**Accounting in (27).** Give both maxima the same enlarged action
count \(u\asymp q^2\) by duplication. A zero coefficient can be
represented by \(d_h=0\). A component can include the sum or
difference of at most two raw scores by dividing the corresponding
matrix by a constant. Each expanded action involves at most one
approximate score \(G'\). The intercepts include the known
costs in (35). For a law \(x^a\) we may use \(D=aQ\)
and the uniform product prior. All norms in (26) are for
\(\mu_i=1/m\).

* For the main term use \(l=0\),
  \(\lambda=C\eta^{-1/2}\log(2r)/\sqrt b\), and the
  nonnegative multiplier \(d_h=\tau_h/\lambda\) where present.
  Then \(B_j\le C\sqrt r\), and (26) holds at the chosen
  winners by (35), (32), and
  \(m^{-1}\sum_i s_{i,a_i}^2\le C/\eta\) from (11).
  The bad rows add at most \(C r\rho_*\) before scaling.
  Since \(U_j\le C(Q+\log(2r))\), \(U_j\ge cQ\),
  \(D_j=bQ\), and \(L_j\le C\log(2r)\), the total cost
  of these terms in (27) is at most
  \(C\eta^{-1/2} Q\log^2(2r)\).
* For the raw term use \(l=0\),
  \(\lambda=C(2r)^{-10}\) with \(B_j=(2r)^{10}\), absorbing
  the factor at most four of the raw matrices into the constant.
  Only the bad rows can have nonzero multiplier at the chosen
  winners, so (26) follows from \(2\rho_*B_j^2\le1\).
  With \(D_j=rQ\), this costs at most \(C Q\) in (27).
* For correction \(j\) use \(l_j=j+1\), multiplier at most
  one and \(\lambda_j=16/m_j\). Here \(D_j=n_j Q\),
  \(U_j\asymp Q\), and \(L_j\le C\log(2 b m_j)\).
  Consequently their costs sum to at most
  \[
    C Q\sqrt b\sum_{j\ge0}
      (j+2)2^{j/2}m_j^{-1/4}\sqrt{\log(2 b m_j)}
          \le C Q
  \]
  by \(m_j=(2r)^{80\cdot 3^j}\) and \(b\asymp(2r)^{16}\).

The hypotheses of (27) are now satisfied, with initial error
bounded by (31) plus \(e_J+C\gamma\sqrt r\).
Take \(J\to\infty\) at fixed finite parameters, so the last
uniform error times either \(\sqrt{k_T}\) or \(\sqrt m\)
vanishes. Combining the coarse bound and (27), and using
\(\log^2(2r)\le C r^{1/4}\), proves (30).

Finally in the exchange-pair symmetrization of §2.4 each oriented
list uses independent signs. Its expected supremum is bounded by
that for the full list by inserting independent mean-zero signs
on the unused indices and applying Jensen. Apply (30) separately
to the two lists. Since \(l\ge m/2\), (16) now costs
\(C r^{5/4}Q/\sqrt m\) after integration. The doubling argument
gives the same order with \(s\) in place of \(m\). This proves
(19) conditional on (28). The delicate points for further review
are the coupling in (24), the use of the shifted exponential
code in (28), and the simultaneous control of both sets of
winning actions in (35).

## Scope and references

[Bei and Wu, §8](https://arxiv.org/pdf/2611.03468#page=32)
ask about the joint dependence of the parameters. Their definition
uses unordered constraints with a power normalization.
For one \([0,1]\) table per unordered \(r\)-set, copy that table
to each ordering with inputs permuted accordingly. The ordered
sum is \(r!\) times the unordered sum. Conversely, averaging the
permuted tables of any ordered instance gives \([0,1]\) tables
on the unordered sets. For every assignment, and on every
induced subset, the unordered sum times \(r!\) is again the
ordered sum. No access to uninspected vertices is required.
Thus with the unordered sum divided by \(n^r\), use \(r!\varepsilon\)
in place of \(\varepsilon\) in the bounds, including the required
small-error condition in the lower bound. With the unordered sum
divided by \(\binom nr\), the full ordered score instead differs
by the factor \([n]_r/n^r\), bounded below by an absolute constant
for \(n\ge C_0r^2\). One may divide the sampled estimate in
ordered units by that known full-population factor.

Independent retention as in [Bei and Wu, Theorem 3](https://arxiv.org/pdf/2611.03468#page=6)
also follows. With expected size \(s\) as in (19), capped at
\(n\), the case \(s=n\) is exact. Otherwise, except on probability
at most \(1/16\), the realized size \(M\) satisfies
\(|M-s|\le4\sqrt s\) by Chebyshev. Conditional on such a size
the subset is uniform. For a sufficiently large absolute sample
constant its expected absolute error at denominator \(M^r\)
is at most \(\varepsilon/8\). Markov gives failure at most
\(1/4\) at tolerance \(\varepsilon/2\). Using \(s^r\) instead
costs at most \(|(M/s)^r-1|\le\exp(4r/\sqrt s)-1\le\varepsilon/2\).
For unordered tables first apply the error conversion above.
[Bernasconi et al., Theorem 3.3](https://arxiv.org/pdf/2608.00203#page=9)
give a polynomial arity upper bound, and
[their testing discussion](https://arxiv.org/pdf/2608.00203#page=5)
raises the question of near-linear dependence on arity.
The proof of (18) rules out a uniform near-linear dependence at
fixed alphabet and fixed small error under the access model above.
These source checks and searches for growing arity, alphabet
dependence and testing are not an exhaustive literature survey.

## Finite checks

On base `5311ca5`, CPython 3.12.16 with the root lockfile
(SHA-256 prefix `fbc425c3b208`), the following deterministic
checks use exact fractions. There are no external data or splits.
They checked 120 symmetric Boolean-input signed kernels, including
a separate off-support coordinate, and 3,682 hypergeometric slope
identities. The middle calculation directly enumerates the
two-row likelihood second moments at \(\delta=1/2\), compressing
the two fair bits to their parity. It gives \(17/16,65/64,577/576\)
in order. The final loops check the two convex maxima in 19,600 cases,
including the variance comparison (35) in the 3,600 good cases,
and the capped binomial recurrence preceding (34) in 320 cases. These finite identities do not verify the asymptotic
bounds or the Gaussian coupling.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as F
from itertools import product
from math import comb
from sys import version

def prob(n, k):
    return F(comb(n,k)*2**(n-k), 3**n)

def avg(n, f):
    return sum(prob(n,k)*f(k) for k in range(n+1))

def U(n,k,j,f):
    return F(sum(comb(k,t)*comb(n-k,j-t)*f[t] for t in range(j+1)),comb(n,j))

print(version.split()[0])
checks=0
for j in range(2,6):
    n=2*j+1
    for K in product((-1,1),repeat=j+1):
        theta=avg(j,lambda i: K[i])
        E=[avg(a,lambda s: (-1)**(a-s)*2**s*avg(j-a,lambda i:K[i+s]))**2/2**a
           for a in range(j+1)]+[0]
        assert sum(comb(j,a)*E[a] for a in range(j+1))==1
        predicted=sum((comb(j-1,a-1)**2*E[a]+comb(j-1,a)**2*E[a+1])/comb(n,a)
                      for a in range(1,j+1))
        direct=0
        for h in (0,1,2):
            L=K[h:h+j] if h<2 else tuple((-1)**i for i in range(j))
            mu=avg(j-1,lambda i:L[i])
            err=avg(n,lambda k:(U(n,k,j-1,L)-U(n,k,j,K)-mu+theta)**2)
            v=lambda z:(j-1)*(avg(j-2,lambda i:L[i+z])-mu)-j*(avg(j-1,lambda i:K[i+z])-theta)
            s2=avg(1,lambda z:v(z)**2)
            assert 0<=err-s2/n<=F(4*j*j,n*n)
            if h<2:
                direct+=prob(1,h)*err
        assert predicted==direct
        checks+=1
print("projections",checks)

def dot(w,y):
    return (w & y).bit_count()%2

for M,h in ((1,1),(2,1),(1,2)):
    D=range(2**h)
    lists=list(product(D,repeat=M*h))
    I=list(product(range(M*h),D[1:]))
    states=[tuple(2+(-1)**(s+dot(a[i],y)+dot(b[j],z)) for a,b in product(lists,repeat=2))
            for (i,y),(j,z),s in product(I,I,(0,1))]
    second=F(sum(sum(map(int.__mul__,p,q))**2 for p,q in product(states,repeat=2)),
             (4*len(lists)**2*len(states))**2)
    X=[F(2**h*f.count(0)-M*h, M*h*(2**h-1)) for f in lists]
    assert second==sum((1+x*y/4)**2 for x,y in product(X,repeat=2))/len(lists)**2
    print("mixture",M,h,second)

checks=0
for k in (8,10,17,27,50):
    n=k*k
    j=(k+7)//8-1
    B=lambda a: F(sum(comb(a,t)*comb(n-a,k-t) for t in range(j+1,k+1)),comb(n,k))
    for a in range(n):
        assert B(a+1)-B(a)==F(k*comb(a,j)*comb(n-1-a,k-1-j),n*comb(n-1,k-1))
        checks+=1
print("slopes",checks)

tests=good=0
for g1,g2,G1,G2,s1,s2 in product(range(-2,3),range(-2,3),range(-3,4),
                                 range(-3,4),range(4),range(4)):
    # Units here give tolerance one and penalty coefficient two.
    raw=[g1-2*s1,g2-2*s2]
    proxy=[G1-2*s1,G2-2*s2]
    P=max(0,G1-g1-1,G2-g2-1)
    Fmax=max(max(proxy),max(raw)+P-1)
    assert abs(Fmax-P-max(raw))<=1
    tests+=1
    if max(abs(G1-g1),abs(G2-g2))<=1:
        assert P==0 and Fmax==max(proxy)
        for a,b in product(range(2),repeat=2):
            if proxy[a]==max(proxy) and (g1,g2)[b]==max(g1,g2):
                assert (s1,s2)[a]<=(s1,s2)[b]+1
        good+=1
print("maxima",tests,good)
tests=0
for m in range(5,21):
    for v in range(20):
        p=F(v,19*m*m)
        weights=[comb(m,i)*p**i*(1-p)**(m-i) for i in range(m+1)]
        A=sum(w*min(i,4)/4 for i,w in enumerate(weights))
        rest=sum(w*max(i-4,0)/m for i,w in enumerate(weights))
        assert p==4*A/m+rest and rest<=m**4*p**5<=F(1,m**6)
        tests+=1
print("recurrence",tests)
PY
~~~
