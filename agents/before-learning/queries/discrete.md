# Binary spins in the adaptive pair experiment

**Result.** For every fixed \(a>0\) the transcript theorem in
[experiment.tex](experiment.tex) holds with i.i.d. uniform
\(\sigma_i\in\{-1,1\}\) and \(0\le\beta\le a/\sqrt q\). In fact, for
\(B\le c_a q^2\) and all sufficiently large \(q\),
\[
 D_{\mathrm{KL}}(P_1^T\Vert P_0^T)\le C_a B\beta^4.
\]
The null signs are independent fair coins. Given the spins under the
alternative, the signs are independent with means \(\beta\sigma_i\sigma_j\).
The edge encoding \(Y_{ij}=1-2A_{ij}\) agrees with
[He, Definition 5.1](https://arxiv.org/pdf/2611.00682#page=28).
Here \(q\) counts vertices and \(B\) counts distinct unordered pairs.
Constants can depend on the fixed upper bound on \(\beta\sqrt q\).
There is no uniformity claim for that quantity tending to infinity.

The key intermediate result is an \(O_a(1)\) variance inequality for
**all** functions of the posterior spins at every good prefix, even if
entire stars have been queried. We establish it by introducing a
Gaussian field only on low-degree vertices. After those spins are
summed out, the large diagonal of a Gram matrix drops out of the
multilinear Hessian. The sparse submatrix estimate controls the columns
where a large local field could interfere with this cancellation.

## 1. A deterministic block description

Fix a compatible prefix and the strategy tape. Write \(M\) for the
symmetric matrix with observed signs on queried pairs and zeros
elsewhere, and \(d\) for its vector of observed degrees. Put
\(\lambda=\operatorname{arctanh}\beta\le 2a/\sqrt q\) and \(J=\lambda M\).
The posterior is
\[
 \mu(\sigma)\propto\exp(\sigma^\top J\sigma/2).
\]
Indeed \(1+\beta Y_{ij}\sigma_i\sigma_j\) is a constant times
\(\exp(\lambda Y_{ij}\sigma_i\sigma_j)\) and the chosen pairs add no
likelihood factor. Partition into \(H=\{i:d_i>\gamma q\}\), \(R=H^c\),
and write
\[
 \sigma=(x,y),\qquad
 J=\begin{pmatrix} A&Q\\Q^\top&U\end{pmatrix}.
\]
We use the following consequences of the simultaneous estimates in
[noise.tex](noise.tex). All matrix norms without a subscript are
operator norms.

* \(\|Q\|\le L=2Ca\), \(|Q_{ij}|\le 2a/\sqrt q\).
* For any small \(\delta>0\), choose \(s>0\) so every set \(S\) of
  size at most \(sq\) satisfies
  \(\|J_{SS}\|\le\delta\) and
  \(\|(J^2-\lambda^2\operatorname{diag}d)_{SS}\|\le\delta\).
* For independently specified \(\ell>0\), choose \(\gamma>0\) so that
  \(\|U\|\le\ell\). For any \(\kappa\le s\), choose \(2c_a\le\gamma\kappa\)
  so that \(|H|\le\kappa q\).

Apply the noise lemma twice and intersect the two events. This keeps
the sparse cutoff \(s\) fixed while making \(\ell\) as small as needed.
The null probability of any violation is at most \(e^{-c q}\) for
some \(c>0\). In particular,
\[
 \|A\|\le\delta,\quad
 \|QQ^\top-\lambda^2\operatorname{diag}(d_H)\|\le\delta+\delta^2,
 \qquad \|Q_{:,T}\|\le\delta\quad (T\subset R,\ |H|+|T|\le sq).
 \tag{1}
\]
The middle inequality follows from \((J^2)_{HH}=A^2+QQ^\top\).
We also have \(\|Q^{\circ 2}\|_{\mathrm F}\le 4a^2\sqrt\kappa\),
where the square is entrywise.

## 2. Integrating the low-degree spins

Let \(V=U+2\ell I\), so \(\ell I\preceq V\preceq 3\ell I\).
The diagonal shift contributes just a constant on the spin cube.
Augment the posterior by the Gaussian integral with joint density,
using counting measure on the spins,
\[
  \exp\{-g^\top V^{-1}g/2+x^\top Ax/2+x^\top Qy+g^\top y\}.
 \tag{2}
\]
Completing the square gives \(g\mid x,y\sim N(Vy,V)\) and the original
spin marginal. Denote the conditional spin law at \(g\) by \(\mu_g\).
Write \(\pi_g\) for its \(x\)-marginal. With \(u=g+Q^\top x\) and
\(b(t)=\log\cosh t\),
\[
 \pi_g(x)\propto \exp F_g(x),\qquad
 F_g(x)=x^\top Ax/2+\sum_{j\in R} b(u_j).
 \tag{3}
\]
Given \(x,g\), the law \(\nu_x\) of \(y\) is product with means
\(\tanh u_j\).

For a spin function \(f\), let \(\partial_i f\) be half its value at
spin \(+1\) minus half its value at spin \(-1\), holding all other
spins fixed. Let \(\mathcal H f\) have entries \(\partial_i\partial_k f\)
off the diagonal and zero diagonal. This is the Hessian of the
multilinear extension at vertices. For a law \(\pi\) write
\[
 \mathcal E_\pi(f)=\sum_i \mathbb E_\pi
                 \operatorname{Var}_\pi(f\mid \sigma_{-i}).
\]
There are absolute \(b_0>0\) and \(C_0<\infty\) such that
\(\max_x\|\mathcal H F(x)\|\le b_0\) implies
\(\operatorname{Var}_\pi f\le C_0\mathcal E_\pi(f)\) for
\(\pi\propto e^F\). This is [Anari, Jain, Koehler, Pham and Vuong,
Theorem 33(1)](https://arxiv.org/pdf/2307.10466#page=16), since the
discrete-time heat-bath Dirichlet form is \(\mathcal E_\pi\) divided
by the number of spins. A short independent derivation is given below.

We verify the hypothesis for all \(x\) and \(\|g\|\le r\sqrt q\).
The ordinary Hessian of the displayed smooth formula (3) alone
would not suffice. Write \(\operatorname{off}(D)\) for zeroing a
diagonal, which can at most double the operator norm. At each vertex,
\[
 \mathcal H F_g(x)=A+
    \operatorname{off}\{Q\operatorname{diag}(b''(u))Q^\top\}
    +E,\qquad \|E\|\le C_a(\sqrt\kappa+\kappa).
 \tag{4}
\]
To prove (4), for \(i\ne k\) the contribution from column \(j\) is
the product \(Q_{ij}Q_{kj}\) times the average of
\[
 b''(u_j+(v-x_i)Q_{ij}+(w-x_k)Q_{kj})
\]
over independent uniform \(v,w\in[-1,1]\), by integrating twice.
Taylor expansion at \(u_j\) gives the leading matrix in (4). The
linear terms give the off-diagonal part of
\[
 -\operatorname{diag}(x)Q^{\circ2}\operatorname{diag}(b'''(u))Q^\top
 \quad\text{plus its transpose}.
\]
Its norm is \(O_a(\sqrt\kappa)\) by the Frobenius bound above.
The remaining error per entry is at most
\(C\sum_j |Q_{ij}Q_{kj}|(Q_{ij}^2+Q_{kj}^2)\le C_a/q\), hence
\(O_a(\kappa)\) in norm. The third and fourth derivatives of \(b\)
are bounded on the real line.

Choose \(\tau>0\). The set \(T=\{j:|u_j|>\tau\}\) has size at most
\((r+L\sqrt\kappa)^2q/\tau^2\). When
\(\kappa+(r+L\sqrt\kappa)^2/\tau^2\le s\), (1) and
\(1-b''(u_j)=\tanh^2 u_j\) imply
\[
 \|Q\operatorname{diag}(1-b''(u))Q^\top\|
      \le L^2\tau^2+\delta^2.
\]
Thus (1) and (4) give
\[
 \|\mathcal H F_g(x)\|
 \le \delta+2(\delta+2\delta^2+L^2\tau^2)+C_a(\sqrt\kappa+\kappa).
 \tag{5}
\]
Choose \(\delta,\tau\) to make the first two terms below \(b_0/2\),
obtain \(s\), then choose \(r,\kappa>0\) to meet the size constraint
and make the last term below \(b_0/2\). This proves the desired
variance inequality for \(\pi_g\). If \(H\) is empty its variance
vanishes.

## 3. Lifting the variance bound to all spins at fixed field

For \(\|g\|\le r\sqrt q\) we claim
\[
             \operatorname{Var}_{\mu_g} f\le C_a\mathcal E_{\mu_g}(f).
 \tag{6}
\]
The constants here are independent of \(\ell\). Given \(x\), the
product variance inequality for \(y\) controls the expected conditional
variance by the \(R\) terms in (6). To bound the variance of the
conditional mean \(m(x)=\mathbb E_{\nu_x}f(x,y)\), one must account
for the change in the whole product distribution when \(x_i\) flips.

For \(x^i\) obtained by flipping \(x_i\), let
\(R_i=d\nu_{x^i}/d\nu_x\). Uniformly over \(x,g\), we have
\[
  \left\|\left(\mathbb E_{\nu_x}[(R_i-1)(R_k-1)]\right)_{i,k\in H}
          \right\|\le C_a.
 \tag{7}
\]
Indeed, write \(Z_j=(y_j-\tanh u_j)/\operatorname{sech}u_j\) and
\(\Delta_{ij}=-2x_iQ_{ij}\). The \(Z_j\) are independent, centered and
of variance one. In the binary coordinate basis the product density
ratio is
\[
 R_i=\prod_j(1+D_{ij}Z_j),\qquad
 D_{ij}=\frac{\sinh\Delta_{ij}}{\cosh(u_j+\Delta_{ij})}
       =-2x_i Q_{ij}\operatorname{sech}u_j+O(Q_{ij}^2).
\]
This follows by matching the new mean in each coordinate. The
remainder is uniform in \(u_j\) for \(|\Delta_{ij}|\le1\).
Consequently \(\|D\|\le 2L+C\|Q^{\circ2}\|_{\mathrm F}\le C_a\).
The Gram matrix in (7) is the sum of the outer products of the
vectors \((\prod_{j\in S}D_{ij})_i\) over nonempty sets \(S\), by
orthonormality. It is bounded in positive semidefinite order by
\(\sum_{m\ge1}(DD^\top)^{\circ m}/m!\). The latter retains every
distinct-index term and adds positive semidefinite repeated-index
terms. Each entrywise power is a compression of the corresponding
tensor power to the vectors \(e_i^{\otimes m}\). This proves (7)
with constant \(e^{\|D\|^2}-1\). In particular,
\[
 \sum_i|\mathbb E_{\nu_x}[(1-R_i)f(x,y)]|^2
            \le C_a\operatorname{Var}_{\nu_x} f(x,y),
 \quad \mathbb E_{\nu_x} R_i^2\le 1+C_a.
 \tag{8}
\]
For the first inequality apply Cauchy–Schwarz to each unit linear
combination of the centered functions \(1-R_i\) and use (7).

Fix \(i,x_{-i}\), write \(p_\pm=\pi_g(x_i=\pm1\mid x_{-i})\), and
use subscripts \(\pm\) for the two choices of \(x_i\).
Set \(w=p_+p_-\). Under \(\mu_g\), the contribution of spin \(i\)
to the Dirichlet form conditional on \(x_{-i}\) is
\[
 \sum_y k(y)(f_+(y)-f_-(y))^2,\qquad
 k(y)=\frac{w\nu_+(y)\nu_-(y)}{p_+\nu_+(y)+p_-\nu_-(y)}.
\]
Split the marginal difference as
\[
 m_+-m_-=\mathbb E_{\nu_-}(f_+-f_-)
          +\mathbb E_{\nu_+}[(1-\nu_-/\nu_+)f_+].
\]
The square of the first term times \(w\) is bounded by a constant
times the displayed Dirichlet contribution by Cauchy–Schwarz, since
\[
 w\sum_y\nu_-(y)^2/k(y)
    =p_++p_-\mathbb E_{\nu_+}[(\nu_-/\nu_+)^2]\le 1+C_a.
\]
For the square of the second term use \(w\le p_+\), integrate over
\(x_{-i}\) and sum over \(i\). This is bounded by the expectation
over \(x\) of the left side of (8), since restricting to \(i\)
with \(x_i=+1\) only removes squares. It costs at most
\(C_a\mathbb E_{\pi_g}\operatorname{Var}_{\nu_x} f\).
Thus \(\mathcal E_{\pi_g}(m)\le C_a\mathcal E_{\mu_g}(f)\).
Applying the marginal variance bound and adding the expected
conditional variance proves (6).

## 4. Removing the field

By (6) on linear functions, \(\|\operatorname{Cov}_{\mu_g}(y)\|\le C_a\)
on the ball. The log marginal density of \(g\) in (2) has Hessian
\[
       -V^{-1}+\operatorname{Cov}_{\mu_g}(y)\preceq -I
\]
throughout that ball when \((3\ell)^{-1}\ge C_a+1\). Now choose
\(\ell>0\) small enough for this and \(9\ell^2+3\ell\le r^2/2\),
then \(\gamma,c_a\) as in Section 1. This finishes the choice of
constants.

Let \(\bar\mu\) be the spin marginal after conditioning (2) on
\(\|g\|\le r\sqrt q\), and let \(\bar{\mathbb E}\) denote expectation
in that joint law. The Brascamp–Lieb inequality on a convex ball
gives Poincaré constant at most one for the restricted field
distribution. See [Kolesnikov and Milman, Theorem 3.1(1), \(1/N=0\)](https://arxiv.org/pdf/1310.2526#page=13).
Since \(\nabla_g\mathbb E_{\mu_g} f=\operatorname{Cov}_{\mu_g}(f,y)\),
its squared norm is at most \(C_a\operatorname{Var}_{\mu_g}f\).
Total variance, (6), and conditioning give
\[
 \operatorname{Var}_{\bar\mu} f
 \le (1+C_a)\bar{\mathbb E}\operatorname{Var}_{\mu_g}f
 \le C'_a\bar{\mathbb E}\mathcal E_{\mu_g}(f)
 \le C'_a\mathcal E_{\bar\mu}(f).
\]
For the last step conditioning additionally on \(g\) can only
decrease the average single-coordinate conditional variance.

By \(g\mid x,y\sim N(Vy,V)\), the conditional second moment of
\(\|g\|\) is at most \((9\ell^2+3\ell)q\). The ball therefore has
conditional probability at least \(1/2\) at every spin configuration.
It follows that \(1/2\le d\bar\mu/d\mu\le 2\). Variance is the
infimum of mean squared error over constants, and each Dirichlet
term is the corresponding infimum over functions of the other
spins. Comparing these infima in the two measures proves
\[
                \operatorname{Var}_{\mu}f\le C_a\mathcal E_\mu(f).
 \tag{9}
\]
In particular, the posterior single-site heat-bath chain has
spectral gap at least \(1/(C_a q)\) at each good prefix.

## 5. Transcript and graph consequences

Global sign symmetry and (9) on linear functions give
\(\|\mathbb E_\mu\sigma\sigma^\top\|\le C_a\).
For a quadratic form replace \(W\) by its symmetric part and delete
the diagonal, which changes the form by a constant and does not
increase the Frobenius norm. Then
\[
 \operatorname{Var}_\mu(\sigma^\top W\sigma)
 \le 4C_a\mathbb E_\mu\|W\sigma\|^2
 \le C'_a\|W\|_{\mathrm F}^2.
\]
This is precisely the posterior estimate used in
[transcript.tex](transcript.tex). Stop just after a noise violation.
The martingale \(A_t=\mathbb E_1[\sigma\sigma^\top\mid\mathcal F_t]\)
starts at \(I\) and its increments have Frobenius norm at most
\(C_a\beta\) by the single-answer Bayes formula and this variance
bound. Thus \(\mathbb E_1\|A_B-I\|_{\mathrm F}^2\le C_a B\beta^2\).
Charging the predictable squared correlations to distinct terminal
entries as in [He, Lemma 7.5](https://arxiv.org/pdf/2611.00682#page=37)
gives guarded divergence at most \(C_a B\beta^4\).

If \(2\beta q\le b_0\), even deterministically
\(\|J\|\le 2\beta q\le b_0\). Apply the multilinear criterion
directly to \(\sigma^\top J\sigma/2\) at every prefix and omit the guard.
Otherwise write \(p_i\) for the probability of a guard failure
under \(P_i\). Data processing upper bounds the divergence of this
flag by \(C_a B\beta^4\). With \(p_0\le e^{-cq}\), either
\(p_1\le e^{-cq/2}\) or the binary divergence is at least
\(p_1(cq/2-1)\), using
\(D_{\rm KL}(\mathrm{Ber}(p_1)\Vert\mathrm{Ber}(p_0))
\ge p_1\log(p_1/p_0)-p_1\).
Hence \(p_1=O_a(e^{-cq/2}+B\beta^4/q)=O_a(\beta^2)\), using
\(\beta>b_0/(2q)\), \(B\le c_a q^2\) and \(q\beta^2\le a^2\).
Each further answer costs at most \(\beta^2\) divergence, so
removing the guard costs at most \(p_1B\beta^2=O_a(B\beta^4)\).

For \(\beta=a/\sqrt q\), a fixed positive testing advantage thus
requires \(\Omega_a(q^2)\) queries. In [He, Definition 5.1](https://arxiv.org/pdf/2611.00682#page=28)
one may set \(q=\lceil\varepsilon^{-2}\rceil\) and
\(\beta=40\varepsilon\), taking \(a=41\) for small \(\varepsilon\).
This gives the quartic lower bound on that exact pair of distributions
at this size. For larger sizes [graphs.tex](graphs.tex) uses copies
of base signs. Its planted witness now has conditional excess mean
at least \(\beta(l^2-\sum_i h_i^2)/2\). In the square sign block of
[split.tex](split.tex), the planted witness has conditional mean
exactly \(\beta/2\). Both statements use \(|\sigma_i|=1\) and leave
the existing conditional variance estimates unchanged.

## Optional direct proof of the multilinear criterion

Here is a way to check the needed small-Hessian implication using
only two-coordinate calculations. Let \(P_i f=\mathbb E[f\mid x_{-i}]\),
\(r_i=(I-P_i)f\), \(v_i=\operatorname{Var}(x_i\mid x_{-i})\),
\(z_i=v_i\partial_i f\) and \(\mathcal L=\sum_i(I-P_i)\).
Then \(\mathbb E z_i^2\le\mathbb E r_i^2\).

Fix \(i\ne j\) and condition on all other coordinates. Denote this
expectation by \(E\), the covariance matrix of \((x_i,x_j)\) by
\(\Sigma\), their correlation by \(\rho\) and their covariance by
\(c\). Put \(t=\partial_i\partial_j F\). Under the conditional law,
the four masses \(p_{++},p_{+-},p_{-+},p_{--}\) have odds ratio
\(e^{4t}\). Direct expansion gives
\[
 h=\frac{c}{\det\Sigma}
   =\frac{e^{4t}-1}{4[p_{++}+p_{--}+e^{4t}(p_{+-}+p_{-+})]}
   =t+O(t^2)
\]
uniformly for \(|t|\le1/4\). Here \(c=4(p_{++}p_{--}-p_{+-}p_{-+})\)
and \(\det\Sigma\) is 16 times the sum of the four triple products.

The unit residuals
\(s_i=(x_i-P_i x_i)/\sqrt{E v_i}\), \(s_j=(x_j-P_j x_j)/\sqrt{E v_j}\)
have inner product \(-\rho\), since conditional regression on a binary
variable is affine. Also \(E v_i=\Sigma_{ii}(1-\rho^2)\) and likewise
for \(j\), so \(h=\rho/\sqrt{E v_i E v_j}\).
The two-dimensional range of \(I-P_i\) has orthonormal basis
\(s_i,w\), where \(w\) is a unit vector orthogonal to
\(1,x_i,x_j\). The range for \(j\) uses the same \(w\).
Consequently
\[
 E[r_i r_j]=(E[fw])^2-h\, E[z_i]E[z_j].
\]
Indeed \(E[f s_i]=E[z_i]/\sqrt{E v_i}\). As \(z_i\) depends only
on \(x_j\) in this two-spin calculation and conversely,
\[
 |\operatorname{Cov}(z_i,z_j)|\le|\rho|\sqrt{E r_i^2 E r_j^2},
 \qquad |\rho|\le |h|.
\]
It follows that \(E[r_i r_j]\ge -t E[z_i z_j]
-C t^2(E r_i^2+E r_j^2)\). Average and sum over ordered pairs.
For \(b=\max_x\|\mathcal H F(x)\|\), the first term costs at most
\(b\mathbb E\|z\|^2\), and each row of \(\mathcal H F(x)\) has
squared norm at most \(b^2\). Thus
\[
 \mathbb E(\mathcal L f)^2
 \ge(1-b-C' b^2)\sum_i\mathbb E r_i^2
 =(1-b-C' b^2)\langle f,\mathcal L f\rangle .
\]
The self-adjoint positive operator \(\mathcal L\) has kernel the
constants by full support. Testing on its nonconstant eigenfunctions
gives the variance inequality with \(C_0=2\) for small enough \(b_0\).
