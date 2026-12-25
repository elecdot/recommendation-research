# How finely must an observer read a logistic objective?

25 December 2026 · Mathematical derivation and synthetic checks · [Decision model](setting.tex) · [Exact moment examples](precision-lower.tex) · [Item regret](decision.tex)

Let $X$ be a complete $N$ by $M$ binary table with both dimensions even. For a balanced item labeling $y\in\{\pm1\}^M$, let $Z_i=M^{-1}\sum_j X_{ij}y_j$. The optimal balanced user assignment after seeing $y$ has gain
$$
  F_X(y)=\min_{|c|\le1/2}\mathbb E_i |Z_i-c|,\qquad
  \Delta(X)=\max_y F_X(y).
$$
Here the user index is uniform. The formula follows by assigning the top half to the positive group and subtracting a median from all scores. We minimize worst expected loss over all dimensions, tables and compatible reports, allowing randomization by the decision procedure. Two losses are absolute error in estimating $\Delta$ and regret $\Delta-F_X(y)$ when the item labels must be assigned from the summaries alone. The latter allows optimal assignment of users afterwards.

## 1. Probe family and theorem

Use inverse temperature $T\ge1$ and set
$$
 f(u)=\log(2\cosh u),\qquad
 \Phi_T(u)=f(Tu)/T,\qquad
 L_T(v,c)=\mathbb E_i\Phi_T(v^\top X_i-c).
$$
We observe the whole family for $\|v\|_1\le1$, $|c|\le1$, to absolute error at most $\delta$ at every argument. Errors are arbitrary and may be fully dependent. We allow any finite dimensions and unrestricted computation. For $0<\delta\le1/4$ define
$$
      H=\log\!\left(e+\frac{1}{T\delta}\right),\qquad
      B(T,\delta)=\delta+\frac1{T H}.
$$

**Theorem.** Both minimax losses are $\Theta(B(T,\delta))$, with absolute constants. The upper bounds are deterministic. They use only the rays
$$
                 (v,c)=r(y/M,c_0),\qquad
                 1/2\le r\le1,\quad |c_0|\le1/2
$$
for balanced $y$. A different upper bound uses at most $C H$ translations at each proposed direction and center, all within $1/T$ of that center and inside the allowed range. The lower bounds hold on half-regular square tables, even if one also sees the transposed family, arbitrary real intercepts, and every inverse temperature between one and $T$ at the same normalized precision. One can use the exact probe values of one of the two possible inputs for the common report. For value, even the same unique optimum up to reversal can be disclosed. For item regret one can disclose the common optimum value, the same unique user split up to reversal and all user histograms exactly. The hard pairs are different for the two questions.

Both orders also hold for the **target-excluding logistic training objective** over the class of tables whose rows have a common number of ones. The supremum includes all possible common counts, and one may disclose the actual count on each input. The lower bound uses the case of exactly half the items per row. See Section 5 for the precise observation and for general finite-dimensional caveats. At $\delta=0$ the two losses vanish, subject to those observation assumptions.

See also Section 9 for a fixed-intercept result on centered inputs. The scale $1/T$ matters. Large $T$ gives a uniform approximation to absolute value, with error at most $(\log 2)/T$. At fixed $T$ reducing readout error improves the guarantee only logarithmically. If $T\delta$ is at least a positive constant, the guarantee is of order $\delta$. The result controls indistinguishability from the *entire* objective with additive error. A single minimum, a training trace, or a forecast on a new population is a different observation problem.

## 2. A finite upper bound from nearby translations

This elementary inversion uses the exact identity
$$
  |u|=f(u)+h(\tanh u),\qquad h(x)=\log((1+|x|)/2).
$$
For $\|U\|_\infty$ arbitrary and finite, suppose the expectations of $f(U)$ and $f(U+s)$ for $|s|\le1/4$ are available to error $\epsilon$. For every integer $m\ge1$ there is a linear estimator with known constant correction using at most $2m+2$ of these values such that
$$
 \left|\widehat{\mathbb E|U|}-\mathbb E|U|\right|
                  \le C/m+e^{C m}\epsilon.                       \tag{1}
$$
All nodes can be chosen in advance. This bound is uniform in the law and support of $U$.

Indeed $W=\tanh U$ is in $[-1,1]$, and for $a=1/256$,
$$
 G(z)=\mathbb E\log(1+azW)
     =\mathbb E[f(U+\operatorname{arctanh}(az))-f(U)]
        -\log\cosh(\operatorname{arctanh}(az)),\qquad |z|\le1 .
$$
Thus each such $G(z)$ is known within $2\epsilon$. Its Taylor polynomial through degree $D=2m$ has coefficients $(-1)^{j-1}a^j\mathbb E W^j/j$ for $1\le j\le D$, and absolute remainder at most $2a^{D+1}$.

Take $D+1$ nodes $z_l=\cos(\pi(l+1/2)/(D+1))$ with $l=0,\ldots,D$. The degree-$D$ interpolant to any data of sup norm at most $r$ there has coefficient absolute sum in the power basis at most $3^{D+1}r$. Indeed the cosine basis at the nodes is orthogonal by summing the geometric progressions. Its coefficients are bounded by $2r$, and the Chebyshev polynomial of degree $j$ has power coefficient absolute sum at most $3^j$ by recurrence. Interpolate the noisy $G$. Comparing the result with the exact Taylor polynomial gives estimates of each $\mathbb E W^j$, $1\le j\le m$, of error at most
$$
                 m a^{-m}3^{2m+1}(2\epsilon+2a^{2m+1}).
$$
The cosine series of $h(\cos\theta)$ has coefficients $O(j^{-2})$ at positive frequencies $j$. Integrate twice by parts on $[0,\pi/2]$ and $[\pi/2,\pi]$, using the bounded one-sided derivatives, an integrable second derivative on each segment and continuity at the join. Hence the degree-$m$ truncation approximates $h$ uniformly to $O(1/m)$ and has power coefficient absolute sum $O(3^m)$. Substitute the estimated moments and add the observed $\mathbb E f(U)$. The term $O(m(27a)^m)$ is $O(1/m)$ and the remaining propagated error is at most $e^{Cm}\epsilon$, proving (1).

Apply (1) to $U=T(Z_i-c_0)$ with $\epsilon=T\delta$. The intercept becomes $c_0-\operatorname{arctanh}(a z_l)/T$, of magnitude below one. For sufficiently small $T\delta$ choose $m=\lfloor cH\rfloor$ with fixed sufficiently small $c>0$. Then $m\asymp H$ and $e^{Cm}\epsilon\lesssim 1/H$. Divide by $T$. For larger $T\delta$ use the unshifted probe itself and $0\le\Phi_T(x)-|x|\le(\log2)/T$. The resulting uniform error persists through the minimum in $c_0$ and the maximum in $y$. Choosing a maximizing $y$ costs at most twice the same error in regret. To avoid optimized operations on a discontinuous noisy function, use the finite grid of all possible medians in $M^{-1}\mathbb Z\cap[-1/2,1/2]$. At least one median of every finite input lies on this grid. At zero error let $m$ tend to infinity.

## 3. A second upper bound without any translation of the target score

Only contractions of each proposed affine score are needed. The following statement is stronger than access to a continuum of scales. For two finite real random variables $U,U'$ define
$$
 g(r)=\mathbb E f(rU)-\mathbb E f(rU'),\qquad
 b=|\mathbb E|U|-\mathbb E|U'||.
$$
There are absolute constants $A,C>1$ with the following property. At the $m$ fixed points $r_j=1/2+(j+1/2)/(2m)$, $0\le j<m$, suppose $|g(r_j)|\le A^{-m}$ for all $j$. Then
$$
                                b\le C/m .                        \tag{2}
$$
The conclusion is independent of any bound on the support.

Exchange the two variables to arrange the absolute-moment difference to be $b\ge0$. For $\operatorname{Re}z>0$ consider
$$
 H_0(z)=\mathbb E\log(1+e^{-2z|U|})-\mathbb E\log(1+e^{-2z|U'|}),\qquad
 g(z)=bz+H_0(z).
$$
The principal logarithms are analytic because their arguments have positive real parts. On the positive real axis $|H_0|\le\log2$, and throughout the open right half-plane $|\operatorname{Im}H_0|\le\pi$. Therefore
$$
 Q(z)=\frac{g(z)}{2(1+bz)(2\pi\mathrm i+H_0(z))}
$$
is analytic of modulus at most one, since $|2\pi\mathrm i+H_0|\ge\max(\pi,|H_0|)$ and $|1+bz|\ge\max(1,|bz|)$. Suppose $b>0$. From any sample point $b\le 2(\log2+A^{-m})\le2$ if $A\ge4$. At $z_*=4/b\ge2$ we then have $|Q(z_*)|\ge(4-\log2)/(10(2\pi+\log2))>1/25$.

Write $B_j(z)=(z-r_j)/(z+r_j)$ and $P_j=\prod_{k\ne j}B_k$. All factors have modulus at most one in the half-plane. The value
$$
       |P_j(r_j)|\ge \frac{j!(m-1-j)!}{(4m)^{m-1}}
                     \ge (16e)^{-(m-1)}
$$
follows from spacing, $\binom{m-1}j\le2^{m-1}$, and the elementary factorial lower bound. Thus
$$
             J(z)=\sum_{j=0}^{m-1}Q(r_j)P_j(z)/P_j(r_j)
$$
has sup norm at most $m A^{-m}(16e)^{m-1}$, below $1/100$ for a large fixed $A$, for example $A=10^4$. The bounded analytic function $Q-J$ vanishes at all the $r_j$. Dividing out each $B_j$ in turn leaves its sup norm bounded by $101/100$. Indeed $B_j$ maps the right half-plane bijectively onto the unit disk taking $r_j$ to zero, so this is the Schwarz lemma. Consequently
$$
 \frac1{25}\le |Q(z_*)|\le\frac1{100}
       +\frac{101}{100}\prod_j\frac{z_*-r_j}{z_*+r_j}
 \le \frac1{100}+\frac{101}{100}\exp(-mb/4).
$$
This proves (2).

Apply (2) to a pair of compatible tables for each $U=T(Z_i-c_0)$, $U'=T(Z_i'-c_0)$, taking the largest $m$ with $2T\delta\le A^{-m}$. When $T\delta$ is sufficiently small, $m\asymp H$. Each absolute deviation differs by at most $C/(Tm)$. An estimator can use any compatible table, and the same uniform optimization argument as above applies. For larger $T\delta$ use $r=1$, or any fixed $r\in[1/2,1]$, and the simple absolute-value approximation after dividing by $r$. At zero tolerance all rays determine the absolute deviation exactly. This proof permits intercepts tied to the scale $r$ of the score, including the special case of homogeneous scores when the desired median is zero. It does not assume a likelihood model, independent noise, an integration rule for errors, or continuity of reported values.

## 4. Lower bounds uniform over every score, offset and scale

For any $1\le t\le T$ and any real $c$, the restriction of $x\mapsto\Phi_t(x-c)$ to $[-1,1]$ has a degree-$D$ polynomial approximant of error
$$
                    \frac{C}{D} \exp(-D/(4t)),\qquad D\ge1.       \tag{3}
$$
The prefactor is important for joint dependence on $T$ and $\delta$. A strip estimate using just the sup norm of the function would introduce an unnecessary loss.

To prove (3), write $q(\theta)=\Phi_t(\cos\theta-c)$. On the strip $|\operatorname{Im}\theta|\le1/(4t)$ the imaginary part of $w=t(\cos\theta-c)$ has magnitude at most $t\sinh(1/(4t))<1/2$. The real part of $\cosh w$ is strictly positive. Thus $q$ is analytic and periodic there. Direct differentiation gives
$$
       q''(\theta)=-\cos\theta\tanh w+
                        t\sin^2\theta\,\operatorname{sech}^2 w.
$$
On each boundary line $\theta=u+\mathrm i v$ the integral over a period of $|q''|$ is at most an absolute constant. Indeed $|\tanh w|\le C$ and $|\operatorname{sech}^2 w|\le C\operatorname{sech}^2(\operatorname{Re}w)$ by $|\cosh w|^2=\cosh^2(\operatorname{Re}w)-\sin^2(\operatorname{Im}w)$. Also $|\sin\theta|^2=\sin^2 u+\sinh^2 v\le|\sin u|+C/t^2$. The first term in the latter bound gives
$$
 t\int_0^{2\pi}|\sin u|\operatorname{sech}^2(t(\cos u\cosh v-c))\,du
 \le 4/\cosh v
$$
by substitution on each half-period. The second term costs at most $C/t$. Integrate twice by parts in the Fourier coefficient of index $k\ne0$, then shift the integral of $q''$ to the appropriate boundary. The coefficient magnitude is at most $C e^{-|k|/(4t)}/k^2$. The even series through $D$ is a polynomial in $\cos\theta$. Summing the tail proves (3).

Take $D=\lceil C_0 T H\rceil$ for a sufficiently large absolute $C_0\ge2$. Then the bound in (3) is at most $\delta/2$ for all $1\le t\le T$. Indeed $e^{-H}\le T\delta$. On either pair of tables with identical histograms through order $D$, every polynomial of degree at most $D$ of the scalar $v^\top X_i$ has the same empirical average, by expansion and reduction of repeated binary indices. Its argument lies in $[-1,1]$. Thus the entire families of probes differ by at most $\delta$. The same holds for the transposed tables. The value pair in [the exact comparison](precision-lower.tex) forces expected error at least $c_1/D$, even disclosing the common unique optimizer. The other pair in [the decision proof](decision.tex) forces regret at least $c_2/D$, even with the additional disclosures stated above. This proves the $1/(T H)$ term.

For the floor term $\delta$, use [the shifted pair](precision-error.tex) with $n=\lceil 16/\delta\rceil$ for the value problem, and [the one-letter example](decision.tex) with $\mathbb E\kappa=1/n$ for regret. On each axis, full pattern laws have $\ell_1$ distance at most $2/n$. All row and column means of these tables are $1/2$. Since $\Phi_t$ is one-Lipschitz and the offset-dependent constant $\Phi_t(-c)$ cancels, the difference of its averages is at most $2/n$ uniformly in $c$ and $t$. Even adding a signed target term of the form in Section 5 costs at most another $2/n$ because the mean of the target agrees. Thus a common report is possible, with losses at least $c_3\delta$. The two terms follow from separate pairs, and the maximum is within a factor two of the sum.

## 5. Corollary for ordinary logistic labels and a fixed feature map

Let $Y_{ij}=2X_{ij}-1$, and let $U_i=v^\top X_i-c$. The normalized logistic loss to predict item $j$ on the training population is
$$
  \mathcal L_{j,T}(v,c)=\frac1T\mathbb E_i\log(1+e^{-2T Y_{ij}U_i})
                        =L_T(v,c)-\mathbb E_i Y_{ij}U_i .
$$
Use all $j$, $v_j=0$, $\|v\|_1\le1$, $|c|\le1$, and one uniform error budget $\delta$ per scalar loss. A known deterministic penalty may be removed. The average of the reports at $(v,c)$ and $(-v,-c)$ estimates the even part $L_T(v,c)$ to the same tolerance. Conversely the term removed depends only on first and second moments. Its equality on the moment pairs and its error on the floor pairs follow from Section 4. Exactly the same conclusions apply to predictors $U_i=v^\top Y_i-c$ on the centered signs, since $\|v\|_1\le1$ still gives an argument before offset in $[-1,1]$.

Suppose the rows all contain the same number of ones. To evaluate the action $y$ choose as target any $j$ with $y_j=-1$. Set $v_l=2\mathbf1_{\{y_l=1\}}/M$ for binary predictors, or $v_l=\mathbf1_{\{y_l=1\}}/M$ for centered ones. Neither uses the target. The score before offset in the two cases is respectively
$$
      W_i=Z_i+\rho_i,\qquad W_i=Z_i+\rho_i-1/2,
                         \qquad \rho_i=M^{-1}\sum_l X_{il}.
$$
The row density $\rho_i$ is constant. Therefore the mean absolute deviation about a median of $W$ is exactly $F_X(y)$. The possible medians are in $[0,1]$ or $[-1/2,1/2]$, respectively. The ray proof works unchanged, even without knowing the common row count. For the translation proof the binary score and median can first be halved, costing only a constant in the final error. More generally one may restrict the sum of the weight and intercept budgets to one by a common factor two in the affine score. Hence the sharp $B(T,\delta)$ rate needs no predictor equal to the target. In particular both bounds apply on half-regular inputs.

Two useful variants follow.

* With arbitrary row sizes, use the same half-catalogue procedure for an error above the bound of at most $\inf_a\mathbb E|\rho_i-a|$, since absolute deviation about a median is translation invariant and one-Lipschitz in mean absolute difference. Alternatively for each $y$ omit a single coefficient of $y/M$ for binary predictors, or $y/(2M)$ for centered predictors, taking the omitted item as target. This gives extra error at most $1/M$ on every fixed score, hence at most $2/M$ in regret. Using both as upper bounds for ambiguity among compatible inputs is justified when both have a common bound on the spread of $\rho$. One should not replace the full-score observation by target-excluding scores on arbitrary tables without checking what remains identifiable. For example take four sign columns, with all eight words of product $+1$ as rows or instead all eight words of product $-1$, and convert to binary. All proper column histograms agree, so all item prediction losses agree. For a balanced four-item action its four signs have product $+1$. The two expected absolute sign sums are $1$ and $2$, respectively, by enumeration of the parity classes. Their balanced gains are $1/8$ and $1/4$. In this example the row sizes vary, the user side is absent, and no row-size information is given.
* For an unnormalized logistic loss on scores $2T(v^\top X_i-c)$ with $\|v\|_1,|c|\le1$, a precision tolerance $\epsilon$ on that unnormalized loss translates to $\delta=\epsilon/T$ here. On common-row-size inputs the minimax rate for $T\ge1$, $0<\epsilon\le1/4$ is then
$$
                       \Theta\!\left(\frac1{T\log(e+1/\epsilon)}\right).
$$
Changing the score radius can also change the numerical scale of the observations. Any comparison should state which tolerance is held fixed.

## 6. Measuring derivatives changes the precision dependence

Another observation protocol gives the gradient of each normalized objective with respect to the unscaled coefficients $v,c$, each coordinate to absolute error $\delta$. At the same precision the values of the objectives may optionally be supplied. For the full probes and, separately, for the target-excluding logistic objectives on common-row-size inputs, the minimax rates in Section 1 become
$$
 \Theta\left(\delta+\frac1{T\log(e+1/\delta)}\right),
                       \qquad T\ge1,\quad 0<\delta\le1/4 .          \tag{4}
$$
The lower bounds again hold on half-regular inputs with both axes available and the same additional disclosures. This is a statement about all the gradients, which is stronger than having one observed path of gradient descent.

For the upper bound average the gradients at opposite parameters with opposite signs to obtain the gradient of the even part. In particular the negative intercept derivative gives $\mathbb E\tanh(TU)$ for a chosen score $U$, and the other coordinates give $\mathbb E X_j\tanh(TU)$ or their analogues on centered inputs. Use the chosen item labels and proposed median as before. By halving the score and median if necessary we may assume $|c|\le1/2$. Along the ray from zero the derivative in the ray parameter is $\mathbb E U\tanh(rTU)$, estimated within $2\delta$ by a linear combination with coefficient absolute sum at most two. This derivative is nondecreasing on $[0,1]$ and ranges from zero to at most two. A uniform Riemann sum at $\lceil1/\delta\rceil$ subintervals has integration error at most $2\delta$ on the true derivative. Adding $(\log2)/T$ therefore estimates $\mathbb E\Phi_T(U)$ to error $O(\delta)$ using a finite number of gradient evaluations.

For the correction term of Section 2 write $W=\tanh(TU)$ and use instead
$$
 \frac{\mathbb E\tanh(TU+\operatorname{arctanh}(az))-az}{1-(az)^2}
             =\mathbb E\frac{W}{1+azW}.
$$
These measurements have error at most $2\delta$ since $a=1/256$. The power coefficients of the right side are $(-a)^j\mathbb E W^{j+1}$. The same Taylor truncation, interpolation and approximation to $h$ as above give its expected correction $\mathbb E h(W)$ to error at most $C/m+e^{C m}\delta$. Here the readout error is $\delta$ in place of $T\delta$. Choosing $m$ a sufficiently small constant times $\log(e+1/\delta)$ for small $\delta$, then dividing the correction by $T$, proves (4). Large fixed tolerances are covered by a uniform constant bound.

For the lower bound repeat (3) for $q(\theta)=\tanh(t(\cos\theta-c))$. Now the first derivative has uniformly bounded integral of its absolute value on each boundary, because $|\sin(u+\mathrm i v)|\le|\sin u|+C/t$ and the same substitution applies. Thus the Fourier coefficients are at most $C e^{-|k|/(4t)}/|k|$ for $k\ne0$. For $D\ge t$ the degree-$D$ uniform error is at most $C (t/D)e^{-D/(4t)}$ by geometric summation. Take $D=\lceil C_0 T\log(e+1/\delta)\rceil$. Matching the first $D+1$ orders now also matches the degree-$D$ approximations multiplied by one feature. The signed-label gradient terms remain degree at most two. The floor pairs work because the gradient coordinates are bounded in absolute value by two. The same common reports include the values if requested, by (3) and the floor argument.

For instance let $T=1/(\delta\log(1/\delta))$ as $\delta$ decreases to zero. Formula (4) is of order $\delta$, while the value-only rate is of order $\delta\log(1/\delta)/\log\log(1/\delta)$. These protocols give different information in this regime despite the same feature and loss family. A gradient tolerance on coefficients rescaled by $T$ would need separate conversion.

## 7. The case of centered inputs with no intercept

If the item predictors are linear in the centered signs $S=2X-1$ and the intercept is fixed to zero, there is a concrete obstruction. On half-regular tables both minimax losses are of constant order even at **exact precision**, with all inverse temperatures and both axes. This clause concerns the actual observations. It applies with gradients in the allowed weights. An intercept derivative at zero would be an extra measurement.

Indeed all such normalized logistic observations depend only on the frequencies of rows up to independent global sign reversal of each row, and on the analogous column frequencies on the other axis. For an item target $j$ the summand $\Phi_T(v^\top S_i)-S_{ij}v^\top S_i$ is unchanged when the whole row is negated. The statement holds for every $v$ simultaneously, including the constraint $v_j=0$. Differentiating with respect to allowed coefficients preserves equality. For the transposed objective use the columns. Passing from signs to $(X-1/2)$ simply changes a fixed scale. The two counterexamples below use no response-dependent weights in the probes.

**A $16$ by $16$ value pair.** Entries below are described as bits and converted to signs before forming the blocks. Define
$$
 A_e=\begin{pmatrix}
   P&Q^\top&-Q^\top\\
   R&eS&eS\\
   -R&eS&eS
 \end{pmatrix},\qquad e=\pm1.
$$
The two lower row bands are interchanged and negated to obtain the other version. The same operation on the two right column bands also suffices. Hence all the above no-intercept measurements agree. Every row and column of the resulting binary table $(1+A_e)/2$ is half positive. Its gains are $96/512=3/16$ and $88/512=11/64$. The worst absolute estimation error on this pair is $1/128$.

**A $32$ by $10$ item-decision pair.** For $w\in\{\pm1\}^5$ put
$$
   1+\tfrac12(w_1w_2w_3+w_3w_4w_5)
$$
copies of $(w_1,-w_1,\ldots,w_5,-w_5)$ into the first centered table. Obtain the second by exchanging the last two columns. The total multiplicity of each pair $w,-w$ is two in both tables, and the column multiset is identical. Each centered row has sum zero, and the individual column sums vanish because each degree-one monomial is orthogonal to the two degree-three monomials. Again all observations agree. Each optimum is $120/640=3/16$, and the largest sum of two gains obtained with a common item split is $232/640$. The equal mixture of these two possibilities therefore forces worst expected regret at least $4/640=1/160$. One split yielding scores $(120,112)$ and the split obtained by exchanging the last two columns give equality by mixing them fairly.

The combined implications concern a class of readouts. Centering both inputs and allowing an intercept may leave the class unchanged after rescaling. Fixing the intercept to zero after centering can remove information that no increase in precision or scale can restore within that class. Neither assertion compares the held-out performance of any fitted model.

## 8. Precedents, limitations and reproducible checks

There is a parallel derivation by an independent reviewer in [the loss precedent note](referee-loss-prior.md), with a translation argument also covering $T<1$. The radial bound (2) above uses only a bounded part of each ray. [Huggins, Adams and Broderick, Section 3 and Appendix B](https://arxiv.org/pdf/1709.09216#page=5) already approximate bounded logistic objectives by low-order polynomial statistics, including approximation considerations for derivatives. [Dexter, Drineas and Khanna, Lemma 2.1 and its proof](https://arxiv.org/pdf/2412.02639#page=11) already use scaling of logistic scores for ReLU approximation under a relative-error hypothesis. The logarithmic ill-conditioning of distributional inversion has precedents, for example [Dedecker and Michel, Theorem 2](https://arxiv.org/pdf/1302.6103#page=3) for independent convolution observations and Wasserstein loss. These facts support treating the polynomial, scaling and analytic continuation tools as methods with existing foundations. The present questions concern absolute deterministic errors on a complete family of objective values or gradients and the sharp residual risk for a different optimization problem. They impose no algorithmic running-time bound or privacy guarantee. No priority claim is made.

The finite script below is the source of the two synthetic comparisons. Its SHA-256 prefix is f14f32cd0f60 with a single trailing newline, using CPython 3.12.16 and the root lock-file digest prefix fbc425c3b208. All inputs are synthetic. There is no training or data split. The $16$ by $16$ example was selected after a search through balanced sign blocks, with the chosen entries specified in full for exhaustive verification. Each value and best shared score is checked over all 12,870 or 252 balanced actions, with no simulation. The node denominators were also checked using rational arithmetic at 2,080 points. The exponential products and 1,155 scalar identities were compared with the displayed tolerances. On 72 grids of 8,192 angles the largest midpoint-rule estimates of the two contour integrals were 8.166 and 4.172 after rounding. The numerical quadrature does not supply the analytic bound. Run from the repository root.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 0,1 uv run --offline --locked python -B -W error - <<'PY'
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import cosh, log, pi, tanh, atanh, exp, prod
import sys
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
print(sys.version.split()[0])

def bits(*rows):
    return [[2*int(v)-1 for v in row] for row in rows]

P=bits("10111000","10101100","00110101","00011011","01001011",
       "11010010","11000101","01100110")
Q0=bits("00110011","11100100","10110001","00111001")
R=bits("01111000","00001111","00100111","11000110")
S=bits("0011","0011","1100","1100")

def make(e):
    A=[p+list(q)+[-v for v in q] for p,q in zip(P,zip(*Q0))]
    for sign in (1,-1):
        A.extend([sign*v for v in r]+2*[e*v for v in s] for r,s in zip(R,S))
    return A

def canonical(rows):
    return Counter(tuple(r[0]*v for v in r) for r in rows)

def validate(X,Y):
    for trans in (False,True):
        a,b=[list(zip(*m)) if trans else m for m in (X,Y)]
        assert canonical(a)==canonical(b)
        assert all(sum(r)==0 for r in a+b)
    n,m=len(X),len(X[0])
    def gain(A,half):
        z=sorted(2*sum(row[j] for j in half) for row in A)
        return sum(z[n//2:])-sum(z[:n//2])
    pairs=Counter((gain(X,h),gain(Y,h)) for h in combinations(range(m),m//2))
    best1,best2=max(i for i,j in pairs),max(j for i,j in pairs)
    joint=max(i+j for i,j in pairs)
    print(n,m,sum(pairs.values()),best1,best2,joint,Q(best1,2*n*m),
          Q(best2,2*n*m),Q(best1+best2-joint,4*n*m))
    return best1,best2,joint,pairs

assert validate(make(1),make(-1))[:3]==(96,88,184)
X=[]
for a,b,c,d,e in product((-1,1),repeat=5):
    X.extend([[a,-a,b,-b,c,-c,d,-d,e,-e]]*(1+(a*b*c+c*d*e)//2))
Y=[row[:8]+row[:7:-1] for row in X]
i,j,z,pairs=validate(X,Y)
assert (i,j,z)==(120,120,232) and pairs[120,112] and pairs[112,120]

# Exact spacing and product bounds in (2).
nodes=tests=0
for m in range(1,65):
    r=[Q(1,2)+Q(2*j+1,4*m) for j in range(m)]
    for x in r:
        val=prod(abs((x-y)/(x+y)) for y in r if x!=y)
        assert val>=Q(1,43)**(m-1)
        nodes+=1
    for b in (Q(2),Q(1,2),Q(1,13),Q(5,7)):
        z=4/b
        l=prod((z-x)/(z+x) for x in r)
        assert float(l) <= exp(-float(m*b)/4)*(1+1e-12)
        tests+=1
print("rational nodes and decay",nodes,tests)

# Scalar identities for the two observation protocols.
def f(u): return abs(u)+log(1+exp(-2*abs(u)))
checks=0
for T in (1,2,8,64,256):
    for x in (-1,-.5,-.01,0,.01,.5,1):
        u=T*x; w=tanh(u)
        assert abs(f(u)+log((1+abs(w))/2)-abs(u)) < 1e-12
        for j in range(-16,17):
            a=j/4096
            d=atanh(a)
            assert abs(f(u+d)-f(u)-log(cosh(d))-log(1+a*w))<1e-12
            assert abs((tanh(u+d)-a)/(1-a*a)-w/(1+a*w))<1e-12
            checks+=1
print("log and derivative comparisons",checks)

# Numerical quadrature for the two shifted contour integrals.
# This tests the contour-bound scale, not the continuous integral.
from cmath import cos as ccos, sin as csin, cosh as ccosh, tanh as ctanh
pts=2**13
bounds=[0.,0.]
total=0
for T in (1,2,4,8,16,32,64,128):
    for c in (-2.,-1.,-.999,-.75,0.,.5,.999,1.,2.):
        acc=[0.,0.]
        for j in range(pts):
            u=complex(2*pi*(j+.5)/pts,1/(4*T))
            a=ccos(u); s=csin(u); w=T*(a-c)
            acc[0]+=abs(-a*ctanh(w)+T*(s/ccosh(w))**2)
            acc[1]+=abs(T*s*(1/ccosh(w))**2)
        for k in range(2):
            bounds[k]=max(bounds[k],acc[k]*2*pi/pts)
        total+=1
assert max(bounds)<16
print("contour grids and maxima",total,*bounds)
PY
~~~

## 9. How small can the intercept be?

Fix $T=1$ and **centered sign predictors** $S_{il}=2X_{il}-1$. For every target $j$ and $\|v\|_1\le1$, $v_j=0$, the loss report differs by at most $\delta$ from
$$
    \mathbb E_i\big[f(b+v^\top S_i)-S_{ij}(b+v^\top S_i)\big]      \tag{5}
$$
at a *single fixed known* intercept $0<b\le1$. Also supply the histogram of row sizes, or impose all row sums equal to $M/2$. Write $H_b=\log(e+b/\delta)$. The following are minimax orders over unrestricted finite sizes.

* Both minimax losses are $\Theta(1/H_b)$ for $0<\delta\le1/4$. The upper bound works with the single intercept in (5). Both lower bounds hold even if all intercepts in $[-b,b]$ are supplied in the **item-prediction** family.
* The item-regret lower bound also permits every histogram of users at every order, hence every transposed loss exactly. The new value lower bound only asserts the item-prediction observation, including row sizes. At $b=0$, the stronger two-sided examples in Section 7 apply.
* At every fixed $b>0$, exact readings identify every proper item histogram. In conjunction with the row-size data they identify the full empirical multiset of rows. For $b/\delta$ bounded, no vanishing uniform guarantee follows. The procedures below can be very expensive in the catalogue size.

**Holding features and offset fixed while changing the loss.** On these same centered half-regular inputs give the same weight and target restrictions with a known $b>0$. The squared objective $\mathbb E(S_{ij}-b-v^\top S_i)^2$ and its derivatives depend only on first and second moments. Any of the exact matched second-order hard pairs in Sections 1 and 4 therefore leaves a constant worst-case ambiguity for that family even with both axes and perfect precision. The logistic family at the same intercept and with those feature restrictions gives vanishing ambiguity as $\delta\to0$. This comparison concerns information present in the objective functions. It gives no ordering of fitted predictors.

### A Taylor coefficient that stays observable

For $0<b\le1$ denote $a_k(b)=f^{(k)}(b)/k!$. For an absolute $k_0$ and every $k\ge k_0$, at least one of $l=k,k+2$ satisfies
$$
               |a_l(b)|\ge c b\,2^{-l}/l .                       \tag{6}
$$
To see this put $r=\pi/2$. The function
$$
        \psi(z)=\log\left(\frac{2\cosh z}{1+z^2/r^2}\right)
$$
is analytic and even on the disk $|z|<3r$, taking the branch real at zero. The two zeros at $\pm\mathrm i r$ are removable in the ratio, and the remaining zeros of the numerator lie outside that open disk. On disks of radius three centered at any point of $[0,1]$, its degree-$l$ Taylor coefficient is $O(3^{-l})$ by Cauchy's formula, uniformly since $4<3r$. For odd $l$ the constant at center zero vanishes, and integrating the derivative in the center gives the stronger $O(b(l+1)3^{-l})$.

The contribution from $\log(1+z^2/r^2)$ at $b$ has absolute value
$$
 \frac2{l R^l}\begin{cases}
      |\cos(l\theta)|,&l\text{ even},\\
      |\sin(l\theta)|,&l\text{ odd},
    \end{cases}
 \quad R=\sqrt{r^2+b^2}<2,\qquad \theta=\arctan(b/r).
$$
This follows by expanding the two linear factors around $b$. For both parities the maximum of the two trigonometric factors at $k,k+2$ is at least $\sin(2\theta)/2\gtrsim b$ by the sine subtraction formula. For even $k$ and $b<1/k$ the factor at $k$ is itself bounded below by an absolute constant. Thus for odd $k$ the $\psi$ remainder is smaller by $O(k^2(2/3)^k)$, and for even $k$ the same bound holds using either $b\ge1/k$ or the last constant lower bound. This proves (6). Taking $k$ of the appropriate parity lets us obtain any desired degree of a sign monomial by repeating an input position in pairs. No assumption that each individual derivative is nonzero is required.

### Stable recovery of low orders

Fix an integer $D\ge2$. We estimate every sign monomial of degree at most $D$ using the proper sets of columns. Select a target outside the prescribed set. A degree-zero mean is known. For each nonempty product choose $k$ of the same parity at least its degree and at least $k_0$, increasing minimally by twos, and choose $l=k$ or $k+2$ from (6). Thus $l\le d=D+k_0+3$. For a vector $w$ of norm $\|w\|_1\le1$ supported on these columns and $|u|\le1$, put $v=a u w$ for the fixed $a=1/256$. Read the parity part of (5) in $u$ that agrees with $l$, by taking halves of the sum or difference at $u$ and $-u$. The signed target term is affine in $u$, so has zero coefficient at order $l\ge2$. The exact order-$l$ coefficient is
$$
                       a^l a_l(b)\,\mathbb E(w^\top S_i)^l.
$$
For a uniform bound on the Taylor tail, the even terms of $f(b+z)$ have coefficients $O(1)$ on $|z|\le1$ by analytic continuation to a neighborhood of the closed disk about each such real center. The odd terms have coefficients $O(b)$ by applying Cauchy's formula on the same unit disks to $f'$ and integrating in the center from zero. Thus the tail after degree $2d$ is $O(a^{2d+1})$ for the even part and $O(b a^{2d+1})$ for the odd part. In the even case the proof of (6) also gives $|a_l(b)|\ge c2^{-l}/l^2$ independently of $b$.

Interpolate at the $2d+1$ nodes of Section 2. After dividing out the coefficient in (6), the resulting error on $\mathbb E(w^\top S_i)^l$ is at most
$$
       C d^2\, 3^{2d+1}(2/a)^d(\delta/b +a^{2d+1}).
$$
To recover the desired product let $j_1,\ldots,j_l$ list its coordinates with enough repetitions in pairs. Average the above estimate at $w=l^{-1}\sum_{h=1}^l \xi_h e_{j_h}$ against $\prod_h\xi_h$ over independent fair signs $\xi_h$, and multiply by $l^l/l!\le e^l$. In the power expansion the surviving terms use each indexed sign exactly once. This polarization applies even with repeated positions. Repeated factors cancel in pairs since entries are signs. Consequently each required moment has error bounded by
$$
   C d^2 e^d\, 3^{2d+1}(2/a)^d(\delta/b +a^{2d+1}).
$$

The full product, if required, is the mean row parity directly supplied by the row-size histogram. For each $y,c_0$ use the degree-$D$ truncated series for the absolute value as in [the absolute risk proof](precision-upper.tex) on $\frac1{2M}\sum_j y_j S_{ij}-c_0$. The linear expression has coefficient absolute sum at most one. The power coefficient cost is $O(3^D)$ even after reducing repeated factors. The Taylor remainder after all multiplications is $O(d^2(54e\,a)^d)$, exponentially small since $54e<256$. The readout term is at most $e^{Cd}\delta/b$. Thus for $H_b$ sufficiently large, choosing $D=\lfloor c_0' H_b\rfloor$ with sufficiently small absolute $c_0'>0$ gives overall error $O(1/H_b)$ including the approximation error of order $1/D$. Use the trivial bound otherwise. Uniform optimization proves both asserted upper bounds. At exact precision (6) and derivatives in each direction determine the proper monomials and their histograms exactly.

### Lower bounds for any allowed offsets

Use the word law of [the exact moment construction](precision-lower.tex) at order $D=\lceil C H_b\rceil\ge2$. Thus there is a rational law on a positive mean $S_0$, sign $\kappa$ and sign word $Z$ of length $L$ such that
$$
 S_0=L^{-1}\sum_q Z_q\ge g\asymp 1/D,\quad
 \mathbb E\kappa>2/3,\qquad
 \mathbb E\Big[\kappa\prod_{q\in J} Z_q\Big]=0
$$
for every odd list $J$ of at most $D-1$ positions. We will need odd lists of length $D$ if $D$ is odd, so round $D$ up to an **even** integer. Increase $L$ to make the residual operator norm of the kernel $Z_q-S_0$ below $g/256$. Every use of a word or sign law specifies rational multiplicities of finitely many named rows. A pair of opposite columns counts both orientations equally.

The following input pairs agree on all item histograms through order $D$ and also on the distribution of full rows up to global reversal of each row, with all column names retained. Consequently the expected $f(v^\top S_i)$ agrees exactly at intercept zero for every $v$. For every $|c|\le b$, the difference
$$
   f(v^\top S_i+c)-f(v^\top S_i)
             =\int_0^c\tanh(v^\top S_i+t)\,dt
$$
has expectations differing between the two tables by at most $C b\exp(-D/4)$ by the degree-$D$ approximation to $\tanh$ from Section 6 at $T=1$. The target term agrees exactly by order two. Taking $C$ in the choice of $D$ large enough gives common reports within $\delta$ at all parameters. In particular no assumption on how the errors are correlated across intercepts can be inferred from a consistency check against one possible exact family.

**Value.** Use columns $(q,\tau)$ with uniform $q$ and $\tau=\pm1$. In one table take a uniform independent row sign $\eta$ and centered entries $\eta\tau Z_q$. In the second replace $\eta$ by $\kappa$. Replicate to the same row count. Both tables have zero sign margins by the opposite columns and the odd moment at one position. All even products of the named columns agree by cancellation. Odd products through $D$ have zero mean by construction. Their full projective row laws coincide simply by disregarding the row sign.

In the first table the balanced item labels $\tau$ give row contrast $\eta S_0/2$, so the value is at least $\mathbb E S_0/2$. For any balanced item choice on the second table let $v_q$ be its label half-difference across $\tau$ and $\mu$ their uniform mean. Twice the user score before balancing equals $\kappa(\mu S_0+E)$ with $\mathbb E E^2\le(g/256)^2$ by the residual norm. In bounding the mean deviation choose the center $\mu g$ for this doubled score. We get
$$
   2F(y)\le |\mu|\,\mathbb E|\kappa S_0-g|+g/256
     \le\mathbb E S_0-g\mathbb E\kappa+g/256.
$$
The gap is at least a positive absolute constant times $g$. All row sizes are $M/2$ and all column sizes are $N/2$. Full user-side summaries are not supplied for this value comparison.

**Item regret.** Give two row groups equal mass. Make two item groups each of mass $1/2$, each containing the same list of opposite column pairs $(q,\tau)$. On each row also use an independent uniform sign word $V$ of length $L$ of exact mean zero. Its normalized operator norm is at most $1/\sqrt{L-1}$ by the covariance calculation in [the exact moment construction](precision-lower.tex). Require this below $g/256$ as well. The centered entries in world $e=\pm1$ are
$$
 \begin{array}{c|cc}
 &\text{first group }(q,\tau)&\text{second group }(q,\tau)\\ \hline
 \text{first row group} &\tau\kappa Z_q & e\tau V_q\\
 \text{second row group}&\tau V_q       & e\tau\kappa Z_q .
 \end{array}
$$
Both margins again vanish. Reversing the paired orientations in the second item group interchanges the two tables, so all user histograms and the optimal value agree. For the first row group the ordinary row laws are identical, using symmetry of $V$. In the second, reversing the entire row produces the opposite version in law up to negation of the independent symmetric $V$. Hence the projective row laws agree. Any product that changes in the second group has an odd number of signal letters and has zero mean through order $D$, giving the required moments.

For an action let $v_q,w_q$ be the two half-differences and let $a,c$ be their respective means. Four times the score before user balancing is $\kappa a S_0$ plus an error on the first group, and $e\kappa c S_0$ plus an error on the second. On each group the error has $L^2$ norm at most $g/128$ by the two residual bounds. Thus four times the balanced score differs by at most $g/128$ from the mean absolute deviation of the ideal two-group variable. An oracle uses $v_q=1,w_q=-e$ on all positions to attain $\mathbb E S_0/4$, as both residuals annihilate constants. The ideal variable in this case is symmetric with zero as a median. The achieved score is a lower bound on the optimum, sufficient for what follows.

For any common choice, ignoring the two residuals, the absolute deviation at a median is at most $(|a|+|c|)\mathbb E S_0/2$ by using center zero. If $\min(|a|,|c|)\le1/2$, this loses at least $g/4$ relative to $\mathbb E S_0$ in both worlds. Otherwise in exactly one world $a$ and $ec$ have the same sign. For that world choose center $\operatorname{sgn}(a)g/2$ for the ideal variable. This reduces the zero-center bound by $(g/2)\mathbb E\kappa>g/3$ because both signal magnitudes are at least $g/2$. The average loss across the worlds is thus at least $g/6$ before residuals in the latter case. After subtracting $g/128$ and dividing by four there remains a lower bound $c' g$ in both cases. The same bound applies after mixing actions independently of the unknown version. Hence the worst regret is $\Omega(1/H_b)$ even with every user histogram known exactly. Uniform replication on both axes makes these pairs square if desired. Copies only permit fractional effective labels, already covered by the inequalities.

Together the upper and lower proofs show that in this centered family a small fixed intercept is useful in proportion to how accurately it is measured. The relevant quantity for consistency is $b/\delta\to\infty$, even if $b$ itself tends to zero.

### Independent checks of the small-intercept argument

Same root environment as Section 8. This additional script, SHA-256 prefix 89362c034266, uses exact rational arithmetic for 2,907 Taylor-coefficient pairs and 240 mixed signal and noise products with maximum requested order from two to sixteen. It verifies the required interpolation identities without explicitly expanding the large finite populations. The assertions on the coefficients at these grid points are synthetic checks of scale, independent of the analytic argument in (6).

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 0,1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as Q
from math import comb, prod, lcm
import sys
if not __debug__:
    raise RuntimeError("Use assertions")
print(sys.version.split()[0])

# u=tanh(b) with 0<u<=3/4 implies u<=b<=2u<=3/2 and b<1.
tests=0
for u in [Q(i,64) for i in range(1,49)]+[Q(1,2**j) for j in (8,32,128)]:
    g=[u]
    for k in range(66):
        g.append((int(k==0)-sum(g[i]*g[k-i] for i in range(k+1)))/(k+1))
    for k in range(8,65):
        top=max(abs(g[l-1])*2**l for l in (k,k+2))
        assert top>=u/64
        if k%2==0:
            assert top>=Q(1,128*k)
        tests+=1
print("Taylor coefficient pairs",tests)

def letter(L,S,j):
    A=(1+S)*L/2
    assert A.denominator==1
    a=int(A)
    return Q(sum((-1)**(j-k)*comb(a,k)*comb(L-a,j-k) for k in range(j+1)),comb(L,j))
checks=0
for d in range(1,9):
    z=[Q(1,32),Q(1,4)]+list(map(Q,range(1,d)))
    g=Q(1,32*d)
    v=[1/(x*prod(x*x-y*y for y in z if x!=y)) for x in z]
    v=[x/v[0] for x in v]
    p=[x/sum(map(abs,v)) for x in v]
    b=sum(p)
    assert b>Q(2,3)
    S=[x/d for x in z]
    avg=sum(abs(x)*s for x,s in zip(p,S))
    assert g<=avg<3*g
    assert avg-sum(abs(x)*abs((s if x>0 else -s)-g) for x,s in zip(p,S))==g*b
    L=2*(256*32*d)**2
    assert Q(1,L-1)<(g/256)**2
    assert L%2==0
    for j in range(1,2*d,2):
        assert sum(x*letter(L,s,j) for x,s in zip(p,S))==0
        for k in range(2*d-j+1):
            assert sum(x*letter(L,s,j)*letter(L,Q(0),k) for x,s in zip(p,S))==0
            checks+=1
    for j in range(1,2*d,2):
        assert letter(L,Q(0),j)==0
print("one-intercept word checks",checks)
PY
~~~
