# How much can the sign optimum change at fixed row and column Grams?

25 December 2026 · Independent derivation for the intersections study.
The multiscale example in the question is due to the study lead. The
lower bound below is my argument. This note makes no claim of priority.

**Answer.** The logarithm is necessary. For real $N\times M$ matrices
$A,B$ with entries in $[-1,1]$ and
$$
AA^\top=BB^\top,\qquad A^\top A=B^\top B,
$$
write $D(H)=\max_{x,y} x^\top H y/(NM)$ over sign vectors, and put
$\alpha=D(A)$ and $b=D(B)>0$. Then, with natural logarithms,
$$
\boxed{\alpha\ \ge\ \frac{b^2}{200}\big(1+\log(1/b)\big).}
$$
The order is sharp over all finite sizes, even if both matrices must
have every row and column sum zero. The sharpness argument here is for
bounded real entries. The lower bound applies directly to sign matrices.

The obstruction is visible at many different pairs of row and column
thresholds. At each pair, the two Gram identities force a large singular
direction in one corner of $B$ to be paid for in the opposite corner of
$B$ or in the large singular directions of a row restriction of $A$.
Counting only the latter directions matters because the unrestricted
Hilbert–Schmidt norm can be dominated by small singular values. Their
weighted count localizes the cost to each pair of thresholds.

## Normalization and factorization

Use uniform probability measures $\mu,\nu$ on rows and columns. A kernel
$H$ acts by $(Hg)(x)=\int H(x,y)g(y)\,d\nu(y)$, its adjoint integrates
against $\mu$, and $\|H\|_{\rm HS}^2=\iint H^2\,d\mu\,d\nu$. Write
$\|\cdot\|$ for the $L^2$ operator norm. The hypotheses become
$AA^*=BB^*$ and $A^*A=B^*B$. We have $D(H)=\|H\|_{\infty\to1}$ by
maximizing a bilinear form on two cubes. Also
$$
b\le \|B\|=\|A\|\le\sqrt{\alpha},
$$
since $AA^*$ has $\infty\to\infty$ norm at most
$\|A\|_{1\to\infty}\|A^*\|_{\infty\to1}\le\alpha$. Put $R=\alpha/b^2\ge1$.

We use the real Grothendieck factorization in the following form,
with a proof included below. There exist densities $r,c_0\ge0$ on
rows and columns, each of integral one, such that
$$
|\langle f,Ag\rangle|\le K\alpha
\left(\int rf^2\,d\mu\right)^{1/2}
\left(\int c_0 g^2\,d\nu\right)^{1/2},
\qquad K=\frac{\pi}{2\operatorname{arsinh}(1)}.
\tag{1}
$$
Rows or columns of zero density vanish in $A$ by (1) and in $B$ by
the Gram identities. We work on the positive supports, with the
original measures. In operator notation (1) says
$$
A=K\alpha\, r^{1/2} C c_0^{1/2},\qquad \|C\|\le1.
\tag{2}
$$
Here and below multiplication by a function denotes a diagonal
operator. In particular, $C$ is obtained by dividing the kernel by
$K\alpha\sqrt{r(x)c_0(y)}$.

## An inequality for opposite corners

For any row and column projections $P,Q$, put
$$
E=PAQ,\quad X=PA(I-Q),\quad Z=(I-P)A(I-Q),
\qquad W=PBQ,\quad Y=PB(I-Q),\quad F=(I-P)B(I-Q).
$$
Let $\Pi$ be the projection onto the left singular vectors of $PA$
with singular values at least $\tau>0$. Then
$$
\|W\|^2-\tau^2\ \le\ \|F\|_{\rm HS}^2+\|\Pi E\|_{\rm HS}^2.
\tag{3}
$$

To see this, let $h(T)=\operatorname{tr}(T-\tau^2 I)_+$ for a positive
operator $T$. It equals the maximum of
$\operatorname{tr} L(T-\tau^2 I)$ over orthogonal projections $L$.
The two common compressions are
$$
M=PAA^*P=EE^*+XX^*=WW^*+YY^*,\qquad
N=(I-Q)A^*A(I-Q)=X^*X+Z^*Z=Y^*Y+F^*F.
$$
Using the maximizing projection $\Pi$ for $M$ gives
$h(M)\le h(XX^*)+\|\Pi E\|_{\rm HS}^2$. Since
$h(N)\ge h(X^*X)=h(XX^*)$, this bounds $h(M)-h(N)$ from above.
For a lower bound, take a maximizing spectral subspace for $YY^*$
and adjoin a leading left singular vector of $W$. Enlarging the space
costs at most $\tau^2$ in the term for $YY^*$ and captures at least
$\|W\|^2$ from $WW^*$. Hence $h(M)\ge h(YY^*)+\|W\|^2-\tau^2$.
Finally $h(N)\le h(Y^*Y)+\|F\|_{\rm HS}^2$. This proves (3).

## Localization of the singular directions

Fix $\tau=b/4$ and take any positive thresholds $t,s$ with
$$
ts=L=\left(\frac{\tau}{2K\alpha}\right)^2 .
$$
Set $\rho=r/t$, $\eta=c_0/s$, $P=1_{\{\rho\le1\}}$ and
$Q=1_{\{\eta\le1\}}$. The masses near these thresholds will be measured by
$$
w(z)=e^{-|\log z|/4},\qquad
H(t)=\int r\,w(\rho)\,d\mu,\qquad J(s)=\int c_0\,w(\eta)\,d\nu,
\qquad \delta^2=\frac{H(t)J(s)}{L}.
$$
Thus $\delta^2=\iint \rho\eta\,w(\rho)w(\eta)\,d\mu\,d\nu$.
We claim
$$
\|F\|_{\rm HS}\le\delta,\qquad \|\Pi E\|_{\rm HS}\le\delta .
\tag{4}
$$
The first bound follows from $|B|\le1$ and
$\rho\eta\,w(\rho)w(\eta)\ge1$ whenever $\rho,\eta>1$.

For the second bound split the kernel $A$ as $A=D+G$, entrywise by
$$
D(x,y)=\frac{A(x,y)}{1+\rho(x)\eta(y)},\qquad
G(x,y)=\frac{\rho(x)\eta(y)}{1+\rho(x)\eta(y)}A(x,y).
$$
We use two different bounds on these pieces,
$$
\begin{aligned}
\|\rho^{1/4} D\eta^{1/4}\|,\quad
\|\rho^{-1/4} D\eta^{-1/4}\| &\le K\alpha\sqrt L=\tau/2,\\
\|P \rho^{1/4}G\|_{\rm HS},\quad
\|P G\eta^{-1/4}\|_{\rm HS} &\le \delta .
\end{aligned}
\tag{5}
$$

For the first line, by (2) the only change to the contraction $C$,
apart from the factor $K\alpha\sqrt L$, is entrywise multiplication
by $(\rho\eta)^p/(1+\rho\eta)$ with $p=3/4$ or $1/4$. This multiplier
has norm at most one on operators. Indeed, for $a=\rho(x)$ and
$z=1/\eta(y)$, write it as
$$
\frac{a^p z^{1-p}}{a+z}
=\int_0^\infty (ua)^p e^{-ua}(uz)^{1-p}e^{-uz}\,\frac{du}{u}.
$$
Each integrand multiplies $C$ by a function on the left and another
on the right. Test against unit vectors, use $\|C\|\le1$, and apply
Cauchy–Schwarz in $du/u$ to the two resulting vector norms. The bound is
$$
\left(\frac{\Gamma(2p)}{2^{2p}}\,
      \frac{\Gamma(2-2p)}{2^{2-2p}}\right)^{1/2}
=\sqrt{\pi/8}<1,
$$
since $\int_0^\infty (ua)^{2p}e^{-2ua}\,du/u$ is independent of $a$.

For the second line of (5) use $|A|\le1$. On $\rho\le1$ put
$h=-\log\rho\ge0$ and $k=\log(\rho\eta)$. Dividing either squared
weighted kernel by $\rho\eta$ gives an upper bound
$$
\max(\rho^{1/2},\eta^{-1/2})\,\frac{\rho\eta}{(1+\rho\eta)^2}
\le e^{-h/2-|k|/2}\le w(\rho)w(\eta).
$$
The last step uses $|\log\eta|=|h+k|\le h+|k|$. Integrating proves (5).

Let $U,V$ be isometries whose columns are the left and right singular
vectors of $PA$ for singular values in $[\tau,\infty)$. Thus
$\Pi=UU^*$, $PA V=U\Sigma$, $A^*P U=V\Sigma$ and $\Sigma\ge\tau I$.
If there are no such vectors then (4) already holds. Otherwise put
$$
u=\|\rho^{1/4}U\|_{\rm HS},\qquad v=\|\eta^{-1/4}V\|_{\rm HS}.
$$
Apply (5) in the two singular vector equations to obtain
$$
\tau u\le (\tau/2)v+\delta,\qquad
\tau v\le (\tau/2)u+\delta .
$$
For example, $\rho^{1/4} P D V$ factors as
$P(\rho^{1/4}D\eta^{1/4})(\eta^{-1/4}V)$, while
$\rho^{1/4} P G V$ has Hilbert–Schmidt norm at most $\delta$ because
$\|V\|=1$. The adjoint equation uses the negative powers in (5).
We get $\max(u,v)\le2\delta/\tau$. As $PU=U$, (2) yields
$$
\|\Pi E\|_{\rm HS}=\|Q A^* U\|_{\rm HS}
\le K\alpha\sqrt L\,\|\rho^{1/2}U\|_{\rm HS}
\le (\tau/2)u\le \delta.
$$
This proves (4).

## Integrating over the thresholds

If $t,s\ge16R$, testing $PBQ$ on maximizing signs for $B$ gives
$$
\|W\|\ge b-\sqrt\alpha\,\big(t^{-1/2}+s^{-1/2}\big)\ge b/2
$$
by the tail bounds for the two densities. Combining (3) and (4),
$$
\frac{3b^2}{16}\le2\delta^2=\frac{2H(t)J(L/t)}{L},
\qquad
1\le8K\sqrt{32/3}\,R\sqrt{H(t)J(L/t)} .
$$
Both $H(t)$ and $J(L/t)$ integrate to $8$ in $dt/t$ on $(0,\infty)$
by the choice of $w$. Integrating the last inequality on
$16R\le t\le L/(16R)$ and using Cauchy–Schwarz therefore gives
$$
\left(\log\frac{L}{(16R)^2}\right)_+
\le 64K\sqrt{32/3}\,R .
$$
Since $L=(8KRb)^{-2}$, it follows that
$$
2\log(1/b)\le64K\sqrt{32/3}\,R+4\log R+2\log(128K).
$$
Using $R\ge1$ and $K<1.8$ gives $1+\log(1/b)\le200R$.

## Matching family

Use $n\ge1$ row and column groups with masses
$p_i=p_0\,4^{-i}$, $q_i=p_{n-1-i}$ for $0\le i<n$, where
$p_0=3/(4(1-4^{-n}))$. They are rational, so finite uniform spaces
realize them exactly. Write $f_i,g_i$ for their $L^2$-normalized
indicators and let $\lambda=p_0 2^{-n}$. The study lead's example is
$$
A=\lambda\sum_{i=0}^{n-1} f_i g_i^\top,\qquad
B=\lambda\left(f_0g_{n-1}^\top+\sum_{i=1}^{n-1} f_i g_{i-1}^\top\right).
$$
The two lists on each side are orthonormal, so permuting the matching
preserves both Grams. Nonzero entries of $A$ are $1/2$. Those of $B$
are $2^{-n}$ on the first block and one on every other occupied block.
Both matrices are nonnegative, so the constant signs attain
$$
\alpha_n=2n\lambda^2,\qquad
b_n=p_0\lambda+(n-1)\lambda^2=(2^n+n-1)\lambda^2.
$$
For any $0<b\le9/32$, take $n=\lfloor\log_2(9/(16b))\rfloor$.
Then $b_n\ge(9/16)2^{-n}\ge b$ and $2^{-n}\le32b/9$. Scaling both
matrices by $b/b_n$ gives exactly $D(B)=b$ with
$D(A)\lesssim b^2(1+\log(1/b))$. For larger $b$ a constant pair suffices.
Tensoring both kernels with $(1,-1)^\top(1,-1)$ makes every row and
column sum zero. It preserves both Gram equalities and the two sign
optima since the two copies turn a sign test into a difference of signs
divided by two, and opposite signs realize every original sign test.

## Finite proof of (1)

Here are the standard Gaussian rounding and separation steps for
completeness. Write $a_{xy}=\mu(x)\nu(y)A(x,y)$ and
$s=\operatorname{arsinh}(1)$. Unit vectors $u_x,v_y$ can be replaced
by unit vectors whose cross inner products are
$\sin(s\langle u_x,v_y\rangle)$. Take the orthogonal direct sum of
odd tensor powers $2k+1$ with coefficients
$\sqrt{s^{2k+1}/(2k+1)!}$, inserting $(-1)^k$ on the second side.
Their squared norms are $\sinh s=1$. A uniform random hyperplane on
the finite span gives signs with expected product
$(2/\pi)\arcsin(\sin(s\langle u_x,v_y\rangle))
= K^{-1}\langle u_x,v_y\rangle$ by the angle formula. Vectors of norm
at most one can first be padded to unit norm in separate orthogonal
directions. Consequently
$|\sum a_{xy}\langle u_x,v_y\rangle|\le K\alpha$.

Consider the compact convex set of symmetric block matrices with
diagonal blocks $K\alpha\operatorname{diag}(p)$ and
$K\alpha\operatorname{diag}(q)$, and off-diagonal blocks $-a,-a^\top$,
where $p,q$ range over probability vectors. If the set missed the
positive semidefinite cone, strict separation would give a positive
semidefinite witness with strictly negative trace pairing against every
matrix in the set. Write that witness as a Gram matrix of vectors
$u_x,v_y$. Maximizing the pairing over $p,q$ would imply
$$
K\alpha(\max_x\|u_x\|^2+\max_y\|v_y\|^2)
<2\sum a_{xy}\langle u_x,v_y\rangle,
$$
contradicting the preceding inequality after normalizing each side
by its maximum norm and using $2ab\le a^2+b^2$. The positive
semidefinite choice therefore exists. Evaluating its quadratic form
on $(tf,t^{-1}g)$ and optimizing over $t>0$ gives (1) with
$r=p/\mu,\ c_0=q/\nu$.
