# A stronger lower bound when a backward step is bounded

25 December 2026 · Internal proof note · [Gram manuscript](paper.tex) · [Factorization](inequality.tex)

Use probability-normalized kernels on finite probability spaces, deleting points of mass zero. All vector and operator norms have probability normalization. Write $D(A)=\|A\|_{\infty\to1}$, $\alpha=D(A)$ and $b=D(B)>0$. Suppose $|A|,|B|\le1$ entrywise and $AA^*=BB^*$, $A^*A=B^*B$.

**Claim.** Suppose there exists a kernel $C_-$ of magnitude at most one such that
$$
                     AA^*B=A C_-^* A.
$$
Then there is an absolute $c>0$ such that
$$
                     \alpha\ge c b^2 \log^{3}(e/b). \tag{1}
$$
In particular this holds in either of the following settings.

- All positive singular values are simple. No fourth moments are needed in this case.
- $A,B$ are sign kernels and the fourth mixed moments of columns, averaged over rows, coincide. The fourth moments in the reverse direction are unnecessary.

For the half-regular binary tables of the [main result](paper.tex), center to signs as in [the original proof](inequality.tex). Equality of joint counts through order four on the indicated side supplies the mixed moments, including repeated columns. Balanced gains obey $\alpha\le8\Delta(X)$ and $b\ge2\Delta(Y)$. Replacing $b$ by a constant multiple of the smaller argument in (1) is permissible after adjusting constants. For example $t^2\log^{3}(e/t)$ increases on $(0,1/2]$ and is bounded above and below by positive absolute constants on $[1/2,1]$. Simple positive spectrum of both ordinary count matrices also suffices because centering removes just the constant direction on half-regular inputs.

This proves a strictly stronger asymptotic bound than the two-Gram estimate when its additional hypothesis applies. The construction below attains (1) in the real simple-spectrum setting and, after a lift, even for half-regular binary tables with simple positive spectra. Achieving this with extra matching moments is a further question beyond this note.

## Why the backward kernel exists

On the common column space $S$ there is a unique isometry $U$ satisfying $B=UA$ since $A^*A=B^*B$ and the two column spaces coincide. Extend by the identity on $S^\perp$. The other Gram gives $UAA^*=AA^*U$. Set $C_-=U^{-1}A$. Direct multiplication gives the required identity. With simple spectrum $U^2=I$, so $C_-=B$.

If the fourth moments agree, expanding $\|Bh\|_4^4=\|Ah\|_4^4$ gives $\|Uz\|_4=\|z\|_4$ for $z\in S$. The same holds for every integer power of $U$ on $S$. Each column of $A$ has second and fourth moment one in the sign case. Every transformed column retains these two moments, so its squared value has variance zero and equals one everywhere. Thus all kernels $U^j A$ are signs, including $C_-$. For general bounded real kernels the two norms alone do not imply this sign conclusion.

## A reduction to the resolvent

Put $M=AA^*/\alpha$. Since $A^*$ maps $L^\infty$ to $L^1$ at cost $\alpha$ and $A$ maps $L^1$ to $L^\infty$ at cost one, $\|M\|_{\infty\to\infty}\le1$. In particular $M$ has spectrum in $[0,1]$ and $b\le\sqrt{\alpha}$. The additional hypothesis implies
$$
                 \|M B\|_{\infty\to1}\le\alpha.
$$

For a bounded real-valued function $Q$ on $[0,1]$ with $Q(0)=1$ and a continuous extension of $R(z)=(1-Q(z))/z$, the identity $B=Q(M)B+R(M)MB$ gives
$$
 b \le \sqrt\alpha\max_{0\le z\le1}\sqrt{z}\,|Q(z)|
      +\alpha\|R(M)\|_{\infty\to\infty}. \tag{2}
$$
Indeed the first operator's $2\to2$ norm is bounded as displayed since $BB^*=\alpha M$, while $R(M)$ is self-adjoint and has the same $1\to1$ and $\infty\to\infty$ norms.

We prove the following estimate for integer $m\ge1$. Write $Z=(I+mM)^{-1}$. For any polynomial $P(w)$ of degree at most $C_0 m$ and absolute coefficient sum at most $e^{C_0m}$,
$$
               \|P(Z)\|_{\infty\to\infty}
                \le e^{C m}\alpha^{-1/5}. \tag{3}
$$
Only $C_0$ affects $C$. The uniformity in the underlying spaces is essential.

## Using the estimate

Let $T_j(\cos\theta)=\cos(j\theta)$ be the usual real Chebyshev polynomial. Put
$$
 H_m(x)=\frac{(-1)^m T_{2m+1}(\sqrt x)}
                     {(2m+1)\sqrt x},\qquad
 w=(1+mz)^{-1},\qquad Q(z)= w H_m(1-w).
$$
$H_m$ is a polynomial of degree $m$, with constant term one from the derivative of $T_{2m+1}$ at zero. The recurrence $T_{j+1}=2xT_j-T_{j-1}$ bounds the absolute coefficient sum of $T_j$ by $3^j$. Substitution of $1-w$ adds at most a factor $2^m$ in $H_m$. Moreover
$$
          \sqrt z |Q(z)|\le \frac{\sqrt w}{(2m+1)\sqrt m}
                             \le m^{-3/2}.
$$
The equality $R(z)=m w(1-w H_m(1-w))/(1-w)$ expresses $R$ as a polynomial in $w$ of degree at most $m+1$ with coefficient sum at most $e^{C_0m}$ for an absolute constant $C_0$. The numerator vanishes at $w=1$, so division just takes finite partial sums of the coefficients. Thus (2) and (3) give
$$
                   b\le\sqrt{\alpha}\,m^{-3/2}
                               + e^{C m}\alpha^{4/5}.
$$
For sufficiently small $\alpha$ take $m=\lfloor\log(1/\alpha)/(10C)\rfloor$. Then $\alpha\gtrsim b^2\log^3(e/\alpha)$. When $\alpha\le b$ this implies (1). Otherwise $b^2\log^3(e/b)\lesssim b<\alpha$. Bounded $\log(1/\alpha)$ is handled by decreasing the constant. It remains to prove (3).

## The scale decomposition

Use the [real Grothendieck factorization](inequality.tex), with probability densities $r_0,c_0$ acting by multiplication and a contraction $W_0$,
$$
              A=K\alpha\,r_0^{1/2}W_0 c_0^{1/2},\qquad K<1.8 .
$$
We may work with $r=1+\min(r_0,\alpha^{-2})$ and $c=1+\min(c_0,\alpha^{-2})$, each of integral at most two. In fact
$$
    A=\alpha r^{1/2} W c^{1/2},\qquad \|W\|_{2\to2}\le K+2.
$$
For $W=r^{-1/2} A c^{-1/2}/\alpha$, the submatrix on unclipped rows and columns satisfies the original bound by contraction. Clipped rows against all columns and unclipped rows against clipped columns contribute at most one apiece because $\|A\|_{2\to2}\le1$ and each clipped inverse square root is at most $\alpha$.

Let $Y=A/\sqrt\alpha$, so $M=YY^*$. Split rows into integer bins $i\ge0$ where $e^i\le r< e^{i+1}$ and write $R_i$ for the integral of $r$ on bin $i$. Do likewise on columns with $j,c,C_j$. Discard empty bins. Put
$$
     a_i=i-\tfrac12\log R_i,\qquad h_j=-j-\log\alpha+\tfrac12\log C_j.
$$
A block of $Y$ satisfies
$$
  \|Y_{ij}\|_{2\to2}
       \lesssim \min\left\{\sqrt{\alpha e^{i+j}},
                    \frac{\sqrt{R_i C_j}}{\sqrt{\alpha e^{i+j}}}\right\}
       = (R_i C_j)^{1/4}\exp(-|a_i-h_j|/2). \tag{4}
$$
The first estimate uses the factorization, the second the Hilbert–Schmidt norm and the two bin masses.

Now regroup row bins by $k=\lfloor a_i\rfloor$ and column bins by $l=\lfloor h_j\rfloor$. Let $U_k=\sum_{i:\lfloor a_i\rfloor=k}R_i$, $V_l=\sum_{j:\lfloor h_j\rfloor=l}C_j$. Within a given $k$,
$$
          e^{2(i-k-1)}<R_i\le e^{2(i-k)},
$$
so geometric summation from the largest such $i$ gives $\sum_i R_i^{1/4}\lesssim U_k^{1/4}$ on that group. Likewise $C_j$ lies between $\alpha^2 e^{2(l+j)}$ and $\alpha^2 e^{2(l+j+1)}$, giving the same conclusion on each column group. The triangle inequality in (4) therefore yields, now indexing by groups,
$$
             \|Y_{kl}\|_{2\to2}
                   \le C_1(U_k V_l)^{1/4} e^{-|k-l|/2}. \tag{5}
$$

## A change of weights at low resolvent cost

Let $\eta>0$ be a sufficiently small absolute constant. At every integer $k$ put a closed interval of radius
$$
          t_k=10\max\{0,\log(m(U_k+V_k)/\eta)\}
$$
about $k$, using radius zero when the mass vanishes. Let $E$ be the union of these intervals. Its length is at most $80m/\eta$, by $\log_+(x)\le x$ and the mass bounds. Set
$$
     \phi(t)=\int_0^t \mathbf1_{u\notin E}\,du,\qquad
     s=2/5,\qquad d_k=e^{s\phi(k)},\quad e_l=e^{s\phi(l)}.
$$
Let $d,e$ denote these multiplication operators on rows and columns respectively. The function $\phi$ is increasing in the weak sense, is $1$-Lipschitz and satisfies $|\phi(t)-t|\le80m/\eta$. We claim
$$
        \|dYe^{-1}-Y\|_{2\to2},\
        \|eY^*d^{-1}-Y^*\|_{2\to2}\le\frac1{2\sqrt m}. \tag{6}
$$
In fact when $\phi(k)\ne\phi(l)$ one has $|k-l|\ge\max(t_k,t_l)$, so
$$
          (U_kV_l)^{1/4}\le(\eta/m)^{1/2} e^{|k-l|/20}.
$$
The multipliers $d_k/e_l-1$ and $e_l/d_k-1$ each have absolute value at most $2 e^{2|k-l|/5}$. Thus (5) bounds each block difference by $2C_1\sqrt{\eta/m}\,e^{-|k-l|/20}$, including the case of zero difference. The same bound summed over offsets controls the full operator norm, since blocks on a single offset have disjoint inputs and outputs. Choose $\eta$ small enough to obtain (6).

The block matrix
$$
             \begin{pmatrix}I&\sqrt m Y\\-\sqrt mY^*&I\end{pmatrix}
$$
is identity plus skew-adjoint, so its inverse has norm at most one. Conjugating the matrix by $\operatorname{diag}(d,e)$ changes it by an operator of norm at most $1/2$ by (6). The new inverse therefore has norm at most two. Its upper left block is $d Z d^{-1}$ by elimination. We conclude
$$
                     \|d Z d^{-1}\|_{2\to2}\le 2. \tag{7}
$$

## Converting the bound to the desired operator norm

The two endpoint estimates we need are
$$
 \|d\|_{\infty\to2}\le e^{C m},\qquad
 \|M d^{-1}\|_{2\to\infty}\le e^{C m}\alpha^{-1/5}. \tag{8}
$$
On row bin $i$, up to factors $e^{\pm C m}$ the weight $d$ is $e^{s a_i}=e^{s i} R_i^{-s/2}$. The first bound follows by integrating the square and using
$$
                \sum_{i\ge0} e^{(2s-1)i}R_i^{1-s}\lesssim 1
$$
since $R_i\le2$. Also $\sup \sqrt r/d\le e^{C m}\alpha^{-1/5}$ since $r\le 2\alpha^{-2}$ and $1/2-s=1/10$. Now $M=A c^{1/2} W^* r^{1/2}$. The operator $A c^{1/2}$ maps $L^2$ to $L^\infty$ at cost at most $\sqrt2$ by the kernel bound, proving the second estimate.

For $P$ as in (3), put $G(w)=m w (P(w)-P(1))/(1-w)$. The same finite-division argument as before gives degree $O(m)$ and absolute coefficient sum $e^{O(m)}$. By construction
$$
               P(Z)=P(1) I + M G(Z).
$$
Equation (7) shows $\|d G(Z)d^{-1}\|_{2\to2}\le e^{O(m)}$. Sandwiching this operator between $M d^{-1}$ and $d$ in (8) proves (3), completing the proof.

The backward-kernel observation and the reduction to suppressing the spectrum of $M$ were proposed by the research lead. The rational filter and change of weights above avoid estimating the number of large singular values. The [fourth singular moment estimate](stability.tex) itself follows directly by writing $M=LH$, $L=A c_0^{1/2}W_0^* K$, $H=r_0^{1/2}$. Then $\operatorname{tr}(M^2)=\operatorname{tr}((HL)^2)\le\|HL\|_{\rm HS}^2\le K^2$ since the kernel of $r_0^{1/2} A c_0^{1/2}$ has squared integral at most one.

## Matching kernels, even with simple positive spectrum

For real kernels the exponent three is sharp. We construct a pair with both Gram identities, the backward kernel condition, $b\to0$ and $\alpha\lesssim b^2\log^3(e/b)$. A small perturbation gives simple positive singular values. The example here does not require fourth moments.

Fix $d\ge5$. Take rational $u,v>0$ with $u^2+v^2=1$, $u^2\asymp1/d$ and $v^d\gtrsim1$. For instance, take $k=\lceil2\sqrt d\rceil$, $u=2k/(k^2+1)$ and $v=(k^2-1)/(k^2+1)$. Since $v=1-2/(k^2+1)$, Bernoulli's inequality gives $v^d\ge1/2$.

Let $R_i$ be the ordinary real $d\times d$ identity matrix with the block on coordinates $i,i+1$ replaced by
$$
                         \begin{pmatrix}u&v\\-v&u\end{pmatrix}.
$$
Set $H=R_1R_2\cdots R_{d-1}$ and let $K$ be lower bidiagonal. Its diagonal entries are zero at both endpoints and $-v$ otherwise. Its subdiagonal entries $K_{i+1,i}$ are $u$ at $i=1,d-1$ and one elsewhere. Use the following ordinary $2d\times2d$ matrices:
$$
    A_0=\begin{pmatrix}H K&0\\0&K H\end{pmatrix},\qquad
    B_0=\begin{pmatrix}0&H K H\\K&0\end{pmatrix}.
$$
Both have operator norm at most two. Multiplication on the left by $\operatorname{diag}(H^\top,I)$ and on the right by $\operatorname{diag}(I,H^\top)$ takes them to $\operatorname{diag}(K,K)$ and $\left(\begin{smallmatrix}0&K\\K&0\end{smallmatrix}\right)$. In particular the two Grams coincide and both $A_0B_0^\top=B_0A_0^\top$ and $A_0^\top B_0=B_0^\top A_0$ hold. Thus $A_0 A_0^\top B_0=A_0 B_0^\top A_0$. The entry bounds will be imposed by scaling.

Here is the support calculation. Put $u_0=u_d=1$ and $u_i=u$ for $1\le i\le d-1$. Direct multiplication gives
$$
 H_{ij}=\begin{cases}
   u_{i-1}u_j v^{j-i}, &j\ge i,\\
   -v, &j=i-1,\\
   0, &j<i-1 .
 \end{cases}
$$
For $2\le i\le d-1$ and $j\ge i$, the entries
$$
         (KH)_{ij}=K_{i,i-1}H_{i-1,j}-vH_{i,j}
$$
vanish because $K_{i,i-1}u_{i-2}=u_{i-1}$. Its first row is zero. Hence $KH$ is supported on $0\le i-j\le2$, and so is $HK$ by transposing and reversing both axes, an operation fixing each of $H,K$. The matrix $HKH$ is supported on $i-j\le3$, and the first row of $HK$ is $vu^2$ times the first coordinate row. Consequently
$$
                     (HKH)_{1d}=u^2v^d\gtrsim1/d. \tag{9}
$$

Return to probability spaces. On each of the two copies of index $i$ on the left and $j$ on the right use respective masses
$$
 p_i=\frac{4^{d-i}}{2S_d},\qquad q_j=\frac{4^{j-1}}{2S_d},
 \qquad S_d=\frac{4^d-1}{3},\qquad w=\frac{2^{d-1}}{2S_d}.
$$
Thus $\sqrt{p_i q_j}=w\,2^{j-i}$ and $w\asymp2^{-d}$. Let $A,B$ have ordinary coefficient matrices $\lambda A_0,\lambda B_0$ in the orthonormal bases of normalized atom indicators, with $\lambda=w/32$. Their kernel entries are the matrix coefficients divided by $\sqrt{p_iq_j}$. By the lower bandwidth three and the upper bound two on the original matrix entries, all kernel entries have magnitude at most $1/2$. All the preceding operator identities persist.

There are at most $6d$ nonzero entries of $A_0$, each with $\sqrt{p_i q_j}\le w$, so $D(A)\le12d\,\lambda w$. For $D(B)$ test on the two individual atoms in (9). Such tests lie in the convex hull of signs, and $\sqrt{p_1 q_d}\ge3/8$, giving $D(B)\gtrsim w/d$. Also $D(B)\le2\lambda$. Here $\log(e/b)\asymp d$ and consequently $\alpha\lesssim b^2\log^3(e/b)$. Applying (1) also shows $b\asymp w/d$.

For simple positive spectrum, take $A'=A+\epsilon B$, $B'=B+\epsilon A$ with rational $0<\epsilon<w^2$ avoiding a finite set. Both Gram and mixed identities are preserved. In the transformed bases above, a common orthogonal sum and difference on the two copies gives $A'$ diagonal blocks $\lambda(1+\epsilon)K$ and $\lambda(1-\epsilon)K$. Removing the zero first row and zero last column of $K$ gives an invertible upper bidiagonal matrix with no zero on its two diagonals. Its squared singular values are simple since its column Gram is symmetric tridiagonal with nonzero off-diagonals. The eigenvector equations determine every coordinate from the first one. The two scaled copies therefore have simple positive singular values jointly after excluding finitely many values of $\epsilon$. Both entry bounds and orders persist since the changes in either sign objective are at most $2\epsilon\lambda$. Replicating rational masses to uniform spaces adds no positive singular values. If an exact sufficiently small rational target $b$ is required, choose the largest $d$ with $D(B')\ge b$. Since $D(B')\asymp2^{-d}/d$ and the next member is below $b$, the ratio $b/D(B')$ is bounded below by an absolute constant. Both kernels can be multiplied by that ratio without changing the order. The ratio is rational since the masses and entries are rational.

## Binary examples with simple positive singular values

The [original sign lift](lift.tex) suffices for the backward identity alone, since $L=A'+B'$ and $R=A'-B'$ satisfy
$$
                  L R^*=R L^*=L^*R=R^*L=0
$$
separately. Here is a variant that preserves simplicity of the positive spectrum too. It is only a construction for the simple-spectrum case. It does not require matching fourth moments.

The positive singular values of $L,R$ taken together are distinct. Indeed the same basis change and orthogonal sum and difference as above give the positive singular values of $2\lambda(1+\epsilon)K$ and $2\lambda(1-\epsilon)K$, respectively. Each of the matrices $L,R$ has entry magnitudes at most $3/4$, since $A,B$ have disjoint support, entries at most $1/2$ in magnitude, and $\epsilon<1/2$. We first explain how to remove coincidences in the small singular values introduced by lifting.

### Optional preparation for an exact target

To attain every sufficiently small positive rational binary gain exactly, the following modification of $A',B'$ may be made before taking $L,R$. The same labels for the matrices and masses will then refer to their modified versions. This part uses the finite nonzero-response idea of the [companion construction](higher-ratio.md).

The first row of the second copy and the last column of the first copy are common zeros. There are no other zero rows or columns in either perturbed table. Indeed $K$ has left kernel spanned by the first coordinate and right kernel by the last. Neither $H e_1$ nor $H^\top e_d$ is a coordinate vector up to sign. Also the two scaled summands of each perturbed table occupy disjoint blocks. Delete the common zeros. Choose row factors $r_i'$ and column factors $c_j'$ independently in the rational interval $(1,1+w^2)$. Change the retained masses to
$
        p_i'=p_i(r_i')^2/S,\qquad q_j'=q_j(c_j')^2/T ,
$
where $S,T$ are the respective normalizing sums. Divide each retained entry by $r_i' c_j'$. The resulting coefficient matrices in normalized indicator bases are exactly the earlier ones with the empty row and column removed and scaled by $1/\sqrt{ST}$. Thus the mixed identities, both Grams and simplicity persist. The sums $S,T$ are between positive absolute constants. The sign objectives are their earlier values divided by $ST$, up to $O(w^2)$ perturbations from multiplying the integrand of the bilinear form by $r_i'c_j'$. Both orders persist.

Choose the rational factors so that the action of either kernel on every column sign vector is nonzero in every row, and similarly for the adjoints. Each forbidden equality is a proper linear hyperplane in one family of factors after multiplying out denominators, since there is no empty row or column. A finite union of these hyperplanes cannot contain all rational points in the open box. For a prescribed small rational binary target $b_*$, choose $d$ as in the preceding real argument with target $2b_*$ after these changes and scale both modified kernels down by the same rational constant so the second sign objective is exactly $2b_*$. The nonzero-response property persists.

### An adjustable distribution over fixed-size slices

Fix an even $h\ge8$. There is a rational symmetric $h\times h$ matrix $D$ with zero diagonal and zero row sums whose eigenvalues on the orthogonal complement of constants are all simple and nonzero. Group positions into $h/2$ pairs. On the pair indices use the weighted path Laplacian $G$ with successive edge weights $2,4,8,\ldots$. Its off-diagonal entries at adjacent indices are minus the edge weights, its diagonal entries are the sums of incident weights, and other entries are zero. Put $D_{ab}=G_{ii}$ between the two members of pair $i$. Between distinct pairs $i,j$ put $G_{ij}/2$ on each of the four entries. On the pair-constant space this acts by $G$ and on pair differences it has eigenvalues $-G_{ii}$, distinct and negative. $G$ has kernel the constants and all remaining eigenvalues positive and simple, by its sum-of-squares form and the tridiagonal recurrence.

Take the uniform law on words $z\in\{\pm1\}^h$ with a specified number of plus signs between two and $h-2$. Let $\rho_2,\rho_4$ denote the uniform expectations of products at two and four distinct coordinates. For a sufficiently small rational parameter $\tau$ multiply the uniform probabilities by
$$
                   1+\tau\sum_{a<b}D_{ab} z_a z_b .
$$
This retains total mass and all single-coordinate means. Indeed the sum of $D_{ab}$ over pairs containing any specified coordinate is zero, as is the sum over pairs disjoint from it. For two distinct coordinates $i,j$ the coefficient sums over pairs equal to, meeting in one coordinate, or disjoint from $\{i,j\}$ are $D_{ij},-2D_{ij},D_{ij}$. Therefore the change in the second moment matrix is
$$
                \tau\,(1-2\rho_2+\rho_4)D.
$$
The multiplier of $\tau D$ is positive since it equals $\mathbb E(1-z_1 z_2)(1-z_3 z_4)$ under the uniform law. The uniform second moment on the zero-sum space is $h(1-l^2)/(h-1)$ times identity when the word mean is $l$. These are ordinary finite-dimensional matrix coefficients before normalizing the column measure.

### Two independent fine fields and a mask

Fix a small positive rational $\delta\le w^2$. Take $h$ even and sufficiently large, clearing denominators so the counts $h(1+L_{ij})/2$ and $h(1+R_{ij})/2$ are integral. Here the indices denote all the coarse row and column atoms, including the copy labels. Given coarse row $i$, draw independently for each coarse column $j$ a word of length $h$ and mean $L_{ij}$ according to the preceding slice law. Denote the family of words by $f$. Draw another independent family $g$ using $R_{ij}$. Separately draw a mask $m\in\{0,1\}^h$ by converting a mean-zero sign slice to zeros and ones. Its perturbation parameter will be chosen last. These draws define the fine row population, with each outcome retained in its prescribed rational proportion.

A fine column consists of its coarse type $j$ and three independent uniform indices $x,y,z\in[h]$. Set $F=f_j(x)$, $G'=g_j(y)$ and $P=m_z$, and use the signs
$$
                    U=P F+(1-P)G',\qquad V=P F-(1-P)G'.
$$
Averages over either fine axis at fixed coarse indices give the respective coarse means $A', B'$. In particular each individual row and each individual column of a given block has the stipulated mean.

To analyze $F$, first view it as a kernel on rows $(i,f)$ and columns $(j,x)$. The column space of functions decomposes into block constants and the zero-sum spaces within each $j$. These summands have mutually orthogonal images under $F$. This follows from the coordinate means and conditional independence across blocks. On block constants the map is $L$. On the $j$th zero-sum summand the squared singular values are the eigenvalues of
$$
       \frac{q_j}{h}\sum_i p_i\,\mathbb E[f_j f_j^\top\mid i]
$$
restricted to the zero-sum space. With uniform word laws the resulting number is $q_j\sum_i p_i(1-L_{ij}^2)/(h-1)$ in every direction. Perturbing the distribution at just one fixed $i$ per $j$ changes these numbers by nonzero, pairwise distinct multiples of that block's parameter, by the slice construction. The same statement holds independently for $G'$.

Take $h$ large enough that all these unperturbed residual singular values are below $\delta/2$. Choose sufficiently small rational nonzero perturbations, one block at a time, retaining positive singular values below $\delta$. At each step exclude the finitely many parameters that cause coincidences with already chosen values or any positive coarse singular value. Thus $F,G'$ together have all their positive singular values distinct, and $\|F-L\|,\|G'-R\|\le\delta$ for the $2\to2$ norms of the within-block residuals.

As a kernel on masks and uniform indices, $P$ has constant singular value $1/2$ on constants, and residual squared singular values
$$
                      \frac1{4(h-1)}+\tau\gamma_i
$$
for distinct nonzero constants $\gamma_i$, by the same slice argument. The mask $1-P$ has exactly the same singular values. Choose $h$ large and then $\tau$ small and rational so that the residual singular values lie strictly between zero and $\delta$.

### Spectrum and value

The mixed products of $PF$ with $(1-P)G'$ vanish separately on either side. For the row Gram, conditional on two fine rows the cross term factors into a mask average times the corresponding entry of $LR^*$. The independent $x,y$ give this factorization. For the column Gram, the cross term factors over the independent row mask and fine word families given $i$, and vanishes by $L^*R=0$. Thus $U,V$ have both Grams and both mixed identities. The images of the two summands and the images of their adjoints are orthogonal, so the positive singular values are the union of those of the two summands.

Each summand has the tensor product spectrum of the mask and the corresponding field. The unused coordinates add only zero directions, since averaging over them is the adjoint of an isometric embedding even for a conditional probability law. Let $s_j$ range over the distinct positive singular values of the two fields taken together. We need all numbers $s_j^2/4$ and $s_j^2(1/(4(h-1))+\tau\gamma_i)$ distinct. Two expressions involving $\tau$ have distinct constant terms when $j$ differs and distinct slopes for the same $j$ but different $i$. A constant and a nonconstant expression can meet at most once. Excluding these finitely many parameters gives the desired simplicity. The largest singular value is at most $1/2$, since the field kernels are bounded by one.

By the tensor product decomposition,
$$
 \|PF-\tfrac12 L\|\le\|P-\tfrac12\|\|F\|
                  +\tfrac12\|F-L\|\le3\delta/2,
$$
and analogously for the other term. All the kernels are understood on the enlarged spaces, extending coarse functions constantly over the fine variables. Hence $D(U),D(V)$ differ from $D(A'),D(B')$ by at most $3\delta$ respectively, which preserves the sharp orders. The coarse values on the enlarged spaces agree with their original values by conditioning sign tests to the unit boxes.

If the optional preparation was used, choose $\delta$ even smaller. Let $\gamma>0$ be the smallest absolute response to an opposite sign vector, over all atoms of either axis and both coarse kernels. For fine sign functions $f,g$ let $f_0,g_0$ be their conditional means on the coarse types. For either coarse kernel $C$,
$
       D(C)-\langle f_0,Cg_0\rangle
            \ge\gamma\int(1-|f_0|)\ge
                      \tfrac\gamma2\|f-f_0\|_2^2 .
$
The first inequality follows by testing against each individual coarse column sign vector in a mixture with mean $g_0$ and bounding its rowwise loss from its best response. The second uses $1-|a|\ge(1-a^2)/2$. The column analogue holds as well. Hence the loss is at least $\gamma\|f-f_0\|_2\|g-g_0\|_2/2$. Every fine residual has zero margins within blocks. Its contribution is at most $3\delta\|f-f_0\|_2\|g-g_0\|_2$. Taking $3\delta<\gamma/2$ proves that both sign objectives are preserved exactly, since tests constant within types achieve the coarse optima.

Replicate rational masses to uniform populations. Double each axis by independent orientations $\sigma,\tau'\in\{\pm1\}$ and use the binary tables $(1+\sigma\tau' U)/2$ and $(1+\sigma\tau' V)/2$. Each is half-regular. The only new positive singular value is the constant one of size $1/2$, while the others are halved and at most $1/4$. Both Grams still agree. As in the [orientation argument](lift.tex), the balanced gains are $D(U)/2,D(V)/2$ exactly. This proves sharpness of the logarithmic exponent three for half-regular binary tables with simple positive spectra, even for any prescribed sufficiently small rational gain on the second input.

## Finite checks

These use the root project lock (SHA-256 prefix fbc425c3b208), CPython 3.12.16 and the exact standalone program below. There are no observations, splits, fitting, seeds or external numerical libraries. All checks use integer or rational arithmetic. Floating point is used only to print rounded display values. The working files in this note suffice.

For $d=5,\ldots,24$ the checks cover both mixed products, both Grams, the backward identity, the support calculations and the corner value. They also verify entry bounds before and after taking $\epsilon=w^2/2$. For the latter choice coprimality of the two nonzero squared block spectra is checked in the form of a polynomial gcd modulo 1000003. The prime test and the inverses of all denominators are included. The polynomials are monic, so a nontrivial common divisor over the rationals would force the resultant to vanish modulo that prime. For $d\le8$ direct enumeration over all $2^{2d-1}$ row signs up to reversal, followed by explicit column maximization, also verifies the analytic bounds before and after perturbation. In the unperturbed case $(d\alpha/w,db/w)$ rounded to seven places runs from $(0.0162412,0.0278241)$ at $d=5$ to $(0.0064098,0.0180104)$ at $d=8$. The last loop checks the rational filter at 160 degree–argument combinations. These finite checks support the identities and are not a substitute for the bounds uniform in dimension.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache uv run --offline --locked python -W error -B - <<'PY'
from fractions import Fraction as Q
from math import isqrt, lcm, comb

def tr(A):
    return tuple(zip(*A))
def mat(n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(n))
def mul(A, B):
    C = tr(B)
    def dot(x, y):
        return sum(a*b for a,b in zip(x,y) if a and b)
    return mat(len(A), lambda i,j: dot(A[i], C[j]))
def mixed(A, B, t):
    return mat(len(A), lambda i,j: A[i][j] + t*B[i][j])
def check(A, B):
    assert mul(A,tr(A)) == mul(B,tr(B))
    assert mul(tr(A),A) == mul(tr(B),B)
    assert mul(A,tr(B)) == mul(B,tr(A))
    assert mul(tr(A),B) == mul(tr(B),A)
    assert mul(mul(A,tr(B)),A) == mul(mul(A,tr(A)),B)

def value(A):
    D = lcm(*(Q(x).denominator for row in A for x in row))
    R = [[int(D*x) for x in row] for row in A]
    v = [sum(col) for col in zip(*R)]
    best = sum(map(abs,v))
    s = [1]*len(R)
    for a in range(1,1 << (len(R)-1)):
        i = (a & -a).bit_length()-1
        s[i] *= -1
        v = [x+2*s[i]*z for x,z in zip(v,R[i])]
        best = max(best,sum(map(abs,v)))
    return Q(best,D)

# Coprimality of the two scaled block characteristic polynomials
# modulo a fixed prime verifies simplicity for each chosen perturbation.
p = 1000003
assert all(p % i for i in range(2,isqrt(p)+1))
def trim(poly):
    while poly and not poly[-1]:
        poly.pop()
    return poly
def reduce_q(x):
    return Q(x).numerator * pow(Q(x).denominator,-1,p) % p
def cp(G,t):
    f,g = [],[1]
    for i in range(len(G)):
        a = reduce_q(t*t*G[i][i])
        b = reduce_q(t**4*G[i][i-1]**2) if i else 0
        h = [(x-a*y-b*z)%p for x,y,z in zip([0]+g,g+[0],f+[0]*3)]
        f,g = g,h
    return g
def gcd(f,g):
    while g:
        while len(f) >= len(g):
            q = f[-1]*pow(g[-1],-1,p)%p
            for i,x in enumerate(reversed(g)):
                f[-1-i] = (f[-1-i]-q*x)%p
            trim(f)
        f,g = g,f
    return f

for d in range(5,25):
    k = isqrt(4*d-1)+1
    u,v = Q(2*k,k*k+1), Q(k*k-1,k*k+1)
    assert u*u+v*v == 1 and v**d >= Q(1,2)
    H = mat(d,lambda i,j: int(i==j))
    for a in range(d-1):
        def rot(i,j):
            if i==j:
                return u if i in (a,a+1) else 1
            return v if (i,j)==(a,a+1) else -v if (j,i)==(a,a+1) else 0
        H = mul(H,mat(d,rot))
    def kernel(i,j):
        if i==j:
            return -v if 0<i<d-1 else 0
        return (u if j in (0,d-2) else 1) if i==j+1 else 0
    K = mat(d,kernel)
    HK,KH = mul(H,K),mul(K,H)
    for G in (HK,KH):
        assert all(0 <= i-j <= 2 for i,row in enumerate(G)
                   for j,x in enumerate(row) if x)
    HKH = mul(HK,H)
    assert HKH[0][-1] == u*u*v**d
    A = mat(2*d,lambda i,j: (HK if i<d else KH)[i%d][j%d]
            if i//d==j//d else 0)
    B = mat(2*d,lambda i,j: (HKH if i<d else K)[i%d][j%d]
            if i//d!=j//d else 0)
    check(A,B)
    w = Q(2**(d-1),2*((4**d-1)//3))
    t = w*w/2
    G = tuple(row[:-1] for row in mul(tr(K),K)[:-1])
    assert len(gcd(cp(G,1+t),cp(G,1-t))) == 1
    for X,Y in ((A,B),(mixed(A,B,t),mixed(B,A,t))):
        if d<=8:
            check(X,Y)
        def weight(i,j):
            return w*Q(2)**(j%d-i%d)
        for C in (X,Y):
            assert max(abs(x)*w/32/weight(i,j) for i,row in enumerate(C)
                       for j,x in enumerate(row) if x) <= 1
        if d<=8:
            def scale(C):
                return mat(2*d,lambda i,j: C[i][j]*weight(i,j)*w/32)
            av,bv = map(value,(scale(X),scale(Y)))
            assert av <= (12*d+2)*w*w/32
            assert bv >= w/32*Q(3,8)*u*u*v**d
            print(d, X==A, round(float(av*d/w),7), round(float(bv*d/w),7))

for m in range(1,41):
    for x in (Q(1,1000),Q(1,7),Q(1,2),Q(1)):
        w = 1/(1+m*x)
        a,b = 1,4*(1-w)-3
        for _ in range(1,m):
            a,b = b,(4*(1-w)-2)*b-a
        q = w*(-1)**m*b/(2*m+1)
        r = m*w*(1-q)/(1-w)
        assert x*q*q <= Q(1,m**3) and x*r == 1-q
print('ok')
PY
~~~

### Independent slice and spectral checks

With the same environment use $h=8$ and two equally likely atoms on each coarse axis. Take $L$ identically $1/2$ and $R_{ij}=(-1)^{i+j}/4$. The two coarse fields are orthogonal on both axes. Perturb the first row in each of the two blocks of each field. In order of the blocks of $L$, then $R$, then the mask, use parameters $(11,13,17,19,23)/5000$. Simply choosing different parameters is insufficient. For example the pair-difference eigenvalues $-6,-12$ of $D$ collide after scaling by $2,1$ respectively. The construction explicitly excludes finitely many choices at each step.

The program below enumerates all words on the relevant slices and checks probabilities, means and every covariance displacement exactly. It also verifies that all 240 predicted positive squared singular values of the lifted $\pm1$ kernels are distinct, using a prime where the four-dimensional path polynomial splits. Indeed the polynomial with the proposed squared values as roots is symmetric in the path roots. It is monic with rational coefficients with denominators coprime to the chosen prime. Distinct nonzero reductions imply its discriminant and constant term are nonzero over the rationals. The computation checks the formula on this example without materializing its replicated table. The preceding proof verifies why this formula describes the spectrum.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache uv run --offline --locked python -W error -B - <<'PY'
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt
h=8
r=h//2
edges=[0,2,4,8,0]
def G(i,j):
    if i==j:
        return edges[i]+edges[i+1]
    return -edges[max(i,j)] if abs(i-j)==1 else 0
def D(i,j):
    if i==j:
        return 0
    a,b=i//2,j//2
    return G(a,a) if a==b else G(a,b)//2
assert all(sum(D(i,j) for i in range(h))==0 for j in range(h))
def slice_check(count,t):
    words=[tuple(1 if k in S else -1 for k in range(h))
           for S in combinations(range(h),count)]
    factors=[1+t*sum(D(i,j)*z[i]*z[j] for i,j in combinations(range(h),2))
             for z in words]
    n=len(words)
    assert min(factors)>0 and sum(factors)==n
    gamma=Q(sum((1-z[0]*z[1])*(1-z[2]*z[3]) for z in words),n)
    mean=Q(2*count,h)-1
    assert gamma>0
    for i in range(h):
        assert sum(w*z[i] for z,w in zip(words,factors))==n*mean
        for j in range(h):
            b=sum((w-1)*z[i]*z[j] for z,w in zip(words,factors))
            assert b==n*t*gamma*D(i,j)
    return gamma

prime=100003
assert all(prime%i for i in range(2,isqrt(prime)+1))
roots=[27779,75048,97207]
for x in roots:
    a,b=0,1
    for i in range(r):
        a,b=b,((x-G(i,i))*b-edges[i]**2*a)%prime
    assert b==0
u=roots+[-G(i,i) for i in range(r)]
def mod(x):
    return x.numerator*pow(x.denominator,-1,prime)%prime
fields=[Q(1,4),Q(1,16)]
for j,count in enumerate((6,6,5,3),1):
    t=Q([11,13,17,19][j-1],5000)
    gamma=slice_check(count,t)
    mean=Q(2*count,h)-1
    fields.extend((1-mean**2)/(2*(h-1))+t*gamma*z/(4*h) for z in u)
t=Q(23,5000)
gamma=slice_check(4,t)
mask=[Q(1,4)]+[Q(1,4*(h-1))+t*gamma*z/(4*h) for z in u]
residues={mod(x*y) for x in fields for y in mask}
assert len(residues)==240 and 0 not in residues
print(len(residues), 'distinct nonzero residues')
PY
~~~
