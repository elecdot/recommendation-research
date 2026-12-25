# Keeping the dependence on the order of observation

25 December 2026 · Mathematical construction · [Fixed-order layers](layers.tex) · [Binary realization and exact optimization](binary.tex) · [Earlier construction and checks](../intersections/higher-ratio.md)

## Result and scope

**Theorem.** There are absolute constants $c,C>0$ such that for every integer $t\ge2$ and every rational $0<b\le c/t^2$ there are square binary tables $X,Y$ on the same two sets, every margin one half, satisfying

$$
 \Delta(Y)=b,\qquad
 \Delta(X)\le C t^2 b^2 \log^3\!\left(\frac{e}{t^2 b}\right).
 \tag{1}
$$

Every joint histogram of at most $t$ named rows on columns is identical in the two tables, and the same holds with the axes reversed. Here $\Delta$ maximizes the probability-normalized bilinear form over balanced signs on each axis as in [the split study](../intersections/paper.tex). In particular along any sequence with $t^2 b\to0$ one may have $\Delta(X)/\Delta(Y)\to0$. The construction does not assert a common optimal split or an efficient table size.

The order $t$ is allowed to vary. All estimates below use absolute constants unless a dependence is explicitly stated. We replace the interpolation of all monomials in [the fixed-order construction](layers.tex) by a weighted estimate for derivatives on one coordinate. Two quantities control the losses at a step. One is the remaining distance to the boundary of the unit ball in $\ell_1$. The other is the size of the coordinates on the already treated side of the moving index, with a geometric discount for distance. The weight on this second quantity saves a factor of $t$ on each side in (1).

## Rational finite representations

For each $p=1,2$ there are rational $s\in[-1,1]$ and rational signed weights $c_{p,s}$ with

$$
 P^{(p)}(0)=\sum_s c_{p,s}P(s),\qquad
 \sum_s |c_{p,s}|(1+t|s|)\le C t^p
 \tag{2}
$$

for every real polynomial $P$ of degree at most $t$.

To prove this, put $m=\lfloor t/2\rfloor$. Interpolate polynomials in $u$ of degree at most $m$ to $u=0$ from the $m+1$ images of $\cos(j\pi/m)$, $0\le j\le m$, under the increasing affine map from $[-1,1]$ onto $[1/t^2,1]$. The Lagrange weights at zero alternate in sign by the product formula. Their absolute sum is consequently the absolute extrapolated value of the corresponding Chebyshev polynomial, which is

$$
 \left|T_m\!\left(-\frac{t^2+1}{t^2-1}\right)\right|
 =\cosh\!\left(m\log\frac{t+1}{t-1}\right)\le\cosh 2 .
$$

Here $T_m(\cos\theta)=\cos(m\theta)$, with the hyperbolic formula following from the same polynomial recurrence, and $m\log((t+1)/(t-1))\le2m/(t-1)\le2$. By continuity take nearby distinct nodes of the form $u=s^2$, $s\in[1/t,1]$ rational, with absolute sum of interpolation weights at most five. One may keep both endpoints. Apply these formulas to

$$
 \frac{P(s)-P(-s)}{2s},\qquad
 \frac{P(s)+P(-s)-2P(0)}{s^2}.
$$

Both are polynomials in $u$ of degree at most $m$. Their values at zero are $P'(0),P''(0)$, respectively. The factor $(1+ts)/s$ is at most $2t$, and $(1+ts)/s^2$ is at most $2t^2$. This proves (2), including the contribution at zero in the second formula.

We shall also integrate polynomials of degree at most $t$ on $[0,1]$ against $dq$ and $(1-q)\,dq$ by exact finite positive rational formulas. For completeness, start with a uniform midpoint rule with $N$ subintervals, weighting each node by its stated density divided by $N$. For each monomial of degree at most $t$ the error is $O_t(N^{-2})$, by Taylor expansion on each subinterval. Fix the $t+1$ midpoint nodes for $N_0=t+1$, and take $N$ to be a growing odd multiple of $N_0$ so these nodes stay present. Correct their weights by solving the fixed square Vandermonde system for the errors of degrees zero through $t$. Its rational corrections are $O_t(N^{-2})$, while the uncorrected weights there are at least $1/(2N_0 N)$. For large enough $N$ all weights are still positive. Their sum is exactly the integral of the density. We need no uniform bound on the number of nodes.

## Signed layers with a weighted mass bound

Fix $a=1/4$ and an integer $d\ge2$. Let $j_k=d+1-k$ for $0\le k\le d$. A layer $k$ consists of signed rational atoms $x\in\mathbb Q^d$ with

$$
 \|x\|_1<1,\qquad x_i=a^{j_k-i}u\quad(i<j_k),
 \qquad |u|\le 1/t,\qquad u=0\text{ for negative atoms}.
 \tag{3}
$$

For any finite vector $v$ define
$$
 Q(v)=\sum_{h\ge1}a^{h-1}|v_h|,\qquad F(v)=\max\{1,tQ(v)\}.
$$
Empty tails have $Q=0$. Write $F_k(x)=F((x_{j_k},\ldots,x_d))$. In particular $F_0(x)=1$. After normalizing absolute masses to a probability law, retaining the sign $\kappa$ and the layer number, we will have

$$
 \mathbb E[\kappa P(x)]=0\quad(\deg P\le t),\qquad
 M_k=\mathbb E[{\bf1}_{\text{layer } k} F_k(x)]
      \le C\min(k^2,d)a^{2k}\quad(1\le k\le d).
 \tag{4}
$$

Here the degree is total degree. We also require an absolute lower bound on the probability of the distinguished positive atom $x^0_i=a^{d+1-i}/t$.

Start a signed list $\nu$ with weights $1/2,1/2,-1$ at $x^0,-x^0,0$, respectively, at layer zero. Repeated atoms are retained separately, so $|\nu|$ sums the absolute masses before any cancellation. Write $r(x)=1-\|x\|_1$.

### Invariants before the next addition

At step $k=1,\ldots,d$ write $j=j_k$. For a previous atom set $z=x_j$ and $v=(x_{j+1},\ldots,x_d)$. The earlier heads in (3) ensure $|z|\le a/t$ and $x_i=a^{j-i}z$ for $i\le j$. Our induction invariants before adding this layer are

$$
 \int P(v)\,d\nu=0\quad(\deg P\le t),\qquad
 \int z P(v)\,d\nu=0\quad(\deg P\le t-1).
 \tag{5}
$$

Initially these follow from the three signed weights. Track the nonnegative quantity

$$
 E_j=\int z^2 r(x)^{-2}F(v)\,d|\nu| .
 \tag{6}
$$

Initially $E_d\le C a^2/t^2$ since the nonzero starting atoms have norm at most $a/((1-a)t)\le1/6$.

### Two corrections for one old atom

We need signed masses on the new tail $w=(z',v)$. For an old atom $x$ of weight $m$ and slack $r=r(x)$ we form two signed lists, denoting their respective weights by $b_w,h_w$. They represent

$$
 \begin{aligned}
 \sum_w b_w P(w)&=-m\big[P(z,v)-P(0,v)-z\partial_1P(0,v)\big]
                                             &&(\deg P\le t),\\
 \sum_w h_w P(w)&=-mz\big[P(z,v)-P(0,v)\big]
                                             &&(\deg P\le t-1).
 \end{aligned}
 \tag{7}
$$

At $j=1$ omit the second list. Summing (7) over the old atoms and using (5), the right sides become $-\int P(z,v)\,d\nu$ and $-\int zP(z,v)\,d\nu$. The crucial bounds per old atom are

$$
 \sum_w|b_w|F(w)\le C |m|z^2(t/r)^2 F(v),\qquad
 \sum_w|h_w|F(w)\le C |m|z^2(t/r) F(v).
 \tag{8}
$$

Indeed after extracting $-mz^2$, the two Taylor remainders in (7) are integrals of $\partial_1^2P(qz,v)$ and $\partial_1P(qz,v)$ against $(1-q)\,dq$ and $dq$ respectively. This is valid also for $z<0$, and the corrections can simply be zero when $z=0$. Use the positive quadratures above. At each quadrature point $q$ apply (2) to $s\mapsto P(qz+(r/2)s,v)$, multiplying the resulting weights by $(2/r)^p$. Thus all new points have first coordinate
$$
                  z'=qz+(r/2)s,\qquad |s|\le1 .
$$
At every such point,
$$
 F(w)\le 1+t|z|+tr|s|/2+a t Q(v)
                 \le C F(v)(1+t|s|).
$$
The weight estimate (2) proves (8). All nodes and weights are rational.

### Adding the layer and controlling all later costs

Put $\tau_k=(k^{-2}+d^{-1})/2$ and $\lambda=\tau_k r/t$. For each old atom separately, put its two lists on their union of points $w$ by using zeros where needed. At each such point make the following additions, omitting zero weights.

| Signed mass | New head parameter $u$ in (3) | New tail |
|---:|---:|---:|
| $\lvert h_w\rvert/\lambda$ | $\lambda\operatorname{sgn} h_w$ | $w$ |
| $b_w-\lvert h_w\rvert/\lambda$ | $0$ | $w$ |

For all additions $|u|\le1/t$ and only a positive atom may have a nonzero head. Every new point $x'$ has slack
$$
 r(x')\ge r-r/2-\frac{a}{1-a}\lambda\ge r/3,
 \tag{9}
$$
since the tail norm is at most $|z|+\|v\|_1+r/2$ and $\lambda\le r/t\le r/2$. This proves (3) inductively. Keeping distinct terms from different old atoms avoids mixing different values of $\lambda$.

The two contributions evaluated on $P(w)$ have combined weight $b_w$, and evaluated on $uP(w)$ have combined weight $h_w$. Consequently the new tail moments through order $t$ vanish. If $j>1$, the next coordinate on the old atoms is $az$ and on the new ones it is $au$. The second equation of (7) summed over old atoms therefore gives the other invariant in (5) at the next step. At $j=1$ the new tail is the full vector, which proves all the desired signed cancellations.

For $j>1$, compute $E_{j-1}$. Old atoms contribute at most $a^2 E_j$ since
$$
 F((z,v))=\max\{1,t|z|+a t Q(v)\}\le F(v)
$$
by $t|z|\le a$ and $2a\le1$. Among new atoms only the first row of the table can contribute. By (8) and (9), the portion generated by one old atom is bounded by

$$
 9a^2\lambda r^{-2}\sum_w |h_w|F(w)
       \le C a^2\tau_k |m| z^2 r^{-2}F(v).
$$

Thus $E_{j-1}\le a^2(1+C\tau_k)E_j$. The sum of all $\tau_k$ is at most two, so
$$
                        E_j\le C a^{2k}/t^2
 \tag{10}
$$
uniformly in both $t$ and $d$. The new absolute mass weighted by $F_k(x')$, per old atom, is at most
$$
 \sum_w\left(|b_w|+2|h_w|/\lambda\right)F(w)
         \le C\frac{t^2}{\tau_k}|m| z^2 r^{-2}F(v).
$$
After summation this is bounded by $C a^{2k}/\tau_k$ by (10). Since $1/\tau_k\le2\min(k^2,d)$, the absolute mass over all layers has an absolute upper bound. It is at least two from layer zero. Normalization now gives (4), and the distinguished positive atom retains probability at least an absolute constant.

## The two gains before the binary realization

Take independent copies $(x,\kappa,k),(y,\sigma,\ell)$ and the symmetric bilinear form
$$
 K(x,y)=x^\top R y
       =\sum_{i+j=d+1}x_i y_j-a\sum_{i+j=d+2}x_i y_j
$$
with $1\le i,j\le d$. Use $L=2$ and
$$
                   C_e(x,y)=L^{-2}K(x,y){\bf1}_{e\kappa\sigma=1}
                   \quad(e=\pm1).
$$
Here $\|x\|_1<1$, $\|Ry\|_1\le(1+a)\|y\|_1\le L$ by (3). Write $D(C)$ for the maximum expected product of this kernel with one sign function on each side. Equivalently maximize over unit boxes by independent randomization.

To see the role of the weight $F_k$, put $u_i=a^{-(d+1-i)}x_i$ and $v_i=a^{-(d+1-i)}y_i$, with $u_{d+1}=0$. These scaled coordinates are separate from the earlier head parameters. Then

$$
 K(x,y)=a^{d+1}\sum_{j=1}^d
                    (u_{d+1-j}-u_{d+2-j})v_j .
$$

The head of the scaled row is constant on $1,\ldots,d-k$ with magnitude at most $a^{-k}/t$. Its tail has sum of absolute values
$$
 \sum_{i\ge j_k}|u_i|
 =a^{-k} Q((x_{j_k},\ldots,x_d))
 \le a^{-k}F_k(x)/t.
$$
Hence the sum of all absolute differences in the formula for $K$ is at most $3a^{-k}F_k(x)/t$. Also $\max_i|v_i|\le a^{-\ell}F_\ell(y)/t$. Thus for every pair
$$
 |K(x,y)|\le 3 t^{-2} a^{d+1-k-\ell} F_k(x) F_\ell(y).
 \tag{11}
$$
When $k+\ell<d$ only $1\le j\le k+1$ can have a nonzero difference. For these indices $v_j$ is in the constant head of the second atom. It is zero for a negative second atom. By symmetry the same holds if the first atom is negative. Therefore $C_-$ vanishes on these layer pairs.

The bounds on $M_k$ in (4) and $M_0\le1$ now give

$$
 \begin{aligned}
 D(C_-)&\le C t^{-2} a^{d+1}\sum_{k+\ell\ge d}M_kM_\ell a^{-k-\ell}
            \le C' t^{-2} d^3 a^{2d+1},\\
 D(C_+)&\le C t^{-2}a^{d+1}\left(\sum_k M_k a^{-k}\right)^2
            \le C' t^{-2} a^{d+1}.
 \end{aligned}
 \tag{12}
$$

For the first line bound each $M_k$ by $C d a^{2k}$ and use at most $d+1$ pairs at each total. For the second use $C k^2 a^{2k}$ for positive indices and the geometric series. The indicator test of $x^0$ on both sides has value at least $c_0 t^{-2}a^{d+1}$ with $c_0>0$ absolute, since $K(x^0,x^0)=t^{-2}a^{d+1}$. This proves a matching lower bound on $D(C_+)$.

## Realization at an exact target

Use the [binary realization](binary.tex) with the law (4), the same $R$ and the constant $L=2$. The proof there uses only rationality, the signed moments through order $t$ and the bounds $\|x\|_1,\|Ry\|_1\le L$. The sign vector and the two fixed-sum words implement the factor $L^{-2}K(x,y)$, and the extra bit implements the two complementary choices of $\kappa\sigma$. The rank or number of atoms enters no gain estimate. Here are the required choices of scale and anchor mass for uniformity in $t$.

Adjoin anchor atoms on both sides with equal rational mass $\rho$ strictly between zero and $t^{-2} a^{2d+2}$. Give all their incident entries value one in both tables. Choose $\rho$ away from the finitely many zeros of the signed margins against pure opposing assignments, as in [the exactness argument](binary.tex). The optima change by at most $4\rho$ and the indicator lower bound is retained with a possibly smaller absolute $c_1>0$, simply by testing on the original distinguished atoms. Denote these extended kernels by $\widetilde C_e$.

For any rational $0<b\le c/t^2$ take the largest $d\ge2$ with $c_1 t^{-2} a^{d+1}\ge2b$, possible for sufficiently small absolute $c$. It follows that $a^{d+1}\asymp t^2 b$ and $d\asymp\log(e/(t^2 b))$. Set $\theta=2b/D(\widetilde C_+)$, rational in $(0,1]$. The regular block with this mean and the sign realization can have arbitrarily small residual operator norm and exact conditional margins. The compactness and strict-margin argument in [the same proof](binary.tex) thus gives exactly the two sign values $\theta D(\widetilde C_e)$. No uniform lower bound on individual margins is needed. Orientation doubling then gives the half-regular binary tables, all required labeled histograms and gains $b$ and

$$
 \theta D(\widetilde C_-)/2
 \le C t^{-2} d^3 a^{2d+1}
 \le C' t^2 b^2 \log^3\!\left(\frac{e}{t^2 b}\right).
$$

Uniform replication to equal square dimensions is possible. This proves (1). All claims concern existence with unrestricted dimension. The number of names, letters and replications may be large.

## Independent finite checks

For the source below on repository base e33c509 in the root project, CPython 3.12.16 and lock SHA-256 prefix fbc425c3b208, the interpolation tests cover both derivative orders and all polynomial degrees through $t$ for $2\le t\le32$. Floating point is used only to propose nearby rational nodes. Every inequality and identity tested is evaluated with integers and rational numbers. The three complete signed populations give 116 moment checks including the intermediate steps. They also check every slack update, the two weighted correction estimates, the energy recursion and the absolute layer mass bound. Finally one largest-mass representative per layer and sign gives 200 ordered pairs for (11) and the exact zero interaction. These synthetic calculations do not instantiate the binary realization and do not involve data, training or random samples.

| $d$ | $t$ | Listed atoms | Moment equations | Representative pairs |
|---:|---:|---:|---:|---:|
| 2 | 4 | 611 | 26 | 36 |
| 3 | 3 | 409 | 45 | 64 |
| 4 | 2 | 2,059 | 45 | 100 |

For the constants in the checks, (2) costs at most $10t$ and $30t^2$ respectively. The estimate on $F(w)$ there costs a factor of $3/2$ and the two quadratures have masses 1 and $1/2$. This gives the factors 30 and 90 in (8), hence 270 in the energy recursion and 150 in the layer estimate.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache taskset -c 0,1 uv run --offline --locked python -W error -B - <<'PY'
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import prod, sqrt, cos, pi

def deriv(t,p):
    m=t//2
    # Floating point proposes nearby rational nodes. Verify everything exactly below.
    pts=[Q(round(10**9*sqrt(((1+1/t**2)+(1-1/t**2)*cos(pi*i/m))/2)),10**9)
         for i in range(m+1)]
    pts[0],pts[-1]=Q(1),Q(1,t)
    assert len(set(pts))==m+1 and all(Q(1,t)<=s<=1 for s in pts)
    weights=defaultdict(Q)
    lebesgue=Q(0)
    for s in pts:
        L=prod(u*u/(u*u-s*s) for u in pts if u!=s)
        lebesgue+=abs(L)
        if p==1:
            weights[s]+=L/(2*s)
            weights[-s]-=L/(2*s)
        else:
            weights[s]+=L/(s*s)
            weights[-s]+=L/(s*s)
            weights[Q(0)]-=2*L/(s*s)
    assert lebesgue<=5
    assert sum(abs(w)*(1+t*abs(s)) for s,w in weights.items())<= (10 if p==1 else 30)*t**p
    for j in range(t+1):
        assert sum(w*(s**j) for s,w in weights.items())==(p if j==p else 0)
    return weights

for t in range(2,33):
    for p in (1,2):
        deriv(t,p)

def quadrature(t,p):
    if t<=3:
        nodes=[(Q(1,p+1),Q(1,p))]
    else:
        assert t==4
        nodes=[(Q(i,2),Q(k,6)*(1-Q(i,2))**(p-1))
               for i,k in enumerate((1,4,1))]
    for j in range(t-1):
        assert sum(w*q**j for q,w in nodes)==Q(1,(j+1)*(1 if p==1 else j+2))
    return nodes

def test(d,t):
    a=Q(1,4)
    x0=tuple(a**j/t for j in range(d,0,-1))
    rows=[(0,x0,Q(1,2)),(0,tuple(-x for x in x0),Q(1,2)),(0,(Q(0),)*d,Q(-1))]
    def slack(x):
        return 1-sum(map(abs,x))
    def F(v):
        return max(Q(1),t*sum(a**i*abs(y) for i,y in enumerate(v)))
    def energy(rows,j):
        return sum(abs(m)*x[j]**2*F(x[j+1:])/slack(x)**2 for k,x,m in rows)
    def moments(j):
        nonlocal count
        for b in range(t+1):
            for J in combinations_with_replacement(range(j,d),b):
                assert sum(m*prod(x[i] for i in J) for k,x,m in rows)==0
                count+=1
                if j and b<t:
                    assert sum(m*x[j-1]*prod(x[i] for i in J) for k,x,m in rows)==0
                    count+=1
    nodes={p:[(q,s,l*c*2**p) for q,l in quadrature(t,p)
              for s,c in deriv(t,p).items() if l*c] for p in (1,2)}
    count=0
    old=energy(rows,d-1)
    moments(d)
    for k in range(1,d+1):
        j=d-k  # zero based
        tau=(Q(1,k*k)+Q(1,d))/2
        add=[]
        for _,x,m in rows:
            z,v=x[j],x[j+1:]
            if not z:
                continue
            r=slack(x)
            lam=tau*r/t
            b=defaultdict(Q)
            h=defaultdict(Q)
            for p,out in ((1,h),(2,b)):
                if p==1 and j==0:
                    continue
                for q,s,c in nodes[p]:
                    out[q*z+r*s/2]-=m*z*z*c/r**p
            assert sum(abs(w)*F((s,)+v) for s,w in b.items())<=90*abs(m)*z*z*(t/r)**2*F(v)
            assert sum(abs(w)*F((s,)+v) for s,w in h.items())<=30*abs(m)*z*z*(t/r)*F(v)
            for s in b.keys()|h.keys():
                w=abs(h[s])/lam
                for mass,u in ((w,lam if h[s]>0 else -lam),(b[s]-w,Q(0))):
                    if mass:
                        y=tuple(a**i*u for i in range(j,0,-1))+(s,)+v
                        assert slack(y)>=r/3 and abs(u)<=1/t and (mass>0 or u==0)
                        add.append((k,y,mass))
        assert sum(abs(m)*F(x[j:]) for _,x,m in add)<=150*t*t*old/tau
        rows+=add
        moments(j)
        if j:
            new=energy(rows,j-1)
            assert new<=a*a*(1+270*tau)*old
            old=new
    reps={}
    for k,x,m in rows:
        key=k,m>0
        if key not in reps or abs(m)>abs(reps[key][2]):
            reps[key]=(k,x,m)
    for (k,x,m),(l,y,n) in product(reps.values(),repeat=2):
        K=sum(x[i]*y[d-i-1] for i in range(d))-a*sum(x[i]*y[d-i] for i in range(1,d))
        assert not (k+l<d and m*n<0) or K==0
        assert abs(K)<=3*a**(d+1-k-l)*F(x[d-k:])*F(y[d-l:])/t**2
    print('d,t,atoms,moments,representative pairs',d,t,len(rows),count,len(reps)**2)
for d,t in ((2,4),(3,3),(4,2)):
    test(d,t)
PY
~~~
