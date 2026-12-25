# 训练损失、梯度与分开计量的整稿终审

2026-12-25（UTC+8） · 委托内独立数学核查 · [入口与定理](paper.tex) · [被审稿件](paper.pdf)

**结论通过，有一处小目录的适用条件需要写明。** 我逐节核查了定理 1、定理 2、命题 7 及其证明在同一观察约定下是否相容。保留目标排除条件、损失按全体人数取平均、探针可遍历给定参数集、每个标量各有统一绝对误差上限时，未发现改变两个精确常数或三条精度曲线的错误。另核对了 19 页编译稿的正文和公式，抽看第 2、3、16 页的排版。下方追加的核验全为合成输入，不涉及个人档案、外部优先权判断或预测性能。

本审阅所据 PDF 的 SHA-256 前缀为 c99533dd7ef2。依次连接 paper、algebra、omission、smooth、lattice、masks、floor、analytic、gradient、separate、bias、prior 的 TeX 源文件，前缀为 6510e6ea0752。下文按原稿章节定位。

## 三处建议

1. [第二节](algebra.tex)的平方损失反向识别要求 $M>2s$。紧接的双件特征特例建议直接写出 **$M>4$**。模型开头允许 $M=4$。在四件物品上，分别取所有偶数肯定行和所有奇数肯定行，每表八行。任何一个目标的预测特征都排除该目标，两个输入特征的乘积至多涉及另外三件，目标乘任一特征至多涉及三件。两表的平方损失对四个目标及全部单件、双件的系数都相同，但全肯定行数是 1 和 0。所以上一段的限定不能在这个特例中省略。对于正向的充分性，四阶一致仍然够用。
2. [第九节](separate.tex)仅用梯度时，沿两条参数射线积分得到的是两份偶部相对各自原点的增量。单独的原点常数为 $\Pr(X_j=a)\log(2)/T$。二者先求和便可一次加回已知的 $\log(2)/T$，无需另外提供类别比例。建议补这一句，也应保持“允许按同一目标的两个贡献分别取值”的解释，不能把两种偏置拼成拟合时预知目标的预测器。
3. 定理 1 的量级在**任意有限表长上取最坏**。共同大小行的下界用了每行肯定半数物品的子类，结论不对每种预先指定的行大小单独成立。所有回答相同的表就没有这种决策遗憾。建议摘要也标出 $0<\delta\le1/4$。排版允许时可将定理 1 的量词和表格保持在同页，第 3 页当前从表格开始。

## 证明核查

### 精确回答与数值误差不能混用

[精确遗漏项](omission.tex)的全部真子集计数约束使每个相容类只剩一维奇偶系数。$R_y$ 在均匀立方体上等于二项计数减 $m$，且行奇偶正好是 $(-1)^{R_y}$。对任意整数中心，先对最后两位与它们的乘积一起平均，只有折点留下贡献。最大负斜率的绝对值为 $2a/M$，最大正斜率为 $2b/M$。先对中心取最小，再对分组取最大，都保留这两个割线界。绝对误差的下界在完整的两类纯奇偶行表上达到。

在 $sp\ge(1-\tau)/2$ 后，所有分组的斜率都可以按中心为零取值。故遗憾只看截断区间。对任一先验，独立重抽一次截断参数，取重抽位置的最优动作，再用割线界，损失至多为斜率宽度乘 $\mathbb E(U'-U)_+$。后者至多区间长的四分之一。有限极小极大定理给出对各相容表的统一策略。下界共同质量 $2\tau p$ 恰好使两种动作的值在中点相同，端点的误选代价都为 $\tau p/M$。随机化可使最坏损失减半，确定选择须付完整误选代价。已知奇偶平均值或行大小直方图都会消去精确歧义。

### 平移、反演和梯度

[第四节](smooth.tex)的标量论证只需在 $U$ 附近做平移。用 $W=\tanh U$ 可将绝对值校正量写成 $\log((1+|W|)/2)$。在 $s=\operatorname{arctanh}(az)$，$a=1/256$ 时，软绝对值的差和双曲正切的变换分别产生 $\mathbb E\log(1+azW)$ 与 $\mathbb E W/(1+azW)$。前者读数误差至多 $2T\delta$，后者至多 $2\delta$。这正是两项对数内自变量不同的来源。次数 $2m$ 的余弦节点插值及幂基变换累计后，尾项是 $O(m(27a)^m)$，可以并入 $O(1/m)$。在梯度模型中，校正量除以 $T$，沿射线恢复的函数主项只需加上另一次 $O(\delta)$。真射线导数单调，有限网格误差界不依赖噪声可测性或跨点独立性。

[第五节](lattice.tex)中，设 $n=M-1$。损失测试从整数格上的软绝对值恢复删一铰链，得到的是 $O(E)$ 的**期望铰链**误差，二阶差分后格点概率误差为 $O(ME)$。Fourier 周期和在绝对值不超过 $\pi$ 的频率处只保留零位平移即有正下界。有限主子矩阵的逆行和通过位置矩阵的交换子控制，不含随维数增长的额外平方根。不应只使用最小特征值再由二范数直接转成一范数。[符号混合](masks.tex)在每个掩码用 $(-1)^j\prod_i\xi_i$ 加权，恰好保留原计数的奇偶。积分是有限线性组合，允许每份报告的误差相依。用两个掩码试验加余项，行绝对系数和为 $O(\sqrt M)$。由此给出的单个完整计数误差乘回不超过 $1/M$ 的铰链修正系数，便得到 $O(\sqrt M E)$，与局部递推的 $O(\sqrt{E/M})$ 取小。几何平均产生 $E^{3/4}$。当 $T<M<cTH$，取足够小的 $c$，则 $E\lesssim\delta e^{H/2}\lesssim 1/(TH^2)$，故局部方案控制住这一段。

[第八节](gradient.tex)中的截距梯度提供更细的计数信息。以截距导数在相反参数处的半差并取负号得到 $\mathbb E\tanh(Tz)$。对 $k=L-l$ 的两次平移作差，在 $s\in[0,1]$ 上取平均再除以二，直接得到核 $p_k$，不再对有误差的铰链作二阶差分。即使 $l=0$ 或 $n$，加上或减去 $1/M$ 后的截距仍在 $[-1,1]$。对真值分别作有界单调函数的数值积分，使用 $O(1/\delta)$ 个间隔足够。以包含两个端点的有限矩阵反演，误差为 $O(E_1)$。掩码与铰链校正合起来的代价降为 $O(E_1/\sqrt M)$。对于 $T<M<c_0TG$，选择足够小的 $c_0$，有 $E_1\lesssim\delta^{3/4}$，进而
$$
 \frac{E_1}{\sqrt M}
 \lesssim \frac{\delta^{3/4}}{\sqrt T}
 \lesssim \sqrt{\frac{\delta}{TG}}
 \le\frac12\left(\delta+\frac1{TG}\right).
$$
没有假设梯度阈值也要乘 $T$。上述解释针对对 $w,c$ 的导数逐坐标给精度，求导前乘过的已知损失尺度需相应换算。

### 精度下界为什么同时约束两个目标

[第六节](floor.tex)在两个平衡正交方向上构造非负密度。两版本按每个行大小的总质量相同，可排列为逐行大小一致。对任一遗漏项，留下的差是常数倍 $1/M$ 乘其余位的奇偶与一个线性函数的积。对最小两个权重做二阶差分，将目标无关的凸损失归约到折点附近的事件。用正负两种指数倾斜控制附加线性因子，可保住 $O(1/M)$ 的测试上界，故整个损失差为 $O(M^{-2})$，对所有温度、截距和可用输入同时成立。反向计算分组增益时，两个乘积系数分别为 $\rho$ 和 $\rho/(M-3)$，第二个正号来自 $y$ 的符号积和条件协方差。取 $a=2$ 时两表选择同一方向但最优值相差 $\rho/[4(M-3)]$，取 $a=1$ 则最优值相同而对半混合后仍有 $\rho/[6(M-3)]$ 的遗憾。两者随 $M\asymp\delta^{-1/2}$ 均达 $\delta^{3/4}$。允许类别决定非线性测试本身时，这个隐藏界不能直接移用。

[第七节](analytic.tex)给公共行大小的较强反例。权重 $\sum_{i>0}|w_i|<1/5$ 保证 $\gamma>2/3$。按字母位置作无放回平均，重复位置两两消去，剩余奇阶乘积乘 $\kappa$ 后平均为零。取最后一对物品的任意固定方向，普通对取全正方向的收益在两个世界分别最大。对于固定 $B=1$，从 $v_i=u=1$ 改动，强制项的未加权损失与信号项的最大可能增加量之比至少为 $1/2$，乘 $(1-\theta)$ 与 $\theta$ 后仍严格占优。对于公平 $B$，强制项变成 $\max(s,|u|)$，所以任给 $u$，普通对取全正方向也是最优，剩余机会才由 $e u$ 决定。此时两个世界的最佳分组在最后一对相反。选择最后标签的公平混合恰好实现下界。

在复平移带上，$|\operatorname{Im}w|<1/2$ 给出 $\cosh w$ 实部严格正，移线在导数上进行，消去大截距的常数项。两次或一次积分分部给出傅里叶尾项前的 $D^{-1}$ 或 $T/D$。因此损失族要用 $D\asymp T\log(e+1/(T\delta))$，测梯度时用 $D\asymp T\log(e+1/\delta)$。给额外乘积的梯度项预留一次次数。最后取比例 $\theta\asymp\delta$ 的不同部分并令 $D=2$ 得到 $\delta$ 项。两个下界取最大，与相加仅差绝对常数。

### 为何一个目标按回答分开就够

[命题 7](separate.tex)可把同一分组的评测变成两次合法参数调用。目标 $j$ 在每次都满足 $w_j=0$。条件为 $X_j=a$ 时，偏置用 $c_a=u-a y_j/M$，于是该类中每个人的实际分数等于 $Z_y-u$。$|c_a|\le3/4$，留有平移余量。取每类的偶部、在两类间求和得到同一完整对比的软绝对值。取相反参数处截距导数的反对称部分并取负号、再求和得到相应双曲正切。即使一类为空，贡献仍以总人数为分母。积分的原点常数如上所述可合并处理。精度上界为对应公共行大小的两条曲线，无需奇偶信息。

反例必须在**所有**类别和被预测物品上同时一致到所需误差。第七节的近似中乘以类别指标最多增加一次次数，斜率测量的输入因子最多再增加一次，故比原来多匹配两阶已足够。类别指示乘目标项仍只涉及至多两件物品。混合质量很小时按全部人数归一使差距仍为 $O(\theta)$。该命题改变了聚合报告，单次拟合的最终损失和一次梯度都不直接满足它的输入约定。

## 可复现检查

下列程序在仓库根环境 CPython 3.12.16、NumPy 2.5.5、根锁文件 SHA-256 前缀 fbc425c3b208 下运行。Python 源码 SHA-256 前缀 50c5444fcad9，包含末尾一个换行。没有训练、抽样或切分。前四项用整数与有理数。最后的计数反演用双精度，恒等式核查阈值分别为 $10^{-14}$ 和 $10^{-12}$。

- 四件物品的边界条件以 144 个对称矩阵上三角项核对。
- 令 $D=2,4,\ldots,32$，用超几何计数对最后一个符号为正的条件分布核验 3,720 个计数格子。含最后位置时，两版本在前 $D+1$ 阶一致，第 $D+2$ 阶出现差异。再对 $D=2,4$ 枚举全部可行标签类型。记录普通对半差 $+1,-1,0$ 出现次数与最后位置的半差，零半差对数必须为偶数。交换对称后共有 3,234 和 12,610 种类型。两种 $\theta$ 和两种 $B$ 下均验证最优方向及精确差距。没有生成复制后的大表。
- 四件和六件的所有二元行、平衡分组、目标、整数格候选中心和三种平移一共 167,040 项。取 $T=4M\log(11/10)$ 使 $e^{Tz}$ 在每个网格测试点均为有理数。按类的相反参数两损失取半和之前先比较指数乘积，另查截距导数与射线方向导数，三项均精确相等。
- 对梯度平移的 $W/(1+azW)$，按给定 Chebyshev 根上的唯一插值多项式检验 1,026 项矩恢复界。
- 逐一对 $M=8,16,24,40$ 和 $T/M=1,2,8$，检查所有可能完整计数的点质量，总计 276 组。用翻转位置数 $d$ 分组，积分后的掩码质量为 $2\Pr(\mathrm{Bin}(M,1/2)>d)/M$，由二项尾概率求导后积分得到。用超几何转移单独重算积分核、复合删一矩阵和反演系数。两询问和余项的系数行绝对和除以 $\sqrt M$，各个尺寸中最大值依次约 1.608、1.747、1.709、1.796。用 257 段右端点截距导数和作卷积读数。把积分误差与允许的逐坐标误差按绝对权重都计入，每个计数点均在所证上界内。有限程序只检查构造和中间式，渐近阶仍须由证明支持。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 4,5 uv run --locked --offline python -B -W error - <<'PY'
"""Small deterministic audits of the exact construction and probes."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from sys import version

if not __debug__:
    raise RuntimeError("enable assertions")
print(version.split()[0])

# The four-item boundary for the square-loss illustration.
def cube(M):
    return list(product((0,1), repeat=M))
A = [[x for x in cube(4) if sum(x)%2==b] for b in [0,1]]
def terms(data,j):
    masks = [i for i in range(16) if not i&(1<<j) and i.bit_count()<=2]
    rows = [[prod(x[k] for k in range(4) if m>>k&1) for m in masks]
            +[2*x[j]-1] for x in data]
    return [sum(x[a]*x[b] for x in rows)
            for a in range(8) for b in range(a,8)]
assert [sum(map(prod,a)) for a in A]==[1,0]
for j in range(4):
    assert terms(A[0],j)==terms(A[1],j)
print("quadratic entries checked",4*len(terms(A[0],0)))

# Generate the word law from positive counts, using divided differences.
def law(d):
    L = 64*d
    entries = [32*d+k for k in [1,8]+[32*j for j in range(1,d)]]
    x = [2*i-L for i in entries]
    w = [F(1,r*prod(r*r-s*s for s in x if s!=r)) for r in x]
    w = [v*(-1)**d/sum(map(abs,w)) for v in w]
    assert sum(w)>F(2,3) and w[0]>0
    return L, entries, w

def count(n,k):
    return comb(n,k) if 0<=k<=n else 0
exact=0
for d in range(1,17):
    L,Z,w=law(d)
    for n in range(2*d+2):
        # Conditional on the last letter being + in the first version.
        # Fair orientation negates the word if the hidden sign is negative.
        # The other version gives the complementary count law.
        h=[sum(abs(t)*F(comb(n,k)*count(L-n,(z if t>0 else L-z)-k),comb(L,z))
               for t,z in zip(w,Z)) for k in range(n+1)]
        assert sum(h)==1 and (h==h[::-1])==(n<=2*d)
        exact+=len(h)
print("conditional word probabilities",exact)

# Exhaust all symmetry types of ordinary and last pair assignments.
for d in (1,2):
    L,Z,w=law(d)
    M=2*(L+1)
    C=[[comb(n,k) for k in range(n+1)] for n in range(L+1)]
    A=[]
    for p in range(L+1):
        for q in range(L-p+1):
            t=L-p-q
            atom=[F(0)]*3
            for f,z in zip(w,Z):
                # p ordinary half-differences are +1, q are -1, t are zero.
                # Among z positive letters, a occupy +1 and b occupy -1.
                den=C[L][z]
                total=positive=negative=0
                for a in range(max(0,z-q-t),min(p,z)+1):
                    for b in range(max(0,z-a-t),min(q,z-a)+1):
                        mass=C[p][a]*C[q][b]*C[t][z-a-b]
                        base=2*(a-b)-p+q
                        total+=mass*abs(base)
                        positive+=mass*abs(base+1)
                        negative+=mass*abs(base-1)
                if f<0:
                    positive,negative=negative,positive
                for j,k in enumerate((negative,total,positive)):
                    atom[j]+=abs(f)*F(k,den)
            for u in (-1,0,1):
                if (t+int(u==0))%2==0:
                    A.append((p-q,u,atom[1+u],atom[1-u]))
    for theta in (F(1,4),F(1,128)):
        for fair in (False,True):
            def score(s,u,value):
                return ((1-theta)*(max(abs(s),abs(u)) if fair else abs(s+u))
                        +theta*value)/M
            scores=[(score(s,u,a),score(s,u,b)) for s,u,a,b in A]
            peak=[max(c) for c in zip(*scores)]
            if fair:
                assert peak[0]==peak[1] and (peak[0],max(map(sum,scores))-peak[0]) in scores
                gap=peak[0]-max(map(sum,scores))/2
                assert gap==theta*sum(w)/M
            else:
                gap=(peak[0]-peak[1])/2
                assert gap==theta*sum(w)/M
            for i in (0,1):
                best=[(a[0],a[1]) for a,v in zip(A,scores) if v[i]==peak[i]]
                assert len(best)==2 and {s for s,u in best}=={L,-L}
        print("assignment types",M,len(A),theta,gap)

# Every point mass of a binary row, all balanced y and all target positions.
# Use T=4M log(11/10), shifts giving tanh(z T) with rational exponential.
# Store exact exponentials of losses rather than logarithms.
q=F(11,10)
def grad(t,Y):
    return Y-(q**(2*t)-1)/(q**(2*t)+1)
def exp_loss(t,Y):
    return 1+q**(-2*t*Y)
tests=0
for M in (4,6):
    for y in product((-1,1),repeat=M):
        if sum(y):
            continue
        for j in range(M):
            for x in cube(M):
                a=x[j]
                Y=2*a-1
                reduced=sum(z*b for i,(z,b) in enumerate(zip(y,x)) if i!=j)
                total=sum(z*b for z,b in zip(y,x))
                for c in range(-M//2,M//2+1):
                    for shift in (-1,0,1):
                        ci=4*(c-a*y[j])-shift
                        assert abs(ci)<=4*M
                        t=4*reduced-ci
                        s=4*(total-c)+shift
                        assert exp_loss(t,Y)*exp_loss(-t,Y)==(q**s+q**(-s))**2
                        assert (grad(-t,Y)-grad(t,Y))/2==(q**s-q**(-s))/(q**s+q**(-s))
                        # Multiply by 4M to scale the derivative along the ray.
                        assert t*(grad(-t,Y)-grad(t,Y))==2*s*(q**(2*s)-1)/(q**(2*s)+1)
                        tests+=1
print("class identities",tests)

# Derivative translation, via polynomial equality at all Chebyshev roots.
# For P(z)=T_(2m+1)(z), interpolate W/(1+aW z) by
# W [1-P(z)/P(-1/(aW))]/(1+aW z).
def cheb(n):
    a,b=[1],[0,1]
    for i in range(1,n):
        c=[0]+[2*z for z in b]
        for j,x in enumerate(a):
            c[j]-=x
        a,b=b,c
    return b
checks=0
for m in range(1,19):
    a=F(1,256)
    n=2*m+1
    p=cheb(n)
    for w in (F(-1),F(-511,512),F(-1,2),F(1,3),F(17,18),F(1)):
        r=-1/(a*w)
        d=sum(v*r**j for j,v in enumerate(p))
        f=[w]
        for j in range(1,n):
            f.append(-a*w*f[-1]-w*p[j]/d)
        assert a*w*f[-1]==-w*p[n]/d
        for j in range(m):
            est=f[j]/(-a)**j
            assert abs(est-w**(j+1))<=m*a**(-m)*3**n*2*a**n
            checks+=1
print("gradient interpolation moments",checks)

# Full gradient-to-count calculation at a fixed split on every point mass
# of K. Group masks by their number of flipped positions; use hypergeometric
# transitions rather than the stated formula for the integrated kernel.
import numpy as np
print(np.__version__)
grid=0
for M in (8,16,24,40):
    n=M-1
    rho=np.array([comb(M,j)/2**M for j in range(M+1)])
    lo=np.cumsum(rho)[:-1]
    hi=np.cumsum(rho[::-1])[-2::-1]
    b=np.array([comb(n,j)/2**n for j in range(M)])
    cols=np.arange(M)
    rows=np.arange(M+1)
    k=cols[:,None]
    thin=((rows==k)*(M-rows)+(rows==k+1)*rows)/M
    om=(np.abs(cols[None,:]/n-rows[:,None]/M)@thin)
    scale=2*rows*(M-rows)/(M*M*n)
    exact=abs(rows[:,None]-rows)/M
    assert np.max(abs(om-exact-np.diag(scale)))<1e-14
    alpha=2*hi/M
    assert abs(alpha.sum()-1)<1e-14
    masks=np.zeros((M,M,M))
    for d,l,h in product(range(M),repeat=3):
        if h<=min(d,l) and d-h<=n-l:
            masks[d,l+d-2*h,l]=comb(l,h)*comb(n-l,d-h)/comb(n,d)
    G=(alpha@masks.reshape(M,-1)).reshape(M,M).T
    left,right=map(int,(M/2-M**.5,M/2+M**.5))
    v=M*rho/(2*(hi[left]-hi[right]))
    c=2*rho[:,None]*np.where(cols>=rows[:,None],hi,-lo)/b
    rem=c-v[:,None]*(G[:,right]-G[:,left])
    mat=np.zeros((M+1,M,M))
    mat[:,0,:]=rem*(-1.)**cols
    for j,s in ((left,-1),(right,1)):
        mat[:,:,j]+=v[:,None]*alpha*s*(-1.)**(j+cols)
    mat*=(-1.)**rows[:,None,None]
    extra=(rho*(-1.)**rows)[:,None]*(-1.)**rows
    costs=abs(mat).sum((1,2))
    assert costs.max()<5*M**.5
    maskdist=masks@thin
    def lift(mat=mat,dist=maskdist,extra=extra):
        return mat.reshape(mat.shape[0],-1)@dist.reshape(-1,mat.shape[0])+extra
    assert abs(lift()-np.eye(M+1)).max()<1e-12
    # Legitimate gradient offsets, including the edges of the allowed box.
    B=257
    delta=1/B
    for s in (1,2,8):
        gap=cols[:,None]-cols[None,:]
        def soft(v,s=s):
            return np.logaddexp(s*v,-s*v)/s
        kernel=(soft(gap+1)+soft(gap-1)-2*soft(gap))/2
        read=sum((np.tanh(s*(gap+r/B))-np.tanh(s*(gap-r/B)))
                 for r in range(1,B+1))/(2*B)
        assert abs(read-kernel).max()<=delta
        inv=np.linalg.inv(kernel)
        tilted=mat@inv
        summed=abs(tilted).sum((1,2))
        cap=costs*abs(inv).sum(1).max()
        assert np.all(summed<=cap+1e-12)
        err=abs(lift(tilted,read@maskdist)-np.eye(M+1)).max(1)
        assert np.all(err+delta*summed<=2*delta*cap+1e-12)
        grid+=M+1
    print("M, max coefficient l1/sqrt(M)",M,round(costs.max()/M**.5,6))
print("gradient count point masses",grid)
PY
~~~
