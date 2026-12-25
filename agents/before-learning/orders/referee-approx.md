# 估值下界和扰动附录的独立终审

2026-12-25（UTC+8） · [主稿](paper.tex) · [扰动](approx.tex) · [次数增长](growing.tex) · [正谱与唯一解](simple.tex)

**结论。** 以文末所列版本为准，未发现推翻定理 1、2、3 和附录 C 命题的反例。附录 C 的第二种条件确实可以拿掉两套 Gram 误差分母里的对数。所需的第四混合矩误差仍有六个对数。两种充分条件涉及两个不同的范数，无法据此断定它们谁在任意输入上更宽。附录 A 开头的单侧下界也成立。建议修改一处可能被理解为必要条件的措辞，明确误差比较的对象。另有一个简短的适用范围改进。直接双中心化就能把正文两条下界移到任意二元表，我在下文给出推导。

逐节读过全部源稿，重点复算附录 A 的第一个下界、附录 C 和它们的算子依赖。附录 B 的新组合与谱扰动另有独立主审。以下独立程序包括非均匀权重、奇异算子和非规则二元表。有限核验用来寻找推导错误，渐近量级仍由证明给出。

## 附录 C 的压力测试

以下按概率测度计所有范数。$B$ 的符号值为 $b$，$A$ 的为 $\alpha$，$T=\log(e/b)$。只要 $c\le1/2$，两种误差条件都给出 $u\le b^2/2$，第二种用算子范数至多为核的一致界。由 $b^2\le\|B\|^2\le\|A\|^2+u\le\alpha+u$ 得 $\alpha\ge b^2/2$。若 $\alpha>b$，$b\log^3(e/b)$ 有绝对上界，所以结论已成立。以下设 $\alpha\le b$。

### 滤波与误差项

1. 令 $w=(1+mz)^{-1}=\cos^2\theta$，则 $H_m(1-w)=\sin((2m+1)\theta)/((2m+1)\sin\theta)$，在零点取极限。把右边写成 $2m+1$ 个单位复数的平均，得 $|Q|\le1$。用 $|\sin(j\theta)|\le j|\sin\theta|$ 得 $1-Q\le(1+2m(m+1)/3)(1-w)$。这给出 $0\le R\le 3m^3$ 和 $zR^2\le6m^3$，包括 $z=0$。主稿 \(\sqrt z|Q(z)|\le m^{-3/2}\) 的式子直接来自乘上 $w$ 后的正弦分母。
2. $BB^*\preceq\alpha M+uI$ 蕴含 $\|Q(M)B\|^2\le\alpha m^{-3}+u$，此步无需 $Q(M)$ 与 $BB^*$ 交换。对 $x=R(M)f,\ h=B^*x$，当 $um^3\le\alpha$ 时 $\|x\|_2\le 3m^3,\ \|h\|_2^2\le15\alpha m^3$。$W=Bh=AA^*x-Ex$，故 $\|W\|_2\le2\alpha+3um^3$。又 $\|U\|_2^2\le\|W\|_2^2+u\|h\|_2^2\le40\alpha^2$，其中 $U=Ah$。
3. 直接把 $AA^*B$ 写成 $EB+B(B^*B-A^*A)+BA^*A$，最后一项与 $x,g$ 的配对等于 $\langle U,V\rangle$，$V=Ag$。在第二种条件下，第一项误差至多 $u\|x\|_1\|Bg\|_1\le3u m^3 b$，第二项至多 $u\|h\|_1\|g\|_1\le u\sqrt{15\alpha m^3}$。这两个界再除以 $\alpha$。若把 $\|Bg\|_1$ 换成 $\sqrt{\alpha+u}$，就丢失了本项改进需要的信息。
4. 用 $|UV|=|U|^{1/2}|UV|^{1/2}|V|^{1/2}$ 及 Hölder 不等式，除以 $\alpha$ 后至多 $40^{1/4}\|UV\|_2^{1/2}$。在四次乘积展开中两个测试向量为 $h,h$，另两个为 $g,g$，可能重复指标，故比较误差为 $\zeta\|h\|_1^2\|g\|_1^2$。余下的 $\|W(Bg)\|_2$ 分两项。$\|AA^* x\|_\infty\le\alpha\|x\|_\infty$ 配上 $\|Bg\|_2\le\sqrt{\alpha+u}$ 给出 $O(e^{Cm}\alpha^{13/10})$。第二种条件还给出 $\|Ex\|_\infty\le3um^3\le3\alpha$，配上同一因子可被吸收。第一种只能在这里直接使用 $\|Ex\|_2$ 和 $\|Bg\|_\infty\le1$，开平方后要另付 $O(\sqrt u\,m^{3/2})$。

### 选择次数时各常数能否共存

取足够小的绝对 $c_1$，例如使 $Cc_1\le3/40$ 且 $c_1\le1$。当 $m\le c_1T$ 时，
$$
\frac{e^{Cm}\alpha^{13/20}}{\sqrt\alpha\,m^{-3/2}}
\le T^{3/2} \exp(3/20-3T/40).
$$
右边有绝对上界。令 $K\ge2$，$m=\lceil(K\alpha/b^2)^{1/3}\rceil$。由于 $\alpha/b^2\ge1/2$，有
$$
 K\alpha/b^2\le m^3\le8K\alpha/b^2 .
$$
若 $m>c_1T$，直接得到 $\alpha\ge c_1^3 b^2T^3/(8K)$。否则 $c\le 1/(8K)$ 保证 $um^3\le\alpha$。在第二种条件下逐项化简为
$$
 \sqrt\alpha\,m^{-3/2}\le b/\sqrt K,\quad
 \sqrt u\le\sqrt c\, b,\quad
 (\zeta\alpha m^3)^{1/4}\le(c/K)^{1/4}(m/T)^{3/2} b,
$$
$$
 u m^3 b/\alpha\le 8Kcb,\qquad
 u m^{3/2}/\sqrt\alpha\le\sqrt{8K}cb .
$$
第一种条件下的 $\sqrt u\,m^{3/2}$ 至多 $\sqrt c\,b$。先把 $K$ 取大，再把 $c$ 取小，右边总和乘入所有绝对常数后严格小于 $b$，与附录中的分解矛盾。此处按输入的 $\alpha/b^2$ 选次数只在证明中进行，审计者不需要事先知道这两个量。

### 需要澄清的语句

- [附录 C 原第 136 行](approx.tex)的 “$D(B)=b$ exactly when” 容易被读成充要条件。建议写成 “If $1/n+\eta<b^2$, the constant tests attain $D(B)=b$.” 这是充分条件。任选 $0<b<1$，先用 $\eta_0=b^2/4$、足够大的 $n$ 取到文中所说的两条词，再对同一对词宣布较松的误差上限 $\eta=b^2$。此时 $D(B)=b$ 仍成立，而 $1/n+\eta<b^2$ 不再成立。这个措辞只影响对条件的理解，构造本身成立。
- 交集频率误差指两张候选表之间的逐项差。若观察报告与每张表各相差 $\rho$，则比较两表先用 $2\rho$。二元原始交集扩张到中心符号的四阶混合矩，再乘至多 $3^4$。符号表上 $D(B)=b$ 的循环例子经过方向倍增后，描述二元增益时应写成 $b/2$。该例说明共同容差按 $b^2$ 取任意常数时可能失败，不能把它当作第四矩的六个对数都必要的证据。
- “having the common target off-diagonal value” 是指每张 Gram 各自的非对角目标值，分别为 $0,b^2$。同一张表在两轴上都有上述性质。取 $n$ 个平移的分色证法成立，因为同色各项依赖互不相交的独立变量，坏事件的并集概率对固定 $t,\eta$ 最终严格小于 $1/(n+1)$。

## 附录 A 的首个下界

在 $\theta=\arcsin x$ 上，$P_d(x)$ 的各项都非负，取全级数等于 $|x|$。若 $x\ne0$，取
$L=\min\{d,\lfloor\pi/(2|\theta|)\rfloor\}$。由于 $|\theta|\le\pi |x|/2$，得 $L\ge\frac12\min(d,1/|x|)$。每个保留项至少为
$$
       \frac4\pi\,\frac{2(2j|\theta|/\pi)^2}{4j^2-1}
       \ge\frac8{\pi^3}x^2 .
$$
因此 $P_d(x)\ge(4/\pi^3)\min(d x^2,|x|)$，包括 $x=0$。主稿的凸小函数 $d u^2/(1+d u)$ 的一阶导为 $1-(1+du)^{-2}$，二阶导为 $2d(1+du)^{-3}$，故 Jensen 步骤正确。

这个下界甚至不需要行列半正则。对任意偶数边长的二元表，取 $Y$ 的一个最优平衡物品标记 $y$。令 $Z_X=Xy,\ Z_Y=Yy$ 使用概率归一化，均在 $[-1/2,1/2]$。取 $c$ 为 $Z_X$ 的中位数。按大小平分用户，$\Delta(X)\ge \E|Z_X-c|$，而 $\E|Z_Y-c|\ge b$。前者对固定 $y$ 已经是最优用户值，后者用最优物品选择及绝对离差在中位数处最小。$Z_X-c$ 和 $Z_Y-c$ 在 $[-1,1]$，且只需物品侧至 $t$ 阶联合计数相同就有相同的低阶矩。因此
$$
 \Delta(X)\ge \E P_d(Z_X-c)=\E P_d(Z_Y-c)
       \ge\frac4{\pi^3}\frac{d b^2}{1+d b}
       \ge\frac1{\pi^3}\min\{t b^2,b\}
             \quad(t\ge2,\ d=\lfloor t/2\rfloor).
$$
最后一步用 $d\ge t/3$，分 $tb\le1$ 与 $tb\ge1$ 即可。原文的中心化证明已足以覆盖它所声明的范围。

## 正文下界可直接去掉半正则限制

这是对适用范围的补充推导，建议研究负责人再核对。仍要求二元表、偶数边长、带标签的两套 Gram 含对角线。定义 $P,Q$ 分别为两轴减去常数的正交投影。以下写原二元表 $X,Y$ 的算子，内积仍是均匀概率单位。

1. 直接在原二元表上按[第二节](backward.tex)构造 $Y=UX$。$U$ 在 $\mathrm{ran}(X)$ 之外延为恒等。由列和相等，$U$ 保持 $\mathrm{ran}(X)$ 上的平均值，所以 $U\one=\one$ 且 $UP=PU$。由行和相等，$U$ 还固定 $X\one$。
2. 由两套未中心化 Gram 和行列和相同，$A=P X Q/2,\ B=P Y Q/2$ 也有两套 Gram 相同。例如 $4AA^*=P(XX^*-(X\one)(X\one)^*)P$。两核逐项绝对值至多一，且 $B=UA$。因此 $U$ 与 $AA^*$ 交换。
3. 若原 $X$ 的正奇异值均互异，$U^2=I$，直接取 $C=B$。若物品侧交集直至四阶相同，则对 $\mathrm{ran}(X)$ 任意向量 $v=Xh$，$v,Uv$ 的一至四阶矩相同，故 $U^{-1}v,v$ 也有相同的四阶以内各矩。对 $X$ 的任一列 $v$ 令 $w=U^{-1}v$，则
   $$
      \E w^2(1-w)^2=\E v^2(1-v)^2=0 .
   $$
   因而 $U^{-1}X$ 也逐项二元，$C=U^{-1}A=P(U^{-1}X)Q/2$ 逐项绝对值至多一。用户侧四阶时转置。两种条件下均有 $AC^*A=AA^*B$。这里没有假设双中心化保留简单谱，也没有对非符号向量假设其二阶与四阶矩自动决定逐点幅值。
4. 平衡符号下 $D_0(A)=\Delta(X)/2$ 而 $D(A)\le 4D_0(A)=2\Delta(X)$。同时 $D(B)\ge\Delta(Y)/2$。由正文算子定理和 $u^2\log^3(e/u)$ 在 $(0,1]$ 上的常数倍单调性，有 $\Delta(X)\gtrsim\Delta(Y)^2\log^3(e/\Delta(Y))$。这就把精确下界拓展到任意二元表。极值例子本来就在更窄的半正则类里。这项拓展只对精确输入作断言。

## 全稿核查与先例

- 第二节中 $C=U^{-1}A$ 这一逆向作用一般不能直接代成 $B$。下方枚举中就有 1,752 对小表会使后者的三步恒等式失败。第三节的预解式证明里 $W$ 截断时只要有一边权重被截断，对应逆平方根就至多 $\alpha$。分组位置可为负值，沿同一偏移的块仍有互相正交的输入输出。平坦区间总长度由 $2\cdot10\sum_k m(U_k+V_k)/\eta\le80m/\eta$ 控制。非零变化时两个端点的半径都受距离控制。指数和为 $-1/2+1/20+2/5=-1/20$。共轭后的逆范数和两个端点范数均与维度无关。代入次数不超过 $C_0m$ 的多项式后费用 $e^{O(m)}$，足以使用附录 C 的选阶法。
- 第四、五节插值有效。每步用的是预先定义的有符号质量，正头部质量贡献的能量为 $\tau_k\sum|h_w|$，这一项在链长增长时保持可求和性。附录 A 中变动的头参数 $\tau_k r/t$ 使得两类导数代价分别由 $E_j$ 和 $\tau_k E_j$ 状态控制，下界所需的首原子质量仍与 $t$ 无关。指数对称化和方向倍增保留指定的共同计数，任何细分后的符号测试都由条件均值落回单位盒。上界中的 $b$ 必须是有理数，未给出实际可行的最终维数上限。
- 附录 B 新的共同最优与简单谱同时成立的步骤中，我特别复核了公共名概率扰动、稀疏符号变动与闭包。名字重复前的最小非零损失给出相对错配质量的统一代价，所以可先固定这个代价再增加复制次数。改动后行与列的条件翻转概率各有上界，因而只收取错配事件上的变化。利用带符号权重使两个二阶矩矩阵成为恒等，是检验判别式非恒零的一步，最后确实可以取严格正的有理权重。等比分割后中心常数奇异值严格较大，因为符号阵的 Hilbert–Schmidt 范数为一且秩至少为二。未见这些步骤要求任何定量谱间隔。
- [Kim 和 Kirkland 的命题 3.1、3.6](https://arxiv.org/pdf/2304.07868#page=4)已给出奇异子空间内的正交作用与符号翻转判据。[LaRock 和 Lambiotte，定义 1.3](https://arxiv.org/pdf/2506.01479#page=3)已明确区分单侧同现投影与两套 Gram 都相同的问题。[Nikiforov 定理 3](https://arxiv.org/pdf/0912.0336#page=3)是单表割范数与谱范数的直接先例。加权共轭方法可分别对照 [Chen 和 Ortner 引理 2.2](https://arxiv.org/pdf/1505.05541#page=10) 与 [Janas、Naboko 和 Silva 定理 3.1](https://arxiv.org/pdf/1905.04688#page=7)。沿 Gram mates、two-mode projection、star moments、cut norm、overlap 组合检索，没有找到给出本文三次对数和同时保留具名计数、唯一分组、简单谱证明的直接先例。新颖性判断以这一组合为中心。检索无法覆盖所有命名和未发表工作。

## 可复现的有限反例搜索

被审版本按 paper、setting、backward、resolvent、layers、binary、prior、growing、simple、approx 的次序连接十个 TeX 文件，SHA-256 前缀 1ecc4f9b673e。初读版本前缀 407a5640c3c6，复查时主文件和附录 B 已补充分组标签、权重与扰动后精确缩放的解释，结论保持。附录 C 文件单独的前缀 a1fe2dd39858。合成程序在仓库根项目 CPython 3.12.16、NumPy 2.5.5、uv.lock SHA-256 前缀 fbc425c3b208 执行。脚本自足，使用有理数及整数，无训练、留出、随机种子和外部数据。以 333/106 与 22/7 夹住 $\pi$ 检查余弦多项式。

- 6,208 个绝对值上下界比较通过。二乘三的 64 个符号核，每个用同一非均匀概率和有理数偏移，取 $K=8,729$，按 $\alpha/b^2$ 计算整数 $m$。128 次取值得到 $m=3,10,11$ 的次数为 64、48、16。另用正弦倍角的二项式展开构造 $Q,R$，包括矩阵有核的情况。逐个使用 32 对行列纯符号，4,096 个分解、误差、Hölder 和四阶校验组合全部通过。这里检查恒等式和中间界，不要求这个小实验处在渐近反证的参数区间。
- 8 行、4 列二元表忽略行排列有 490,314 个多重集。按带标签物品共同次数分为 421,905 类，23,873 类最优值非常数，最大间距 $4/32$。每类最大、最小收益均通过单侧二阶下界，实际程序还把 $1/\pi^3$ 提高到 $1/31$ 做额外检查。
- 在四乘四带身份二元表中，两边完整直方图均一致的无序相异表对有 12,453 对，含 12,192 对未满足半正则条件的表。双中心化后逐对验证两套 Gram 与逆向作用。1,752 对若把逆向作用直接换成向前一步，就无法通过三步等式。这里验证等式的代数方向，没有要求不可识别的分组收益，完整直方图本来已足以恢复其数值。

在仓库根目录运行以下命令即可复查。

~~~bash
UV_CACHE_DIR=/tmp/ordapprox-cache OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 2,3 uv run --offline --locked --no-sync python -IB -W error - <<'PY'
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement as multisets
from math import comb
from collections import Counter
import numpy as np

# Exact scalar minorant and cancellation at all grid points.
n = 0
for k in range(97):
    x = F(k, 96)
    z = 1-2*x*x
    y0,y1,S = 1,z,F(0)
    for d in range(1,65):
        S += (1-y1)/(4*d*d-1)
        # 333/106 < pi < 22/7
        assert F(28,22)*S >= F(1,8)*min(x,d*x*x)
        assert F(424,333)*S <= x
        y0,y1 = y1,2*z*y1-y0
        n+=1
print("minorant", n)

# Exact entrywise perturbation checks on weighted 2 by 3 kernels.
mu,nu = np.array([F(1,3),F(2,3)]), np.array([F(i,7) for i in (1,2,4)])
def signs(d):
    return [np.array(list(t),dtype=object) for t in product([-1,1],repeat=d)]
fs,gs = signs(2),signs(3)
def gain(A):
    return max(mu@abs(A@(nu*g)) for g in gs)
def adj(A):
    return A.T*mu
def norm2(x,w):
    return w@(x*x)
def resolvent(M,m):
    I=np.array([[F(1),F(0)],[F(0),F(1)]])
    D=I+m*M
    w=np.array([[D[1,1],-D[0,1]],[-D[1,0],D[0,0]]])/(D[0,0]*D[1,1]-D[0,1]*D[1,0])
    # Expand sin((2m+1)z) via imaginary part of (cos z + i sin z)^(2m+1).
    wp,vp=[I],[I]
    for j in range(m+1):
        wp.append(wp[-1]@w)
        vp.append(vp[-1]@(I-w))
    R=sum(wp[0:m+1],0*I)
    Q=wp[m+1]
    for j in range(1,m+1):
        c=F((-1)**j*comb(2*m+1,2*j+1),2*m+1)
        Q=Q+c*(wp[m+1-j]@vp[j])
        R=R-c*(wp[m+1-j]@vp[j-1])
    R=m*(w@R)
    assert np.array_equal(Q+R@M,I)
    return Q,R

def moment(A,t):
    return mu@(A[:,t].prod(axis=1))
alt=np.array([[F(1,3),F(1,2),F(0)],[F(1,2),F(-1,4),F(-1)]])
tau=F(1,2**25)
checks=0
powers=Counter()
for a in signs(6):
    A=a.reshape((2,3))*F(1)
    B=(1-tau)*A+tau*alt
    alpha,b=gain(A),gain(B)
    P,S=A*nu,B*nu
    H=P@adj(A)
    E=H-S@adj(B)
    J=adj(B)@S-adj(A)@P
    M=H/alpha
    u=max(abs(E/mu).max(),abs(J/nu).max())
    zeta=max(abs(moment(A,t)-moment(B,t)) for t in multisets(range(3),4))
    for K in (8,729):
        m=1
        while m**3*b*b<K*alpha:
            m+=1
        assert u*m**3<=alpha and m**3*b*b<=8*K*alpha
        powers[m]+=1
        Q,R=resolvent(M,m)
        for f in fs:
            x=R@f
            h=adj(B)@x
            U=P@h
            W=S@h
            assert mu@abs(x)<=3*m**3
            assert norm2(h,nu)<=6*alpha*m**3+9*u*m**6
            assert abs(E@x).max()<=3*u*m**3
            for g in gs:
                V=P@g
                Z=S@g
                e1=(mu*x)@E@Z
                e2=(nu*h)@J@g
                assert (mu*x)@H@Z==(mu*U)@V+e1+e2
                assert abs(e1)<=3*u*m**3*b
                assert e2*e2<=15*u*u*alpha*m**3
                assert abs((mu*U)@V)**4<=norm2(U,mu)*norm2(U*V,mu)*(mu@abs(V))**2
                assert norm2(U*V,mu)<=norm2(W*Z,mu)+zeta*(nu@abs(h))**2
                checks+=1
print("mixed terms",checks,"m values",sorted(powers.items()))

# All 8-row multisets of 4-bit responses. Counts through order two.
patterns=np.array(list(product((0,1),repeat=4)),dtype=np.int64)
labels=np.array([[1 if (j==0 or j==i) else -1 for j in range(4)] for i in (1,2,3)])
score=patterns@labels.T
basis=np.stack([patterns[:,i]*patterns[:,j] for i,j in multisets(range(4),2)],axis=1)
lo,hi={},{}
total=0
def batch(ids):
    rows=np.array(ids,dtype=np.int64)
    G=basis[rows].sum(1)
    v=np.sort(score[rows],axis=1)
    dv=(v[:,4:,:].sum(1)-v[:,:4,:].sum(1)).max(axis=1)
    for g,x in zip(G.astype(np.uint8),dv,strict=True):
        k=g.tobytes()
        lo[k]=min(lo.get(k,32),int(x))
        hi[k]=max(hi.get(k,0),int(x))
buf=[]
for r in multisets(range(16),8):
    buf.append(r)
    total+=1
    if len(buf)==8192:
        batch(buf)
        buf=[]
if buf: batch(buf)
assert total==comb(23,8)
assert all(lo[k]*31*32>=min(2*hi[k]**2,32*hi[k]) for k in lo)
print("one side",total,len(lo),sum(lo[k]<hi[k] for k in lo),max(hi[k]-lo[k] for k in lo))

# All labeled 4 by 4 tables with exactly matching full histograms on both sides.
from collections import defaultdict
blocks=defaultdict(list)
for rows in product(range(16),repeat=4):
    cols=patterns[list(rows)].T@np.array([8,4,2,1])
    blocks[(tuple(sorted(rows)),tuple(sorted(cols)))].append(rows)
def center(rows):
    x=patterns[list(rows)]
    return 16*x-4*x.sum(0)-4*x.sum(1)[:,None]+x.sum()
ok=irreg=distinct=0
for group in blocks.values():
    for left,right in combinations(group,2):
        a,b=map(center,(left,right))
        l=np.argsort(left,kind="stable")
        r=np.argsort(right,kind="stable")
        p=l[np.argsort(r)]
        assert np.array_equal(a[p],b)
        c=a[np.argsort(p)]
        assert np.array_equal(a@a.T,b@b.T)
        assert np.array_equal(a.T@a,b.T@b)
        assert np.array_equal(a@a.T@b,a@c.T@a)
        ok+=1
        x=patterns[list(left)]
        irreg+=int((x.sum(0)!=2).any() or (x.sum(1)!=2).any())
        if not np.array_equal(a@a.T@b,a@b.T@a):
            distinct+=1
assert ok>=irreg>0 and distinct>0
print("full histograms, irregular, backward needed",ok,irreg,distinct)
PY
~~~
