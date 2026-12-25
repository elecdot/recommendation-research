# 留一目标、精确遗漏项及有限精度反演的独立审阅

2026-12-25 · 委托内数学复核 · [入口与量词](paper.tex) · [精确遗漏项](omission.tex) · [整数格上的反演](lattice.tex) · [随机符号和尾项](masks.tex)

**通过。** 在文中的测量方式下，两个精确极小极大常数均正确。随机改变符号的估计可以消去直接逐格取绝对值多付的对数。结合局部递推和大目录下的平移估计，任意行大小且给出行奇偶均值时，两个上界确实都是 $O(\delta^{3/4}+1/(T\log(e+1/(T\delta))))$，对 $T\ge1$、$0<\delta\le1/4$ 常数统一。还核对了[下界](floor.tex)中 $M^{-2}$ 的试验误差及 $M^{-3/2}$ 的两项决策量。建议明确三点。

- 精确的第二个常数适用于容许随机化的物品决策，并允许用户在表已知后再分组。若要求确定性物品决策，最坏遗憾恰好加倍。对每个相容类直接选在 $u=w/2$ 的最优分法，割线斜率宽度乘以到中点的距离给出 $pw/M$。即使中点不能以给定人数实现，这仍然定义了有效的候选决策。在稿中两端点反例上，任何确定选择都恰好在一边损失 $\tau p/M$。这解释了原论证中随机化的用途。
- [式中积分核](masks.tex)有直接的经典协方差来源，可以用下节四行推导代替算子消元。这里真正需要的新步骤是把相邻位置的差分改写成相隔 $\Theta(\sqrt M)$ 的两个询问与一组代价受控的剩余项，并把这些询问实现为合规的留一测量。
- 这些测量是每个目标、所有参数、逐点绝对误差受限的归一化函数。符号平均本身是允许的有限线性组合，可以有很多项。结论没有给出高效的训练程序、真实日志的行为解释或零额外数据时对某个已拟合参数的一般保证。

受审版本的 SHA-256 前缀分别为 paper.tex 8d7ef316b189，omission.tex a641ce5d9399，lattice.tex 3903e3890243，masks.tex a2baea60d329，floor.tex 291cefb34d81，smooth.tex e6ba4f8fdc83。核查聚焦前述定理、证明片段和相关先例。未用真实问卷或个人记录。

## 精确的两个常数

[Barak 等定理 4、5](https://www.boazbarak.org/Papers/privacy.pdf#page=5)已在二元列联表上给出边际算子与立方体 Fourier 基的关系。除了最高阶的每一项都能从某个真子集的边际读出，所以整套真子集分布只遗漏全奇偶项。还可直接检查，任何相容频数的差在每一条立方体边上相加都是零，确定一个点的差值即确定其余各点。这是熟知的线性代数。仅凭这个事实尚算不出以下两种损失有多大。

在 $M=2m\ge4$、已知人数下，所有相容行频数落在同一条线上。给定一套相容整数频数，在一类奇偶点全加一、另一类全减一，仍保持所有真子集边际。允许的步数由非负性截出一段离散区间。取两端点的逐项最小值就得到原稿的 $\nu$。反过来，若读数来自精确逻辑损失，偶部在零点的正偶阶系数非零。任何奇数大小的非空真子集都可以在混合偏导中重复一个指标，幂次约化后取到同一项。目标项只用到两件物品。这里必须能选择子集外的预测目标，且 $M>2$。

取平衡标号 $y$。令 $R_y=\sum_j y_j X_j$。与各个 $y$ 相应的位翻转在均匀立方体上保持均匀性，故 $R_y+m$ 为 $\operatorname{Bin}(M,1/2)$，原奇偶为 $(-1)^{R_y}$。对中心 $c$ 的绝对离差按最后两位的奇偶加权求平均，二阶差仅在其余位中恰有 $m+c-1$ 个正位时有贡献。得到原稿的 $(-1)^{c+1}2^{1-M}\binom{M-2}{m+c-1}$。奇偶两类条件均值之差另有因子二。最大负斜率的绝对值来自 $c=0$，最大正斜率来自 $c=\pm1$。对所有物品分法与中心的统一割线界能依次经过极小和极大。均匀两奇偶半部在每套分法都以零为中位数，且各有 $2^{M-1}$ 行，确实能逼到绝对估值误差的上界 $p/(2(M-1))$。

决策层要保留中位数从何时开始一致。令偶类质量为 $s$，总可变质量为 $\tau$。可变部分在零上方和零下方的质量各为 $\tau/2-sp$。加上至多 $1-\tau$ 的不变部分，在 $sp\ge(1-\tau)/2$ 时都不超过一半。所有分法随后具有同一斜率。遗憾只在长度 $w=\min(\tau,(1-\tau)/(2p))$ 的区间内变化。这个长度对 $\tau$ 的极大值在 $\tau=1/(1+2p)$ 取得。

任一相容人群上的先验诱导截短坐标 $U$。策略可从先验独立抽另一个 $U'$，并采用它的最优动作。最优值的均值相同，故只需控制给定该动作时从 $U$ 到 $U'$ 的单个差值。两种符号用上下两个割线界，合起来是斜率宽度 $2p/M$ 乘以 $\mathbb E(U'-U)_+$。后者等于区间内分布函数乘其补的积分，至多 $w/4$。这里对每个先验都存在一个相应策略，有限极小极大定理保证也有一项对所有相容人群都足够的随机策略。先验没有成为给定信息。

反例集中在前两坐标的共同质量恰为 $2\tau p$。共同质量在两符号相同且中心为一时的离差总和为 $\tau p/2$，在两符号相反且中心为零时为 $3\tau p/2$。同号时低于一的质量为 $\tau/2+sp\le1/2$，高于一的质量至多 $\tau/2+\tau p/2\le1/2$，异号时关于零对称。中点处均匀部分把零中心改为一中心恰好多出 $\tau p$，正好抵消。这两类纯动作就已覆盖了全部平分。两端点的最优动作相反，取错损失同为 $\tau p/M$。等概率混合与等概率对手分别给出上、下界，最小最坏期望遗憾恰为 $p/[2M(1+2p)]$。

## 格点、删一与变换

### 从软绝对值到有限个精确格点

固定被去掉的物品 $j$ 和其余物品上的任意符号。正符号计数 $L$ 与 $l$ 的差除以 $M$ 的系数绝对和是 $(M-1)/M$，截距绝对值至多 $(M-1)/M$。即使在两个边界位置再按 $1/M$ 改动截距，仍在允许的闭区间。取两参数值的半和，不放大绝对读数误差。取只含截距的相反参数之半差可得到每件物品的符号均值，进而得到 $\mathbb E L/M$ 到 $O(\delta)$。每一项的量词都是单独目标。

设 $n=M-1$，$\lambda=T/M$，$f(k)=\log(2\cosh(\lambda k))/\lambda$。$p_k=\Delta^2 f(k)/2$ 为对称概率，可由两端斜率和二阶差直接求和。有限指数尾保证第一绝对矩存在，$f(l)-\sum p_k|l-k|$ 是在两端都趋于零的离散仿射函数，故恒为零。整数格 \(0\le h\le n\) 上也可直接定义
$$
 R_l(h)=f(h-l)-\sum_{k=1}^{n-1}p_{l-k}|h-k|.
$$
在 $1\le h<n$ 其中心二阶差为零，因此由 $R_l(0),R_l(n)$ 即可线性插值。斜率绝对值不超过一，因为留下的每个尾项都是绝对值函数的非负倍数，倍数合计至多一。这给出有限尾项的特别简单实现。取均值再除以 $M$，$R_l$ 的贡献只依赖已测的 $\mathbb E L/M$。

离散二阶差是帐篷函数与 $f''$ 的卷积在整数点的采样。采用 $e^{\mathrm i \xi x}$ 变换，$f''/2$ 代入 $s=e^{2\lambda x}$ 正好得到 $ds/(1+s)^2$，相位为 $s^{\mathrm i \xi/(2\lambda)}$。两个 Fourier 变换同为非负实数。周期化时所有项非负，在 $|\theta|\le\pi$ 上只留未移频的项即有
$$
 \widehat p(\theta)\ \ge\ (4/\pi^2)\exp[-\pi^2/(2\lambda)] .
$$
这里用 $\sinh x\le x e^x$。此估计对任意有限主子矩阵都给出二范数逆界。逐行直接从二范数走到一范数会多出维数因子。原稿使用位置对角阵 $D$，交换子的范数至多 $\sum |k|p_k=(\log2)/\lambda$。再由 $[D,P^{-1}]=-P^{-1}[D,P]P^{-1}$ 及离散权重 $(1+|i-j|^2)^{-1}$ 可和，行和界不再含维数。逆的求导规则及用它控制逆范数已有[Gröchenig 与 Klotz 命题 2.2 和推论 2.3](https://arxiv.org/pdf/1211.2974#page=5)等先例。这里的组合还要用到特定格点损失给出的正频谱下界和首矩。

### 从删一计数到完整计数

给定 $K=k$，删去一个均匀位置后剩 $k-1,k$，概率为 $k/M,1-k/M$。由此得到原稿两个公式。删一比例的条件均值为 $k/M$，在 $k\ne h$ 时两种可能结果都位于 $h/M$ 同侧，绝对值不会引入误差。在 $k=h$ 时，条件的两份误差恰好各为 $h(M-h)/(M^2(M-1))$。原点概率只在这里需要额外估计。分段线性插值对作为中心的 $h(M-1)/M$ 成立，因为 $L$ 取整数值，得到 $\mathbb E|L/(M-1)-h/M|$ 时还有界比例 $M/(M-1)$。

局部逆中，若 $h\le M/2$，按 $l=h,\ldots,h+d-1$ 展开，分母至少为 $M/2-\sqrt M+1$。每个累乘系数至多 $\exp(Cd^2/M)$，且 $h+d\le M$。连续 $d$ 种截断末项对应互异点概率，平均后只损失 $O(1/d)$。$h>M/2$ 可反射全部符号。没有将 $1/d$ 误计成更小的独立抽样误差。

全局逆令 $P_k=\Pr(\operatorname{Bin}(M,1/2)=k)$，$b_l=\Pr(\operatorname{Bin}(M-1,1/2)=l)$，$A_l=\sum_{k\le l}P_k$。$g_k=(-1)^k\pi_k/P_k$ 的邻差为 $2(-1)^l r_l/b_l$。以 $P_k$ 权重平均 $g_h-g_k$，左边得到 $g_h-\bar g$，右边第 $l$ 条边系数正好是 $\mathbf1_{\{l\ge h\}}-A_l$ 乘上该邻差。若给出的是原始行奇偶，须乘 $(-1)^{M/2}$ 才是 $\bar g$。改变测试符号后在计数为 $j$ 处乘 $(-1)^j\prod_i \xi_i$，逐字满足它等于原计数的奇偶。所有变换的系数均按真实掩码概率归一化。由此取均值不放大一致误差，不需要假设报告值在掩码上随机或连续。

### 协方差是积分核的直接来源

[Bobkov、Götze 与 Houdré，Bernoulli 2001，第 446 页定理 3.1](https://www-users.cse.umn.edu/~bobko001/papers/2001_Bernoulli_BGH.pdf#page=8)给出立方体上两个函数的协方差表示。取两个门槛指示函数正好给出这里的格林核，以下也可直接自证。

取 $M$ 个独立的相关符号对。每对的联合律为 $\Pr(X_i=x,Y_i=y)=(1+sxy)/4$。令 $H(s)$ 是第一列正数至多 $l$ 且第二列正数至多 $j$ 的概率。对各点概率乘积求导。第 $i$ 个因子的贡献为 $1/4$ 乘以余下两列正数恰为 $l,j$ 的概率，因为沿被去掉的那一位，每个指示函数的差仅在门槛处非零。余下 $M-1$ 位的第一列计数律为 $b$，第二列给定第一列相当于乘独立均值 $s$ 的符号。故
$$
       H'(s)=M b_l P_s(l,j)/4,\qquad
       H(1)-H(0)=A_{\min(l,j)}-A_l A_j .
$$
积分就得到 $b_lG(l,j)=4 A_{\min(l,j)}(1-A_{\max(l,j)})/M$。和原稿的离散算子推导完全一致。单独把这个格林核当成首创会低估先例。

### 为什么需要替换两条长尾

以中心 $h=M/2$ 为例，原直接系数 $D_h$ 的一范数确有 $\Theta(\sqrt M\log M)$ 量级。设 $l=M/2-d$，$\sqrt M\le d\le M/4$。此时
$$
 |D_h(l)|=\frac{2P_h A_l}{b_l}\asymp \frac{\sqrt M}d .
$$
理由是 $P_h\asymp M^{-1/2}$，$b_l/P_l=2(M-l)/M$ 在一与二之间，且 $A_l/P_l\asymp M/d$。最后一步把左尾写成 $\sum_{r\ge0}P_{l-r}/P_l$。相邻比至多 $e^{-c d/M}$ 给出上界。对 $0\le r\le M/(8d)$，每个累乘相邻比的对数下界为 $-C d/M$，故所取每项至少为一个绝对正常数，得到下界。中心宽 $O(\sqrt M)$ 的区间每项有界。其余更远左尾仍适用相邻比给出的上界。右半由对称性处理。以上是对一组特定反演系数的判断，不能由此推出只看 $r$ 的全部方法一定多付这个对数。

取 $j_\pm=\lfloor M/2\pm\sqrt M\rfloor$，$\Pr(j_-<K_{\rm bin}\le j_+)\ge3/4$。小数取整未破坏 Chebyshev 界，因为落在外侧的整数至少偏离 $\sqrt M$。用 $c_h=MP_h/(2(A_{j_+}-A_{j_-}))$ 乘两列 $G$ 的差，恰好在两端重现原来的 $D_h$，而且 $c_h=O(\sqrt M)$。中间宽 $O(\sqrt M)$ 的区间内 $b_l\gtrsim M^{-1/2}$，每项有界。若 $h$ 更偏，额外段的余项至多常数倍 $P_h/b_l$，从 $l$ 向 $h$ 的二项比例给出离散高斯可和界。两个核询问与剩余直接询问的合计代价为 $O(\sqrt M)$。这里体现的是拥有其他符号方向读数的用处。

## 统一精度及边界

令 $E=C\delta e^{CM/T}$。两类局部读数均给出所有删一计数的点概率至多 $2ME$ 的误差。用全局估计、局部估计或只忽略条件修正项，取三者代价较小者。带上条件修正的因子 $1/M$，单个中心的误差为
$$
           O(E+\min(\sqrt M E,\sqrt{E/M},1/M)).
$$
局部估计只需在 $M^{-2}\le E<1/M$ 使用，故 $d=\lfloor(ME)^{-1/2}\rfloor$ 确在允许范围。缺少奇偶均值时设它为零，新增误差为 $O(P_h/M)=O(M^{-3/2})$。若奇偶均值也只知到 $\delta$，新增项相应再乘 $\delta$。这些操作对所有 $y,h$ 一致，不引入维数相关的并集因子。取中位数和最大值保留误差界，按估计值选动作的遗憾至多误差的两倍。

写 $H=\log(e+1/(T\delta))$。若 $M\le T$，$E=O(\delta)$，取前两项的几何平均得 $E^{3/4}$。若 $T<M<cTH$，选 $c$ 小到 $Cc\le1/2$ 且 $H>1/c$。于是 $E\lesssim e^{H/2}/(T(e^H-e))\lesssim1/(TH^2)$。此时 $\sqrt{E/M}\lesssim 1/(TH)$。若 $M\ge cTH$，删一个变量带来的单个绝对离差变化不超过 $1/M$，平移法只需 $\lvert c_{\rm center}\rvert\le1/2$，加平移后仍在允许区间。[平移引理](smooth.tex)对 $T\delta$ 小时选取小常数乘 $H$ 的次数，$T\delta$ 较大时用原函数，得到所需上界。若在[梯度路线](gradient.tex)用同一有限逆处理卷积后的点概率，积分中只需估计有界单调的真函数。对误差任意的报告取有限节点，不对其作可测性假设。此时进入变号步骤的是 $O(\delta e^{CM/T})$，没有二阶差的因子 $M$。

[高精度下界](floor.tex)所用的 $\delta^{3/4}$ 机制与上述上界相符。改变二次密度后剩余频次恰在 $M-2$，正交掉线性目标交叉项。删一后留下符号乘积与一次和的乘积。按最小的两个系数作双差，其余部分落入窄区间时，用两次相反的指数倾斜和反链估计，得到 $O(1/M)$。乘上删一密度中的 $1/M$ 就给出 $O(M^{-2})$ 的一致目标误差。绝对值目标的互补二次 Fourier 系数在平衡标签下符号为正。取两位差分后留下 $M-2$ 个总和为零的位，给定此事件任意两位的乘积期望为 $-1/(M-3)$，与反转标签后的另一符号抵消。进而一个决策比较的平均遗憾为 $\rho/[6(M-3)]$，另一对输入的最优值差为 $\rho/[4(M-3)]$，其中 $\rho=2^{2-M}\binom{M-2}{M/2-1}$。令 $M$ 为合适的 $4$ 的倍数且量级 $\delta^{-1/2}$。此例给出对全部有限维数取最坏情况的下界，不能解释为在任意指定小目录上都要付同样的代价。

先例检索围绕 Fourier 边际、所有真子集、二项删一、Ehrenfest 预解式、离散协方差、卷积逆与位置交换子等词，未查到同时给出这两个精确常数或上述留一精度曲线的直接结论。[独立的损失先例综述](../orders/referee-loss-prior.md)另列识别矩和多项式逼近的近邻。定向检索不确立首发地位。

## 可重放核验

全部采用合成表或有理模型，未训练、未留出，无随机种子或真实数据。根项目 CPython 3.12.16 标准库，锁文件 SHA-256 前缀 fbc425c3b208。下方 Python 源码 SHA-256 前缀 199921ad6f15，含末尾一个换行。所有测试使用整数和有理数，断言失败即停止。结果如下。

- 对四件物品和 $8,10,12,14$ 人，枚举全部 58,277 个有多种可能行多重集的相容类。非空的两个相异整数解至少要各自容纳八个奇偶行，因此在这些尺寸下，只需枚举多出的共同部分，且每类刚好两种行多重集。直接排序算每个最优用户值，对两个世界上的先验概率穷举端点和交点。随机和确定上界均通过。另在偶数目录 $M=4,6,\ldots,12$ 的下界见证上检查 636 个互补等价类中的全部整数混合点。
- 在偶数 $M=2,4,\ldots,40$ 上先对每种掩码按翻转个数直接积分，再按正负位置分别翻了几个计算转移，核对 11,480 项格林核和 12,340 个完整计数点质量与中心的组合，包括变号反演与删一绝对离差。每个 $h$ 的 $2|c_h|+\sum_l |R_h(l)|$ 在检查范围内均不超过 $8\sqrt M$。
- 格点反演使用 $\lambda=\log(1+1/r)$，$r=1,2,4,8$，$M=4,8,16,24,32$ 且 $M>r$。用 $2\operatorname{arctanh}(x/(2+x))$ 的有理级数及明确尾项将每个 $f(k)$ 夹在分母为 $2^{116}$ 的数上下一个单位内。每个 $p_k$ 误差至多两个单位。对中点矩阵先扣去 $2^{-8(r+1)-2}$ 及行误差之和，再以无分母消元检查正定。另以精确有理逆和后验误差界检查真逆行和小于 $2^{8(r+1)+2}$。共检查 7,008 项有限端点公式及 6,436 项逆与交换子条目。有限核验不代替普遍证明。

在仓库根运行

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 6,7 uv run --locked --offline python -B -W error - <<'PY'
"""Independent synthetic checks for the target-excluding inverse."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt
from sys import version

assert __debug__
print(version.split()[0])


def odd(x):
    return -1 if x % 2 else 1


def halves(m):
    return [sum(1 << j for j in group)
            for group in combinations(range(m), m // 2) if 0 in group]


def score(rows, group):
    a = sorted(2 * (group & x).bit_count() - x.bit_count() for x in rows)
    return sum(a[len(rows)//2:]) - sum(a[:len(rows)//2])


def game2(u, v):
    # Upper bound by the best pure action. Solve the two-prior dual exactly.
    lines = [(max(u)-a, max(v)-b) for a,b in zip(u,v)]
    tests = [Q(0), Q(1)]
    for (a,b),(c,d) in combinations(lines, 2):
        if b-a != d-c:
            t = Q(c-a, b-a-d+c)
            if 0<t<1:
                tests.append(t)
    value = max(min(a+(b-a)*t for a,b in lines) for t in tests)
    return value, min(max(a,b) for a,b in lines)


# All non-singleton proper-margin classes on 4 items at N=8,10,12,14.
# A difference vector alternates on every edge of the 4-cube.
# Thus these populations have exactly two possible row multisets per class.
e0,e1 = [[x for x in range(16) if x.bit_count()%2 == u] for u in range(2)]
classes = compares = 0
for n in range(8,16,2):
    for extra in combinations_with_replacement(range(16), n-8):
        left = [score(e0+list(extra), y) for y in halves(4)]
        right = [score(e1+list(extra), y) for y in halves(4)]
        v = Q(abs(max(left)-max(right)),8*n)
        a,b = game2(left,right)
        assert v<=Q(1,16) and a<=Q(3*n,28) and b<=Q(3*n,14)
        classes += 1
print("classes",classes)

for m in range(4,14,2):
    p = Q(comb(m,m//2),2**m)
    a = p*m/(2*(m-1))
    words = [[x for x in range(2**m) if x.bit_count()%2 == i] for i in range(2)]
    C = comb(m,m//2)
    other = [1]*(3*C)+[2]*(3*C)+[3]*(2*C)
    n = len(other)+8*len(words[0])
    for j in range(m):
        assert Counter(x | (1<<j) for x in words[0]) == Counter(x | (1<<j) for x in words[1])
    # Parity coefficient against every integer center, computed directly.
    for c in range(-m//2,m//2+1):
        out = sum(odd(t-m//2)*abs(t-m//2-c)*comb(m,t) for t in range(m+1))
        assert out==odd(c+1)*2*(comb(m-2,m//2+c-1) if c>-m//2 else 0)
    cols = {1:None,-1:None}
    for y in halves(m):
        assert Q(abs(score(words[0],y)-score(words[1],y)),2*m*len(words[0]))==a/m
        # Score all nine *actual* multisets by sorted duplicate rows.
        s = tuple(score(other+words[0]*k+words[1]*(8-k),y) for k in range(9))
        i=1 if y&2 else -1
        if cols[i] is None:
            cols[i]=s
        assert cols[i]==s
        compares += 1
    u,v=cols.values()
    assert all((x<=y)==(k<=4) for k,(x,y) in enumerate(zip(u,v)))
    a1,b1=game2([u[0],v[0]],[u[-1],v[-1]])
    assert a1/(n*m)==p/(2*m*(1+2*p)) and 2*a1==b1
    assert all(abs(x-y)<=b1 for x,y in zip(u,v))
print("action classes",compares)
from fractions import Fraction as Q
from math import comb,isqrt
def odd(i):
    return -1 if i%2 else 1

def flip_probability(n,d):
    # Integral in s of ((1-s)/2)^d ((1+s)/2)^(n-d), term by term.
    return sum(Q(odd(i)*comb(d,i)*comb(n-d,j),2**n*(i+j+1))
               for i in range(d+1) for j in range(n-d+1))

def law(n,l,p):
    g = [Q(0)]*(n+1)
    for i in range(l+1):
        for j in range(n-l+1):
            k = l-i+j
            w = p[i+j]*comb(l,i)*comb(n-l,j)
            assert odd(k)*odd(i+j)==odd(l)
            g[k]+=w
    assert sum(g)==1
    return g

checked=greens=0
for m in range(2,42,2):
    n=m-1
    p=[flip_probability(n,d) for d in range(n+1)]
    G=[law(n,l,p) for l in range(m)]
    P=[Q(comb(m,j),2**m) for j in range(m+1)]
    b=[Q(comb(n,j),2**n) for j in range(m)]
    A=[sum(P[:j+1]) for j in range(m)]
    for i in range(m):
        for j in range(m):
            assert m*b[i]*G[i][j]==4*A[min(i,j)]*(1-A[max(i,j)])
            greens+=1
    if m>=16:
        j0=m//2-isqrt(m-1)-1
        j1=m//2+isqrt(m)
        assert A[j1]-A[j0]>=Q(3,4)
    for h in range(m+1):
        D=[2*P[h]*(int(l>=h)-A[l])/b[l] for l in range(m)]
        c= m*P[h]/(2*(A[j1]-A[j0])) if m>=16 else 0
        R=[D[l]-c*(G[l][j1]-G[l][j0]) for l in range(m)] if c else D
        assert (2*abs(c)+sum(map(abs,R)))**2<=64*m
        for k in range(m+1):
            # Give the full count deterministic value k.
            r=[Q((m-k)*int(l==k)+k*int(l+1==k),m) for l in range(m)]
            q=[odd(l)*v for l,v in enumerate(r)]
            value=P[h]*odd(k)+sum(a*b for a,b in zip(q,R))
            if c:
                value+=c*sum(v*(row[j1]-row[j0]) for v,row in zip(q,G))
            assert value==odd(h)*int(h==k)
            left=sum(v*abs(Q(l,n)-Q(h,m)) for l,v in enumerate(r))
            assert left==Q(abs(k-h),m)+Q(2*h*(m-h)*int(h==k),m*m*n)
            checked+=1
print("Green, unit inputs",greens,checked)
from fractions import Fraction as Q
from math import floor

D=2**116

def log1p(x):
    t=x/(2+x)
    y=t*t
    assert 0<t<=Q(1,3)
    a=sum(2*t*y**k/(2*k+1) for k in range(44))
    return a,a+2*t*y**44/(89*(1-y))

def dyad(r,k):
    c,d=log1p(Q(1,r))
    a,b=log1p(Q(r,r+1)**(2*k))
    t=floor(D*a/d+Q(1,2))
    assert abs(D*a/d-t)<=1 and abs(D*b/c-t)<=1
    return k*D+t

def spd(t):
    a=[r.copy() for r in t]
    d=1
    for i,row in enumerate(a):
        assert row[i]>0
        for v in a[i+1:]:
            for j in range(i+1,len(a)):
                num=v[j]*row[i]-v[i]*row[j]
                assert num%d==0
                v[j]=num//d
        d=row[i]

def inverse(t):
    n=len(t)
    a=[[Q(x,2*D) for x in t[i]]+[Q(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        a[i]=[x/a[i][i] for x in a[i]]
        for j in range(n):
            if i!=j:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return [row[n:] for row in a]

def norm(a):
    return max(sum(map(abs,row)) for row in a)

ops=checks=0
for r in (1,2,4,8):
    f=[dyad(r,i) for i in range(32)]
    p=[f[abs(i-1)]-2*f[i]+f[i+1] for i in range(31)]
    for M in (4,8,16,24,32):
        if M<=r: continue
        n=M-1
        I=range(1,n)
        S=2**(8*(r+1)+2)
        K=[[p[abs(i-j)] for j in I] for i in I]
        P=[[p[abs(i-j)]-(2*D//S+4*(n-1))*int(i==j) for j in I] for i in I]
        spd(P)
        a=inverse(K)
        # Norm of exact inverse bounded using a posteriori interval residual.
        err=norm(a)*Q(2*(n-1),D)
        assert err<1 and norm(a)/(1-err)<S
        for i in I:
            # Clear all dyadic denominators in the finite endpoint formula.
            y=[2*f[abs(i-k)]-sum(abs(k-j)*p[abs(i-j)] for j in I) for k in range(n+1)]
            assert abs(y[-1]-y[0])<=2*n*D
            assert all(n*x==(n-k)*y[0]+k*y[n] for k,x in enumerate(y))
            for k in range(n+1): checks+=1
            for j in I:
                assert sum(t*u for t,u in zip(a[i-1],K[j-1]))==2*D*int(i==j)
                # The inverse commutator identity, checked in entries.
                assert sum(t*k*u for t,k,u in zip(a[i-1],I,K[j-1]))-sum(t*j*u for t,u in zip(a[i-1],K[j-1])) == -sum((i-k)*t*u for t,k,u in zip(a[i-1],I,K[j-1]))
                ops+=1
print("lattice, commutators",checks,ops)
PY
~~~
