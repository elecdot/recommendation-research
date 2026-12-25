# 温度、截距、梯度和留一代价的独立复核

2026-12-25（UTC+8） · 委托内证明审阅 · [温度稿](../orders/temperature.md) e2f71f0fae9a · [先例与低逆温度稿](../orders/referee-loss-prior.md) ee8213f9cfd6 · [异质行下界](floor.tex) 291cefb34d81

**结论通过。** 在完整二元表、固定被预测项不进入自己的输入、每个目标和每组允许参数均可独立读取、每次允许确定性加性误差的约定下，未发现会推翻这些下界或精度曲线的错误。下文另查了成稿中与上述结论直接相关的改写。不同计量单位或额外条件下的风险不能从同一个式子直接读出。

## 需要明确的边界

1. [正文提要](paper.tex)中有界斜率凸函数的说法，应明确为与目标取值无关的凸函数 $f(z)$，可加上在每个目标类别内对分数仿射的项。若允许任意依赖目标类别的凸函数，[下界例](floor.tex)未必隐藏得住。具体地，在该文两正交方向的构造里，令 $u$ 是第一方向。对目标 $j$，输入权重取 $u_i/M$（$i\ne j$），截距参数 $c=-u_j/M$。测量 $X_j\,|w^\top X-c|$ 时，在 $X_j=1$ 的事件上读到的正是完整的 $|u^\top X|/M$。补集对称性及 $u$ 平衡给出
   $$
      \mathbb E_e X_j\,|w^\top X-c|
        =\tfrac12\mathbb E_e |u^\top X|/M.
   $$
   两世界的差为 $\rho/[2(a+2)(M-3)]$，量级 $M^{-3/2}$，大于所需的 $O(M^{-2})$。这个反例只限制额外推广。已声明的 logistic 测量不包含该项。
2. [温度稿第 6 节](../orders/temperature.md)在预测 $j$ 时，梯度能读到 $\mathbb E X_\ell\tanh(TU)$ 只对可用特征 $\ell\ne j$ 成立。[成稿](gradient.tex)已经写明。温度稿的固定零截距反例不允许再读截距导数。第 9 节的单个正偏置是在 $T=1$ 且预测输入为中心化符号时的函数值命题，不能直接以相同论证覆盖梯度或任意温度。
3. [整数铰链](lattice.tex)中的截距一词如按加到线性分数上的常数理解，原文正确。若按论文的参数 $c$ 写，$w^\top X-c=(L-l)/M$ 对应 $c=(l-\#\{i:v_i=-1\})/M$。两端仍能在允许范围内再变动 $1/M$。
4. 共同大小的假设指**所有行恰好有相同数量的肯定**。只给异质人群的每行大小，但不能据此分层取得损失，仍允许第 4 节的反例。对共同大小类取最坏情形时包括半数物品为肯定的情形。不要把下界逐一套到任意预先指定的共同大小，例如全零行不会有决策遗憾。

## 1. 仅读函数值

设 $f(u)=\log(2\cosh u)$，$\Phi_T(u)=f(Tu)/T$。当 $T\ge1,\ 0<\delta\le1/4$，完整平移族与共同大小类的留一族都给出
$$
        \Theta\!\left(\delta+\frac1{T\log(e+1/(T\delta))}\right).
$$
两项风险分别为估计最佳提升的绝对误差、先选物品半边再允许用户作最优分配的遗憾。分母中的 $T\delta$ 来自先乘以 $T$ 还原 $f$ 的单位。两项下界可由不同的表对支持。

**平移。** 以 $W=\tanh U$ 改写绝对值的恒等式精确。$a=1/256$ 时，$s=\operatorname{arctanh}(az)$ 的平移远在允许区间以内。插值数据中两个相减的值各有误差，用对数加法公式后至多 $2\epsilon$。在 $2m+1$ 个余弦节点上，离散余弦正交给出各系数不超过两倍数据最大幅度。换幂基的总损失不超过 $3^{2m+1}$，恢复 $m$ 次矩时再付至多 $m a^{-m}$。对 $h(x)=\log((1+|x|)/2)$，$h(\cos\theta)$ 在半周期内分两段，连续、两段二阶导数均可积且中点只有有界导数跳跃，故余弦系数为 $O(k^{-2})$。第二次换基花费 $O(3^m)$，总余项 $O(m(27a)^m)$ 可被 $O(1/m)$ 吸收。各高度一起取中位数极小和物品极大不会增加统一估值误差，按估计值选分法最多付两倍。

**只缩放原仿射分数。** 第 3 节的 $B_j$ 在右半平面内只有一个零点，逐个除去因子时可在单位圆盘用 Schwarz 引理，任意有限次除法后仍保持原来的上确界控制。复延拓时，对 $x\ge0$，$1+\exp(-2zx)$ 在 $\Re z>0$ 具有严格正的实部，故主对数解析。$|\Im H_0|\le\pi$ 保证 $|2\pi\mathrm i+H_0|\ge \max(\pi,|H_0|)$，实际用到的是这个界，无需假设 $H_0$ 的实部统一有界。插值校正在 $m$ 个节点上逐项精确，且 $A=10^4$ 给出 $1/100$ 以内的全局幅度。任何一个节点均强制 $b\le2$。若 $b>0$，在实点 $4/b\ge2$，$|Q|\ge(4-\log2)/(10(2\pi+\log2))>1/25$，而所有零因子的积至多 $\exp(-mb/4)$。所以 $b\le16/m$ 足够。对于两个与报告相容的输入，在这些节点的差应使用 $2T\delta$。这一部分只证明相容类内直径小，使用任意相容表需要允许不限计算。

**较小与较大的逆温度。** [平移稿](../orders/referee-loss-prior.md)覆盖 $0<T<1$。其 $s_T=\log(e/T)$、$H=1+\log_+(1/(T\delta))$ 下，误差为 $\Theta(\min\{1,\delta+s_T/H\})$。上界令 $\rho=\tanh T$，则 $\log(32/\rho^2)\asymp s_T$ 且 $\rho/T\le1$。在标准化区间 $[-1,1]$ 上用 $W=\tanh(T(Z-c))/\rho$，平移量仍满足 $|v|/T<1/2$。两次换基的总截断费用至多常数倍的 $n[3^{5/4}(\rho^2/32)^{3/4}]^n$。若选出的 $n<8$，低逆温度区间的目标上界本来就大于一个绝对正常数。高逆温度区间的同一分支则应使用未平移的读数。下界移至宽度 $\operatorname{arsinh}(1/(2T))\asymp s_T$，$T<1$ 时抵消前因子 $1+1/T$ 需要 $e^{-H}\lesssim T\delta$，成立。$T\delta\ge1$ 的高温区间可以直接改取次数约为 $1/\delta$。这里比较的是完整平移目标以及共同大小的留一推论。

## 2. 梯度与温度相关的下界

[原推导第 4、6 节](../orders/temperature.md)把 $t\in[1,T]$ 固定，$q(u)=\Phi_t(\cos u-c)$。在 $|\Im u|\le1/(4t)$ 上，$|\Im(t(\cos u-c))|<1/2$，双曲余弦实部始终为正。二阶导数中的关键积分是
$$
 t\int_0^{2\pi}|\sin x|\operatorname{sech}^2
              (t(\cos x\cosh v-c))\,dx \le 4/\cosh v.
$$
这是将两个半周期分别积分的结果，与 $c$ 无关。复平移后 $|\sin(x+\mathrm i v)|^2=\sin^2x+\sinh^2v$，多出的项只付 $O(1/t)$。对 $\tanh$ 只需一阶导数，$|\sin(x+\mathrm i v)|\le|\sin x|+O(1/t)$，故另一积分仍为 $O(1)$。分别得到截断误差 $C e^{-D/(4t)}/D$ 和 $C(t/D)e^{-D/(4t)}$。对前者仅用解析带的宽度而丢掉 $1/D$ 会破坏联合量级。对后者，乘一个输入特征要把总次数提高到 $D+1$，稿中已包含。配平的两侧联合分布例见[估值](../orders/precision-lower.tex)和[决策](../orders/decision.tex)，完整转置目标也能同时比较。测量下限中的 $\delta$ 项使用[整行平移](../orders/precision-error.tex)或单字母例，完整行律的 $\ell_1$ 差不超过 $2/n$。平移造成的常数项和目标均值项相等，故即使给出无界截距的函数值，也只需用有界的剩余变化。

第 6 节中，对相反参数的梯度作半差，得到软绝对值项的梯度。按射线积分时，导数为 $\mathbb E U\tanh(rTU)$，从零单调增加到不超过二。对精确导数的等距积分误差为 $O(\delta)$，对读数的误差直接用方向一范数不超过二，未假定噪声随 $r$ 连续或独立。求校正项时 $\tanh$ 加法公式的分母至少为 $1-a^2$，读数误差以 $\delta$ 进入插值。除以 $T$ 后得到 $\delta+1/(T\log(e+1/\delta))$。这与值报告的归一化不同，不能将梯度理解成对 $Tw,Tc$ 的导数。

[成稿的梯度段](gradient.tex) ef0963a83ad2 还考虑给出奇偶均值的异质行。在已给[整数格反演](lattice.tex)和[符号变换估计](masks.tex)的前提下，我核对了该段的传递。$p_k$ 正好等于两段 $\tanh$ 积分的半差。在 $l=0,M-1$，截距的绝对值至多 $(M-1)/M$，尚有 $1/M$ 余量。通过所有截距导数得到的是卷积后每个概率本身，误差不带二阶差分的 $M$。因而在 $M<c_0 T G$ 的分支，只需付 $C\delta e^{CM/T}/\sqrt M$，其中 $G=\log(e+1/\delta)$。若 $M\le T$，此项为 $O(\delta)$。否则可取 $Cc_0\le1/4$，由 $\delta^{1/4}\sqrt G=O(1)$ 得到所需界。此处核对梯度接口的应用，两个反演引理另有专项审阅。

[成稿的短字表](analytic.tex) 29d0365e7427 只用于物品方向的下界。换为另一版本时，涉及至多 $D$ 个物品的偶次积若有变化，必留下奇数个普通字母，次数不超过 $D-1$，正是零矩条件。$B=1$ 时，从全正改为任一候选，第一组损失至少 $(L+1-s-u)/2$，因 $s+u\ge-1,L\ge2$，而第二组至多增加 $L+1-s-u$。$B$ 公平时，固定 $u$ 并把普通标号全取正，第一组的增量至少 $(1-1/L)(L-s)$。由 $\theta\le1/4$，两种情形均能严格支配非平凡变动。正号字母和至少为二，使第二组的最后一位选择始终线性地依赖版本。这个有限字表证明的量级与最初的双侧证明相同，但不能直接套用原稿中估值下界允许任意转置查询的条件。

## 3. 中心化后固定偏置

**无偏置。** 整行反号时目标和预测分数同时反号，损失和全部允许的权重梯度不变。我独立按位枚举[两个例子](bias.tex)，先将行和列各自按整体反号取等价类，再检查频数。16 阶方表的两项最佳增益是 $3/16,11/64$，两侧最佳标签兼容。32 行 10 列的两项都是 $3/16$，同一动作的最佳两世界平均值相差 $1/160$。两个反向动作等概率混合恰好达到最坏期望遗憾下界。

**单一正偏置。** [第 9 节](../orders/temperature.md)先分出最近的两个复零点。半径三、中心遍历 $[0,1]$ 的圆盘都在 $|z|<3\pi/2$ 内。剔除最近因子后的偶解析余项系数在任意实中心 $b\in[0,1]$ 统一为 $O(3^{-l})$。奇阶利用对中心积分可改进为 $O(b(l+1)3^{-l})$。取 $\theta=\arctan(2b/\pi)$，由正弦差角公式，对同一奇偶性的两项 $k,k+2$，正弦或余弦的绝对值至少有一个达到 $\sin(2\theta)/2\gtrsim b$。对偶阶且 $b<1/k$ 则 $|\cos(k\theta)|\ge\cos(2/\pi)>0$。故选中的系数保留第 (6) 式的统一下界，偶次还能保留 $c2^{-l}/l^2$ 的下界。单独假定每一阶导数都不为零会出错，例如 $f^{(4)}$ 在 $\tanh b=1/\sqrt3$ 时为零。

取读数在 $w$ 方向的相同奇偶部分，不需要单独读取负偏置。重复坐标应成对加入，再对每个索引出现位置独立取符号作极化，因子 $l^l/l!\le e^l$。奇次余项和分母中都含 $b$，偶次则用与 $b$ 无关的下界。将绝对值截断级数合并后，$d^2(54e/256)^d$ 可由一致误差吸收。最高次完整奇偶项由行大小直方图给出。这里的正负号输入与二值输入不能互换。后者可以通过重复某坐标一次，把奇阶乘积变成相同的偶阶单项式。对中心化符号，重复一次会改变单项式。

**反向例。** 取偶数 $D$ 至少为足够大常数乘 $\log(e+b/\delta)$。在 $|c|\le b$ 上积分 $\tanh$ 的次数 $D$ 近似，给出 $O(b e^{-D/4})$。估值例中的两个投影行律相同，低于 $D$ 的奇矩由隐符号消去。$\mathbb E|\kappa S_0-g|=\mathbb E S_0-g\mathbb E\kappa$，核残差小于 $g/256$，故两表的最优增益至少相差常数乘 $g$。决策例中加入对称噪声词，第一行组的两律直接相同，第二行组的两律可由反号互相得到。在每组上四倍对比的二范数误差至多 $g/128$。若有一个平均标签的绝对值不超过 $1/2$，两世界都至少损失 $g/4$ 的理想分数。否则恰有一个世界的信号同向，将中心移向该侧 $g/2$ 即减少超过 $g/3$ 的绝对离差。此处只需要世界平均的严格损失，未要求每个动作同时在两个世界都差。

## 4. 留一损失误差的 $\delta^{3/4}$ 下界

[下界源稿](floor.tex)中的引理和两个密度在实数域下成立。关键检查有三处。

**反集中。** 令 $b$ 为绝对值第二小的权重。仿射项被奇偶平均消去。对其余折点函数 $|\cdot|$，两个最小权重的混合二阶差分除以四，绝对值不超过最小权重。因此带 $L$ 的项只剩 $b\mathbb E |L|\mathbf1\{|S|\le 2b\}$。若 $b=0$，两个最小权重都为零，整项为零。否则以 $\exp(\pm L/\sqrt n)$ 倾斜，归一化常数不超过 $e^2$，且各新伯努利概率与其补数都至少为 $1/(1+e^{4/\sqrt5})$。因而保留固定比例公平位的概率至少为 $1-e^{-c n}$，调整常数覆盖有限小值。翻转负系数后，每个长度小于 $2b$ 的区间只容纳一个反链。[Erdős 定理 1](https://www.renyi.hu/~p_erdos/1945-04.pdf#page=1)给出这里用到的公平位区间计数。用固定个数短区间覆盖 $[-2b,2b]$，得到两种倾斜概率均为 $O(1/\sqrt n)$。由 $|L|\le\sqrt n(e^{L/\sqrt n}+e^{-L/\sqrt n})$ 即得所需常数。这一步保留了 $L$ 和 $S$ 的相关，若直接对未倾斜的概率作 Cauchy–Schwarz 会少一个幂次。

**行大小与目标项。** $A-B$ 中常数抵消，$\chi(A-B)$ 仅有 $M-2$ 阶。两个密度非负且和为一，二阶及以下项同分布。大小不变地交换 $u,v$ 使每种行大小上的密度差之和为零。这对 $a=2$ 也成立，尽管两密度本身在 $a=2$ 时不能靠该置换互换。对 $a=1$ 可用这一个物品置换同时匹配全部用户侧直方图。省去目标位后，只有含该位的二次交叉项保留，系数是 $4/[M(a+2)]$，其余各坐标系数 $u_j u_i-v_j v_i$ 属于 $\{-2,0,2\}$。故引理确实给出每个读数 $O(M^{-2})$，不依赖温度。

**分组值。** 平衡的物品向量满足 $\prod_i y_i=(-1)^{M/2}$，且 $z=2X-\mathbf1$ 对整体反号对称。对未加权的两个指定位置 $i,j$，从其余位置中先抽出两个带奇偶权的位，同时积分后只保留余下 $M-2$ 位之和为零的事件，其概率为 $\rho$。在此事件上，全部余位的乘积为 $(-1)^{M/2-1}$，而 $i,j$ 的条件平均乘积为 $-1/(M-3)$。前述三个符号相乘得正。这给出源稿的二次式，含二元化与总件数带来的系数 $1/(2M^2(a+2))$。$a=2$ 且 $M\ge8$ 时两世界都严格偏向 $u$，两增益差 $\rho/[4(M-3)]$。$a=1$ 时两世界各偏向一个方向，最小最坏期望遗憾 $\rho/[6(M-3)]$。取足够大的四倍数 $M\asymp\delta^{-1/2}$，因 $\rho\asymp M^{-1/2}$ 得出两项下界。

## 5. 先例核对和独立有限检查

我抽查了[先例说明](../orders/referee-loss-prior.md)中的主要对应关系。[Fox 等定理 11](https://fox.web.rice.edu/Files/Fox%20Kim%20Ryan%20Bajari%20Random%20Coefficients%20Logit%20Identified%20JE.pdf#page=5)的前提是所用各阶导数非零。[PASS-GLM 第 3 节](https://arxiv.org/pdf/1709.09216#page=5)与 [Zhou 等定理 3.1、3.2](https://arxiv.org/pdf/2402.04375#page=5)包括低次多项式或边际控制 logistic 目标的直接先例。[Dexter 等引理 2.1 的证明](https://arxiv.org/pdf/2412.02639#page=11)用缩放从相对误差近似得到 ReLU 近似。[Dedecker 与 Michel 定理 2](https://arxiv.org/pdf/1302.6103#page=3)研究的是带噪卷积样本。应把新结论限定在逐目标、逐参数、确定性精度和另一项决策损失之间的对应关系。本次审阅不确立首发地位。

使用根项目 CPython 3.12.16、NumPy 2.5.5，锁文件 SHA-256 前缀 fbc425c3b208。均为确定性合成检查，无训练、数据切分或随机抽样。重放 [温度稿](../orders/temperature.md)所附两段程序，源码前缀 f14f32cd0f60 和 89362c034266，结果与该稿一致。下方是我另写的程序，源码 SHA-256 前缀 660bffaa57d8，最后带一个换行。只用整数和有理数比较，不涉及浮点容差。

- 枚举 $5\le n\le13$、分母至多 16 的所有非负升序整数归一化权重，遍历 7,065 组含重复比例的向量和 192,995 个整数折点。任意 $|d_i|\le2$ 的最大值由逐坐标取符号给出。缩放 $n$ 倍的最大绝对值为 $25/12$。仅在该网格检查常数四。
- 在 $M=8,12$ 上逐项核对 280、3,696 个世界和动作配对的精确二次式、各行大小频率、逐目标的省略坐标式，以及第一个适用边界反例。两例的遗憾分别为 $1/96,7/1536$，估值例两端之差分别为 $1/64,7/1024$。
- 用 Stirling 数和对数的幂级数计算第 9 节系数，独立核对 7,500 对同奇偶次数。整数位运算核对两组无截距反例。第 3 节用阶乘式重算 8,256 个插值权重和 121 组零点乘积。用 $T_{2m+1}$ 的多项式余数直接计算幂基混叠，在 $m\le17$ 时核对 16,065 组高阶单项式贡献。有限检查仅用于排查推导错误。

在仓库根目录执行

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 0,1 uv run --locked --offline python -B -W error - <<'PY'
"""Exact finite tests. Integer scores are in units of cell counts."""
import platform
from fractions import Fraction as F
from itertools import combinations,product
from math import comb, prod, factorial
import numpy as np

if not __debug__:
    raise ValueError("Require assertions")
print(platform.python_version(), np.__version__)

def cube(n):
    z = 2*((np.arange(1 << n)[:,None] >> np.arange(n)) & 1)-1
    assert z.dtype==np.int64
    return z

# Exact supremum over d and all c for each integer vector w.
# The extreme d takes each coordinate sign independently.
# Convex Lipschitz tests are nonnegative mixtures with affine slack.
def check_hinges():
    def vectors(n, total, lo=0):
        if n==1:
            if total>=lo:
                yield (total,)
        else:
            for u in range(lo, total//n+1):
                for v in vectors(n-1,total-u,u):
                    yield (u,)+v
    tests = laws = 0
    high=F(0)
    for n in range(5,14):
        z=cube(n)
        a=z*z.prod(axis=1,keepdims=True)
        assert np.all(a.sum(axis=0)==0) and np.all(z.T@a==0)
        for total in range(1,17):
            for w in vectors(n,total):
                x=z @ np.array(w)
                vals=np.zeros((2*total+1,n),dtype=np.int64)
                np.add.at(vals,x+total,a)
                knot=np.arange(2*total+1,dtype=np.int64)
                raw=np.abs(knot[:,None]-knot[None,:]) @ vals
                mx=int(np.max(np.sum(abs(raw),axis=1)))
                # Supremum of n times the tested expression for w/total.
                ratio=F(n*2*mx,(1<<n)*total)
                high=max(high,ratio)
                # Explicit constant for the checked grid only.
                assert ratio<=4
                if w[1]==0:
                    assert mx==0
                laws+=1
                tests+=len(knot)
    print("weights and integer knots",laws,tests,"max ratio",high)
check_hinges()

def check_floor(m):
    z=cube(m)
    parity=np.prod(z,1)
    u=np.array([1,1,-1,-1]*(m//4))
    v=np.array([1,-1,1,-1]*(m//4))
    assert not u@v
    A=(z@u)**2
    B=(z@v)**2
    labels=z[z.sum(1)==0]
    count=0
    p2=comb(m-2,m//2-1)
    for a in (1,2):
        mult=[m+a*A+B+e*parity*(A-B) for e in (1,-1)]
        den=(a+2)*m*(1<<m)
        for v0 in mult:
            assert v0.sum()==den and np.all(v0>=0)
            assert np.all(v0@z==0)
        diff=mult[0]-mult[1]
        assert np.all((z.T*diff)@z==0)
        assert np.all([sum(diff[z.sum(1)==x])==0 for x in range(-m,m+1,2)])
        if a==1:
            # Same physical rows after permuting the middle two bits in each block.
            perm=np.arange(m).reshape(-1,4)[:,[0,2,1,3]].ravel()
            indices=(((z[:,perm]+1)//2) @ (1 << np.arange(m)))
            assert np.all(mult[0]==mult[1][indices])
        for j in range(m):
            small=np.arange(1<<m)[z[:,j]==1]
            opposite=small^(1<<j)
            d=u[j]*u-v[j]*v
            assert d[j]==0
            assert np.all(diff[small]+diff[opposite]==8*parity[small]*(z[small]@d))
        # Conditional absolute-value measurement with the target repeated
        # only via the offset. This is outside the tested loss family.
        for j in range(m):
            hz=(z[:,j]+1)*abs((z@u)-u[j]*z[:,j]+u[j])
            assert np.all(hz[z[:,j]==-1]==0)
            assert diff@hz==diff@abs(z@u)
            assert F(int(diff@hz),4*m*den)==F(p2, (1<<(m-2))*2*(a+2)*(m-3))
        obs=[]
        for mask in mult:
            scores=mask@abs(z@labels.T)
            obs.append(scores)
            count+=len(labels)
        left,right=obs
        optimum=np.array([left.max(),right.max()])
        rho=F(p2,1<<(m-2))
        if a==1:
            assert optimum[0]==optimum[1]
            reg=F(int(optimum.sum()-(left+right).max()),4*m*den)
            assert reg==rho/(6*(m-3))
            assert sorted(zip(left,right))==sorted(zip(right,left))
        else:
            sep=F(int(optimum[0]-optimum[1]),2*m*den)
            assert sep==rho/(4*(m-3))
        for e,score in zip((1,-1),obs):
            best=u if (e==1 or a==2) else v
            assert np.all(abs(labels[score==score.max()] @ best)==m)
            assert np.sum(score==score.max())==2
            # Integer check of the y-independent residual in (quad).
            adj=((a*(m-3)+e)*(labels@u)**2+((m-3)-e)*(labels@v)**2)
            assert np.ptp((m-3)*score-4*p2*adj)==0
    print("M and score checks",m,count,"regret",reg,"value gap",sep)
for m in (8,12):
    check_floor(m)

# Alternate formula for Taylor coefficients via the Stirling number expansion
# f(b+x)-f(b)=-x+log(1+p*(exp(2x)-1)), p=(1+tanh b)/2.
def taylor():
    nmax=84
    stir=[1]+[0]*nmax
    table={}
    for n in range(1,nmax+1):
        stir=[0]+[stir[k-1]+k*stir[k] for k in range(1,nmax+1)]
        table[n]=[(-1)**(k-1)*factorial(k-1)*stir[k] for k in range(1,n+1)]
    tests=0
    smallest=None
    bgrid=[F(j,128) for j in range(1,97)]+[F(1,2**j) for j in (8,32,128,256)]
    for t in bgrid:
        p=(1+t)/2
        a,b=p.numerator,p.denominator
        c={}
        for n in range(8,nmax+1):
            numer=sum(x*a**j*b**(n-j) for j,x in enumerate(table[n],1))
            c[n]=F(abs(numer)*4**n,factorial(n-1)*b**n)
        for k in range(8,nmax-1):
            z=max(c[k],c[k+2])
            assert z>=t/64 and (k%2 or z>=F(1,128*k))
            q=z/t
            if smallest is None or q<smallest:
                smallest=q
            tests+=1
    print("Taylor pairs",tests,"minimum ratio x 1000 rounded down",int(1000*smallest))

def centered():
    P=[int(v,2) for v in ('10111000','10101100','00110101','00011011',
                          '01001011','11010010','11000101','01100110')]
    Q=[int(v,2) for v in ('00110011','11100100','10110001','00111001')]
    R=[int(v,2) for v in ('01111000','00001111','00100111','11000110')]
    S=[3,3,12,12]
    def form(sign):
        a=[]
        for i,p in enumerate(P):
            q=sum(((v>>(7-i))&1)<<(3-j) for j,v in enumerate(Q))
            a.append(256*p+16*q+(15-q))
        for t in (0,255):
            for r,s in zip(R,S):
                a.append(256*(r^t)+17*(s^sign))
        return a
    def check(a,b,m):
        n=len(a)
        def parityclass(c,k):
            mask=(1<<k)-1
            assert all(z.bit_count()*2==k for z in c)
            return sorted(min(z,mask-z) for z in c)
        def transpose(c):
            return [sum((x>>k & 1)<<i for i,x in enumerate(c)) for k in range(m)]
        assert parityclass(a,m)==parityclass(b,m)
        assert parityclass(transpose(a),n)==parityclass(transpose(b),n)
        def score(c,h):
            v=sorted((x&h).bit_count() for x in c)
            return F(2*(sum(v[n//2:])-sum(v[:n//2])),m*n)
        table=[]
        for half in combinations(range(m),m//2):
            h=sum(1<<j for j in half)
            table.append((score(a,h),score(b,h)))
        A=max(x for x,y in table)
        B=max(y for x,y in table)
        C=max(x+y for x,y in table)
        if A==B:
            assert any((y,x) in table for x,y in table if x+y==C)
        print("zero intercept",len(table),A,B,(A+B-C)/2)
        return A,B,(A+B-C)/2
    assert check(form(0),form(15),16)==(F(3,16),F(11,64),0)
    rows=[]
    for w in product((-1,1),repeat=5):
        count=1+(prod(w[:3])+prod(w[2:]))//2
        mask=sum((2 if v<0 else 1)<<(2*j) for j,v in enumerate(w))
        rows.extend([mask]*count)
    assert check(rows,[x^(3<<8) for x in rows],10)==(F(3,16),F(3,16),F(1,160))

taylor()
centered()

# Uniform numerical constants in the ray implication and interpolation tails.
def rays():
    nodes=products=0
    for m in range(1,129):
        ksum=F(0)
        r=[F(2*m+2*j+1,4*m) for j in range(m)]
        for j,x in enumerate(r):
            # Absolute reciprocal Blaschke product at r[j].
            v=F(factorial(3*m+j),factorial(2*m+j)*(2*m+2*j+1)
                *factorial(j)*factorial(m-1-j))
            assert v==prod((x+y)/abs(x-y) for y in r if x!=y)
            ksum+=v
            nodes+=1
        J=ksum/10000**m
        assert J<F(1,100)
        if m>=8:
            t=F(m,4) # z*=4/b for the largest possible z* when b>=16/m
            q=prod((t-x)/(t+x) for x in r)
            assert J+(1+J)*q<F(1,25)
            products+=1
    print("ray nodes, product bounds",nodes,products)

def aliases():
    total=0
    for m in range(1,18):
        D=2*m
        # Power-basis T_{D+1}, list index zero is the constant term.
        L=[1]+[0]*(D+1)
        U=[0,1]+[0]*D
        for j in range(D):
            L,U=U,[-L[0]]+[2*U[i-1]-L[i] for i in range(1,D+2)]
        assert U[-1]==1<<D
        x=[F(1)]+[F(0)]*D
        # At root nodes, reduce z^k modulo T_{D+1} to obtain the interpolant.
        for k in range(1,5*m+1):
            x=[a-x[-1]*u/U[-1] for a,u in zip([F(0)]+x,U)]
            x=x[:D+1]
            assert sum(map(abs,x))<=3**(D+1)
            if k<=D:
                assert x[k]==1 and sum(map(abs,x))==1
            else:
                for r in (F(1,256), F(1,32), F(1,2**30)):
                    for j in range(1,m+1):
                        # Worst unknown |E W^k|<=1. Individual errors before summing.
                        assert abs(x[j])*r**(k-j)<=3**(D+1)*r**(k-m)
                        total+=1
    print("power tails",total)
rays()
aliases()
PY
~~~
