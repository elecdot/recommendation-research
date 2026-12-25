# 删去一个目标的联合计数与损失查询终审

2026-12-25（UTC+8） · 委托内独立复核 · [九页稿](queries.tex) · [早期审阅](referee-queries.md) · [精度稿](paper.tex)

**结论通过，建议在三处补清量词。** 本次按最终九页稿核对定理 1、推论 2 和命题 3。未发现推翻两种精确查询阶数、有限尺寸断言在不同目标解释下的结论或有限精度界的问题。读者应能够直接分清三个实验，一次给出一张删列联合分布、一次给出指定目标在自选参数处的一项无限精度损失、一次给出一项有绝对误差的损失。第三种实验的联合最优查询量仍开放。

核查版本为按 queries、q-upper、q-lower、q-finite、q-prior 顺序连接五个 TeX 文件的 SHA-256 前缀 74e9a8d55a8d，PDF 前缀 698e9bb41215。另核对了精度稿的设定、结果及分开报告两个目标类别的论证，阅读了[反演复核](referee-inverse.md)、[温度复核](referee-temperature.md)和[精度稿终审](referee-final.md)。这些判断不包含对外审稿或独立文献优先权保证。

## 三处建议

1. [上界原第 21、70 行](q-upper.tex)中“任意 $k$ 次查询”和“任意 $q$ 个目标”均应明确为**互不相同的目标**，与前面的 $k=|Q|$ 一致。重复查询的数量不能代入有限表长条件。例子取两行四列的表 $(1000,0110)$ 与 $(0100,1010)$，每行大小分别为 1 和 2。两次都删第三列，得到同一套分布。虽然 $2<2^2$，且行大小没有三个连续整数，仍然无法唯一确定行频数。六种平衡动作在两个世界的得分对恰为 $(1/8,1/8),(1/8,3/8),(3/8,1/8)$ 三种，没有共同最佳动作。这只反驳按总调用次数理解的说法。原证明使用集合大小，主定理不受影响。
2. [摘要与推论 2](queries.tex)宜写清参数由方法自行选择。泛型参数给出上界。任意指定的一个参数未必能分辨边际，例如无截距的零权重总给 $\log 2$。单个指定目标的查询与所有目标共用一次标量读数也有不同的选择权限。
3. [随机下界原第 107–114 行](q-lower.tex)证明锚点距离 $d$ 的凸性时，建议先说中心暂按任意实数取最小。在每个实际可行的 $d$ 上总有偶数格点中位数，故与式 (1) 同值。只有联合凸函数对连续中心取下确界时可直接套用凸性，单独引用式 (1) 的离散网格会留下表述缺口。

## 关键推导复核

**上界。** 只需知道全局行奇偶均值和精确删列边际。频数之差在每个由 $Q$ 生成的子立方体上为奇偶符号乘整数。全局平均固定后，非零常数至少成对出现，频数正差之和至少 $2^k$。若支持集没有连续的 $k+1$ 个大小，每个子立方体都有已知的零点。仅识别行多重集已足以优化式 (1)，不需要逐人身份。全部目标已给出时直接得到唯一性。共同大小只需一个恰当选择的查询。

计算估计量时，正奇偶半部的最小密度 $m_Q$ 本身可能未知，但减去它后的函数和它的均值都能求出。最后的有符号估计只在固定网格上用作线性测试。取两位二阶差分，零点以外完全消去，其余 $M-2$ 个符号之积固定，得到 (3)。其最大高度为 $O(k^{-1/2})$，相邻高度之差为 $O(k^{-1})$，后一个界用于随机化。对同一个 $Q$，鞅差分界给所有动作与中心一个共同误差上界。随机排列中增加一个目标，合并的两个子立方体维持相同的全局正奇偶定义，因而合并后的最小值正是两者中的较小者。边差之和可按相邻两步的平均值下降量计费。对 $k$ 在后半段均匀取平均时，变化界和步数平均各贡献一次 $1/q$，而全部下降量至多二。这个量词允许先优化动作再计算私有随机性下的期望。不能直接改成任意置信水平的最优保证。

**精确回答和自适应下界。** 固定目标并在其余列上使用归一化二的幂，沿一条射线的不同候选损失之差是线性项加有限个不同指数尺度的对数项。若恒等则依次推出线性项、零投影项和其余项的系数全为零。对固定 $N,M$，候选集合有限，可预先选到同时区分所有不同边际的参数。每次回答没有位长限制。下界还保持了全部一次二次项，故目标项提供额外信息的可能性不影响两次比较。

确定性下界的分母 $2^M\binom{k-2}{(k-2)/2}$ 不依赖事后补出的目标集合。所有允许的替代表均属一个列置换轨道，故额外公开带用户姓名的列多重集时，模拟路径仍可对每个前缀给出一张相容替代表。这个加强只适用于物品遗憾，列多重集本身已经决定 $\Delta$。随机下界中两锚点使 $u$ 在两边都留有半个中心原子。次数为 $M-1$ 的符号乘积对弱上尾和严格上尾的偏移合计分别至多 $2\eta$ 倍中心原子。两种选择 $y_a=-y_b$ 都能做到，按有利方向在该中位数取得的增量为
$$
                 \frac{u\Pr(S_{M-2}=u)}{32M(M-2)}.
$$
隐藏名字在随机带之前抽取。直到命中为止，只需跟随固定基准路径，因此命中概率至多 $2q/|B|$。估值时比较基准和混合备择，行动时只给备择。固定输出在两种扰动下的平均收益不超过基准值，用的是对输入分布的凹性。对底表无效的额外用户侧信息没有被并入估值下界。

**正容差。** [命题 3](q-finite.tex)的合法差分向量即使重复一个指标也满足半径。对称步长使复指数差分为非负的偶次幂，余弦乘积展开中各个对数差同号，所以只留首个零点的积分即得下界。按物品抽样只用于估值。以用户符号和中心为共同指标，去掉绝对值收缩后，两项的期望和至多 $3/(2\sqrt m)$，乘上两次因子二给 $6/\sqrt m$。用于优化全部物品标签的随机项使用同一抽样表。先按真实频数控制抽样误差，再逐项代入带误差的计数，因此容许完全相关的误差。正容差下的输出长度下界采用一种合法舍入方式，决策树至多 $(C/\delta)^q$ 条响应序列，每个输出覆盖两个汉明球。下界中的 $N=2$ 合法，行大小和用户侧信息固定。这个下界只针对提交具名物品分组。

## 本轮优先级判断

若先向推荐研究者交代一项可检验的默认决定，我建议以[高阶计数的两个小例及问卷证书](../orders/README.md)说明估值和行动可以分离，随后给出[精度稿](paper.tex)中最能改变观测设计的结果。特别是对于允许查遍参数的损失报告，额外给出所有行大小仍可能保留 $\delta^{3/4}$ 项，而[在一个目标处按回答分列两份总体损失贡献](separate.tex)能保留目标排除并消去该项。这个结论要求同一分母和两套参数读数。真实平台如果只留单次拟合输出，不能声称具备相同修复能力。

若以纯理论结果选首稿，我更看好[四阶转折](../orders/envelope.md)中同时固定多项观察、正谱单重与共同唯一最优解的锐阶。精度稿有独立价值，优势是直接讨论训练前已选定的损失、截距和报告方式。九页查询稿最清楚的贡献是删列联合分布接口下随机化改变指数。它的精确实数推论需要强观测权限，不能等同真实数据量、训练轮数或可部署计算成本。我会保留独立稿，并把精确实数部分放在边际查询定理之后。

## 独立有限检验

以下为本次复核的完整附加核验。仅用合成表、确定性枚举及 CPython 3.12.16 标准库，根锁文件 SHA-256 前缀 fbc425c3b208，无训练、抽样或切分。源码含末尾一换行的 SHA-256 前缀为 81683065b42e。先复算上述重复目标反例。对八行四列的小表逐一核验全部 28 个非空真子集与可用目标的差分组合，采用 80 位十进制算术，要求恢复原始整数频数时绝对误差小于 $10^{-66}$。随后对允许重复列的 35 组四个位置、六个标签和五个中心用 $15\pi$ 乘四次截断多项式得整数系数，逐个展开 683,550 个共享抽样项，1,050 个期望值与直接计算完全一致。最后独立枚举 $M=8,12$ 时普通行的全部符号和两锚点，确认中位数在两个扰动方向仍适用，指定方向的绝对增量分别为 $5/16384,1/8192$。这些检验均已通过，有限检查不代替一般证明。仓库根目录执行

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 2,3 uv run --locked --offline python -B -W error - <<'PY'
import sys
from decimal import Decimal as D, getcontext
from itertools import product, combinations, combinations_with_replacement
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Enable assertions')
getcontext().prec=80
print(sys.version.split()[0])

def actions(n):
    return [y for y in product((-1,1), repeat=n) if sum(y)==0]

def score(data,y):
    values=sorted(sum(a*b for a,b in zip(row,y)) for row in data)
    k=len(data)//2
    return F(sum(values[k:])-sum(values[:k]),len(y)*len(data))

a=[(1,0,0,0),(0,1,1,0)]
b=[(0,1,0,0),(1,0,1,0)]
def omit(data):
    return sorted(x[:2]+x[3:] for x in data)
assert omit(a)==omit(b)
assert list(map(sum,a))==list(map(sum,b))==[1,2]
pairs={(score(a,y),score(b,y)) for y in actions(4)}
assert pairs=={(F(1,8),F(1,8)),(F(3,8),F(1,8)),(F(1,8),F(3,8))}
print("repeated target",sorted(pairs))

X=a+b+[(1,1,1,1),(0,0,0,0),(1,0,1,1),(1,0,1,1)]
def diff(I,j):
    idx=I+I[:len(I)%2]
    n=len(idx)
    steps=(1,-1)*(n//2)
    total=ref=D(0)
    for mask in product((0,1),repeat=n):
        w=[0]*4
        for m,k,v in zip(mask,idx,steps):
            w[k]+=m*v
        assert w[j]==0 and sum(map(abs,w))<=n
        s=(-1)**sum(mask)
        for row in X:
            t=D(sum(q*z for q,z in zip(w,row)))/n
            total+=s*((1+t.exp()).ln()-row[j]*t)
        ref+=s*(1+(D(sum(w))/n).exp()).ln()
    assert abs(ref)>(D(-9*n)).exp()
    truth=sum(all(r[i] for i in I) for r in X)
    assert abs(total/ref-truth)<D("1e-66")
    return truth
hits={():len(X),tuple(range(4)):sum(all(r) for r in X)}
tests=0
for k in (1,2,3):
    for I in combinations(range(4),k):
        for j in set(range(4))-set(I):
            hits[I]=diff(I,j)
            tests+=1
print("finite differences",tests)
# P = 15*pi times the fourth-order cosine truncation, hence integral coefficients.
terms={0:6,2:72,4:-32}
W=sum(abs(c)*F(3,2)**k for k,c in terms.items())
assert W==330
samples=checks=0
for J in combinations_with_replacement(range(4),4):
    cols=[tuple(row[j] for j in J) for row in X]
    for y in actions(4):
        for h in range(-2,3):
            # h=4c, with sentinel 4 drawn twice as often as each ordinary position
            lhs=0
            for k,c in terms.items():
                fixed=0
                for I in product(range(5),repeat=k):
                    f=1
                    for i in I:
                        f*=(-h if i==4 else y[i])
                    fixed+=hits[tuple(sorted({J[i] for i in I if i<4}))]*f
                    samples+=1
                lhs+=c*4**(4-k)*fixed
            rhs=sum(c*4**(4-k)*(sum(u*v for u,v in zip(r,y))-h)**k
                    for r in cols for k,c in terms.items())
            assert lhs==rhs
            checks+=1
print("shared list",checks,samples)
# Smallest hard randomized example, exhaustive tail identity at both weak thresholds.
def numeric(M):
    m=M//4
    u=2*round(M**.5/2)
    assert abs(M**.5-u)<=1 and 0<u<M/2
    z=tuple(product((-1,1),repeat=M))
    H=sum(2*int(sum(row)<u)+int(sum(row)==u) for row in z)
    den=32*len(z)
    neg=den//2-4*H
    pos=den//2-4*(2*len(z)-H)
    assert neg+pos==3*den//4
    def parity(v):
        return (-1)**v.count(-1)
    def weight(v):
        return parity(v)*(v[m]-v[m+1])
    y=(1,)*m+(1,-1)+(1,)*(m-1)+(-1,)*(2*m-1)
    assert len(y)==M and not sum(y)
    S=[sum(i*j for i,j in zip(y,v)) for v in z]
    gains=[]
    for e in (-1,0,1):
        w=[8+e*weight(v) for v in z]
        assert sum(w)+neg+pos==den
        assert neg+sum(r for r,t in zip(w,S) if t<u)<=den//2
        assert pos+sum(r for r,t in zip(w,S) if t>u)<=den//2
        cost=sum(r*abs(t-u) for r,t in zip(w,S))
        gains.append(F(cost+neg*abs(-M//2-u)+pos*abs(M//2-u),2*M*den))
    assert gains[0]+gains[2]==2*gains[1]
    from math import comb
    assert abs(gains[0]-gains[1])==F(u*comb(M-2,(M-2-u)//2),32*M*(M-2)*2**(M-2))
    return abs(gains[0]-gains[1])
print("median test",numeric(8),numeric(12))
PY
~~~
