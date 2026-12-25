# 决策下界与最小表长的独立复核

2026-12-25（UTC+8） · 委托内数学审阅 · [提案第 4、5 节](referee-regret.md) SHA-256 前缀 e9551c702800 · [观测与目标](setting.tex) · [单项取向证明](decision.tex) 23f9322a0e82 · [最小表长](min-regret.tex)

**结论通过，有一处复现摘要的数字应更正。** 原审阅第 6 节给出的七阶 $128\times128$ 方表示例，遗憾应为 $5/256$。我独立计算和重放原来附的程序都得到这个值。在 $t=7$ 时有八对物品类型，每对重复八次，$|B|=8\binom63/2^6=5/2$，除以 $2A=128$ 即得。原摘要的 $1/32$ 正确适用于五阶 $32\times12$ 例子。勘误不改变任何定理。

审阅范围为无噪声及逐份直方图确定性误差下的物品决策损失，还有两边精确计数时正遗憾出现的最小尺寸。复核使用合成表、代数计算和下面的独立程序，不涉及用户档案或优先权检索。

## 一、隐藏一组物品的取向

反例中保留用户名字。物品的额外类型有两种取向，逐名对换这两份等大集合就能把一张表变成另一张。于是每一套用户名字上的回答直方图都相同，包括一次查看全部用户。给定任一用户标号后还能取得的最优值也相同，因而两表的全部最优用户标号相同。这里每一份具名用户的直方图都在全部物品上汇总，未指定答案来自哪个物品。若允许联合索引同时查询某些用户及某些物品，观察模型便变了。

- **精确信息。** 对至多 $R$ 件物品的符号乘积，改变结果需要额外类型出现奇数次。给定取向后再平均用户的独立公平符号，奇总次数归零。余下的字母消去成对重数后必为奇数，最多 $2\lfloor R/2\rfloor-1$ 个。由[奇次矩](precision-lower.tex)乘上 $\kappa$ 后期望为零。产品期望相同即给出相同直方图。这里只需一侧有隐藏词，另一侧的信息甚至可以精确给到所有阶。
- **精度限制。** 复用[局部化构造](precision-error.tex)时，以不同词位置数 $r$ 为准。若 $r\le M_0$，正负版本对任意事件的差不超过 $\delta/16+\delta/4$。前项是用放回替换不放回的有界函数误差，后项是从 $2d$ 阶开始的傅里叶尾和界。加倍后仍给出小于 $\delta$ 的 $\ell_1$ 误差。若 $r>M_0$，任一格在给定方向后至少规定 $M_0$ 个不同字母，每步条件成功概率至多 $2/3$，故 $\ell_p$ 误差不超过 $2(2/3)^{\lambda M_0}\le\delta$。重复和反号的指定位置只对格子重新编码，无须假设一般随机通道收缩 $\ell_p$。单字母的 $\delta$ 项使用 $\mathbb E\kappa=1/\lceil2/\delta\rceil$，两种偏置的 $\ell_1$ 差恰为两倍这个数。以上估计均在完整的词概率律上成立，无需乘原估值构造中的 $1/4$。
- **信息量级。** 令 $H=\log(1/\delta)$、$\lambda=1-1/p$。精确构造中 $g\asymp1/R$。若 $M_0\ge d$，局部化的 $g$ 与 $\max((RH)^{-1/2},\sqrt\lambda/H)$ 同阶。$M_0<d$ 时后两项均由常数倍 $1/R$ 控制。$R=\infty,\lambda=0$ 时只需要单字母构造。不要求一个输入同时支撑每一项，最坏情形对三种构造可取最大，与和式相差常数倍。
- **参考上界。** [上界稿](precision-upper.tex)对每个平衡物品标号和每个中位数候选都使用相同的误差包络。任意给定 $j$，$r_j$ 阶直方图先经 Hölder 放大因子 $2^{\lambda r_j}$ 转成 $\ell_1$ 误差，再对抽签后的读数取期望。选定真实行后，独立抽物品及独立生成符号才使二项式表示成立。取最小值、最大值均不放大统一误差，按估计值选物品的遗憾至多两倍。额外公开最优用户组号或真实最优值不会削弱这个上界。

### 逐表最优与两表博弈

对平衡物品标号，用 $v_q,u$ 表示普通位置和额外类型两种取向下的平均标号半差。每对用户可按自己的得分符号反向标号，并保持平衡。由二元化的 $1/2$ 和普通位置的总质量，准确公式是

$$
 2(1+h) F_{X_e}(y)=\mathbb E|sS+D+eh\kappa u|,\quad
 s=\mathbb E_q v_q,\quad D=\mathbb E_q(Z_q-S)(v_q-s).
$$

取向及重复只引入 $[-1,1]$ 内的半差。所有纯半差同时可行。可整体反号使 $s\ge0$。对 $D$ 的一阶和二阶估计用到两个不同条件。$\mathbb E Z_q=\mathbb E S$ 在每个位置成立，给出 $\mathbb ED=0$。每个词的均值为 $S$，且残差算子范数为 $\rho<g/8$，于是 $\mathbb E D^2\le \rho^2(1-s^2)$。

在 $s\ge3/4$ 段令 $a=sS+eh\kappa u\ge g/4$。点态损失修正 $2(-a-D)_+\le D^2/(2a)$ 可由 $(2a+D)^2\ge0$ 得到。故平均修正至多 $(1-s^2)g/32$，严格小于 $(1-s)\mathbb E S$ 若 $s<1$。两表平均时线性项 $e h u\mathbb E\kappa$ 消去。在 $s<3/4$ 段，各世界用 $sS+eh\kappa u=s(S+eh\kappa u)+(1-s)eh\kappa u$，取绝对值并用三角不等式，离该世界的最佳得分仍严格大于零。对应的两表平均通过点态恒等式得到

$$
 \tfrac12\left(|T+h\kappa u|+|T-h\kappa u|\right)
   =\max(|T|,h|u|)\le 3S/4+|D|,\qquad T=sS+D .
$$

由于 $h=g/2$ 且 $\mathbb E|D|\le\rho$，平均严格小于 $\mathbb E S$。所以最优必有 $s=1$，即所有 $v_q=1$，再由 $b=\mathbb E\kappa>0$ 必有 $u=e$。每个重复副本的标号都被强制。每位用户的符号得分严格非零，用户标号即 $\eta$。整体反转是唯一自由度。两世界最优值均为 $(\mathbb E S+h b)/(2(1+h))$。任何共同随机策略的两表平均得分至多 $\mathbb E S/(2(1+h))$，而取全部 $v_q=1$、公平随机 $u$ 在每表都达到这个值。故这对表精确的最小最坏期望遗憾为 $hb/(2(1+h))$。这证明所需下界，且可公开全部用户最优标号和真值。

## 二、最小尺寸和六对物品例子

我核读了[最小尺寸附录](min-regret.tex)的版本 21b42a95448c。对一般偶数边长二元表，在两边都知道至多 $t$ 阶的精确直方图时，正物品遗憾的最小行数和最小方表边长都是 $2^t+2\mathbf1_{\{t\text{ 偶}\}}$。允许任意行数时最小列数是 $2\lceil t/2\rceil+2$。这是分别达到的两个最小值。偶数阶最少行的构造以及最少列构造都使用一般二元表。

### 尺寸下界

已给信息固定后，零最坏期望遗憾要求策略的每个有正概率的动作同时最优。任一有限尺寸的输入和动作均有限，故在每个相容类上考察共同最优动作就够了。

若 $N<2^t$，两份行分布的有符号差支撑小于 $2^{t+1}$，无法在零至 $t$ 阶上都消失又不恒为零。按任一变化位分成两片，每片对低一阶的所有测试都消失，由零阶的支撑下界二归纳即可。若 $N=2^t$ 且两份行分布不同，则某组 $m=t+1$ 列有非零差异。其上的差只含奇偶乘积这一项，所以投影到完整立方体后，每点在两个输入的并集中恰好出现一次。任何其他列是这些点上的符号函数，分别乘上至多 $t-1$ 个已给坐标的乘积，得到其次数至少为二的所有傅里叶系数均为零。因此每个固定物品分法下的行对比是仿射函数。当 $t$ 偶，$m$ 奇，立方体反号交换两份奇偶半部。该仿射函数的两份分布绕其常数项互为反射，故在[中位数式](precision-upper.tex)下的分数相同。对每对相容表、每一固定物品动作皆如此，足以得出零遗憾。

若 $M=t+1$，缺的最高阶乘积期望由每行肯定数的奇偶性补全。每个具名用户的一阶直方图就给出其肯定数。若 $M\le t$，完整行分布已经给出。再用 $M$ 偶即得最少列数的必要界。

### 奇数阶行数和方表

对偶数 $m=t+1$，每一类正负乘积固定的行词都可成对反号。把同类物品的两取向标号半差取平均为 $v_i$，先允许全部 $v_i\in[-1,1]$。行得分绝对值的平均是凸函数，单个世界和两世界的平均各自在盒顶点有最大值。盒顶点都对应平衡物品分组。吸收 $v_i$ 的符号会把奇偶乘积乘以 $\prod_i v_i$，故单个世界最优值和共同平均得分上界分别为 $(C+|B|)/(2A)$、$C/(2A)$。随机等权取两个相反奇偶的盒顶点达到这一平均分，给出精确遗憾 $|B|/(2A)$。等权时最后两位的符号乘积加权绝对值，恰是前 $m-2$ 位和为零的指示，故 $|B|/a_1=\binom{m-2}{(m-2)/2}2^{2-m}$。

方表取 $A=2^{m-2}$，相同实数权改成尽可能平均的整数权，对 $B$ 的影响至多 $2r(1-r/m)\le m/2$，其中 $r=A\bmod m$。对 $m\ge10$，无需额外近似。$2^{m-2}/(m\sqrt{2(m-2)})$ 与 $m/2$ 的比值在十时大于一，增加两位再乘 $4(m/(m+2))^2\sqrt{(m-2)/m}>1$。$m=4,8$ 时权相等，$m=6$ 拆为 $2,2,3,3,3,3$ 后 $B=3/4$，均给出严格正差。

### 五阶的 $32\times12$ 反例

用六个坐标的每个奇偶半部作 32 个用户，每个坐标用一对物品。甲表与乙表只交换第一对物品。下面的程序枚举每份原始二元表的 $1,585$ 套具名物品直方图并逐项对比，用户侧用全部具名用户上的完整列分布对比。能分清两表的六阶物品子集共有 64 个，恰好每对中选一件。枚举所有 $\binom{12}6=924$ 个带方向的平衡物品标号，令用户根据真实表再最优平分，得到以下全部分数。原始二元分数的分母是 $32\cdot12=384$。

| 甲表分子 | 乙表分子 | 物品动作数 |
|---:|---:|---:|
| 0 | 0 | 20 |
| 32 | 32 | 360 |
| 48 | 48 | 480 |
| 48 | 72 | 32 |
| 72 | 48 | 32 |

单表最优 $72/384=3/16$。两表等权时普通动作最高平均分为 $60/384$，均匀混合最后两种动作恰在每表取得该得分。即使随机化，最小最坏遗憾仍为 $12/384=1/32$，合 3.125 个百分点。两表的最优用户标号集合相同，各有 **32 个带方向的标号**。此例不能写成只有一个用户最优划分。第 4 节的词分布构造才给出了唯一性的更强结论。

### 偶数阶行数和方表

额外两行的对比 $C$ 满足 $|C|\le K$，因为平衡要求给出 $C=\sum_{j>1}a_j(v_j-u_j)$，而 $|u_j|+|v_j|\le1$。新增两个相同对比后，前后半数之差仍为有限个线性函数的最大值，故把 $C$ 和 $v$ 放宽到独立的盒约束可取顶点。$m=3,5,7$ 时最大 $(m-1)/2$ 个权重之和分别为 $1,4,15$，各严格小于 $A/2$。$m\ge9$ 时 $A>m(m-1)$，所以 $(m-1)\lceil A/m\rceil<A$。每个顶点的普通行对比符号都由多数决定。交替前缀和给出正负数目差的绝对值为 $\binom{m-1}{(m-1)/2}$。一个奇偶类的两个中间对比为 $0<l\le r$，另一类相反。只有全同号行才可能超过 $A-2a_1$ 的绝对值，且每类只有一条，不会成为这两个中间对比。故 $K$ 不小于上中位数。加两个 $K$ 后原上中位数仍为中位数，两个额外贡献分别是 $2(K-r)$ 和 $2(K+l)$。换成两个 $-K$ 则两者交换。实际可行的 $C=K$ 取法中，单独把第一对的方向换一次就能在每个世界得到两种可能的分数，给出精确遗憾 $(l+r)/(2AN)$。

### 最少列

在附加行上，取 $w_2$ 列的标号为正，则该行的符号内积恰为二。重复一半人口使它成为一个中位数。前两列的标号相反时，末 $2d$ 列的符号贡献 $X$ 确为独立符号和，前两项贡献 $2\mu(-1)^{X/2}$。把 $X=\pm4,\pm6,\ldots$ 成对相加时变化抵消。在 $0,2,-2$ 处的绝对值变化分别是 $-2\mu,2,2\mu$，因此总变化为 $2p_2-2\mu(p_0-p_2)$。可取相反的前两列并把其余列平分，再交换第一对取得两种方向。这对表的最小最坏遗憾恰为 $(p_0-p_2)/(2M)>0$。在偶数阶最少行构造和本构造中，附加行在第一对物品上都给出相同回答，交换它们不会影响附加行。各例可分别用交换第一对物品的列置换证实所有用户直方图相同。

## 三、独立核验程序

在根项目用 CPython 3.12.16 标准库执行，锁文件 SHA-256 前缀 fbc425c3b208。下方 Python 正文保留末尾换行时 SHA-256 前缀 9af0393b2765。全部为确定性的整数、有理数程序，无训练或切分、无外部数据、无随机抽样。

- 从原始二元行逐一重算了 $32\times12$ 表、二至四阶最少行方表以及二至十阶最少列例子的指定直方图和全部平衡物品动作。原始二元单位的分数为原审阅中符号单位的一半，分母也减半。
- 另外依照两种权重各自的负号数，直接计算各类对比值的直方图，在 $2\le t\le128$ 分别核对方表构造的奇偶类和中位数公式。二至九阶依次得到 $1/18,1/16,1/162,3/128,2/1089,5/256,13/33282,215/16384$。这些核验用到已证明的盒顶点归约，不是对大尺寸所有标号的逐一遍历。
- 为直接检验第 4 节在有限词上的优化，我取 $m=2,3,4$，词长 $L=64m^2$。第 $j$ 档取均值 $S=j/m$，质量正比于 $j\binom{2m}{m-j}$，$\kappa=(-1)^{j+1}$，使用该档所有固定均值词。三组例子依次匹配至三、五、七阶。普通位置有 $k$ 个负标号，若其中 $i$ 个是正字母，未归一化对比即 $2z-L+2k-4i$，其中 $z$ 为词的正字母总数。由交换性，遍历 $k=0,\ldots,L$ 和两种额外标号即可核完全部纯动作。依次得到最优增益与成对遗憾 $(3/10,1/30),(17/70,1/70),(19/90,1/126)$。各类最优时用户对比都严格随其取向而变。有限例子只检查等式及决策归约，统一量级仍靠前述证明。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 2,3 uv run --locked --offline python -B -W error - <<'PY'
"""Exact audit with integer arithmetic, no sampled rows or numerical solver."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm
import sys

if not __debug__:
    raise RuntimeError("assertions are required")
print(sys.version.split()[0])


def masks(m, k):
    for ones in combinations(range(m), k):
        yield sum(1 << j for j in ones)


def build(t, variant):
    # Rows represented by bit sets of their affirmative columns.
    m = (2*((t+1)//2)+1) if variant == "items" else t+1
    s = 1 << (m-1)
    if variant == "items":
        columns = [(0,1), (0,0)] + [(j,1) for j in range(1,m)]
        extra = [4]*s
    else:
        A = ((s//2 + int(m%2)) if variant == "square" else m)
        a = [A//m + int(j>=m-A%m) for j in range(m)]
        columns = [(i,sign) for i,w in enumerate(a) for _ in range(w) for sign in (1,0)]
        extra = [sum(1<<j for j,(i,b) in enumerate(columns) if i==0 or b)]*2 if m%2 else []
    M = len(columns)
    maps = [sum(1<<j for j,(i,b) in enumerate(columns) if ((x>>i)&1)==b)
            for x in range(2*s)]
    plus = [x for x in range(2*s) if (m-x.bit_count())%2==0]
    X = [maps[x] for x in plus]+extra
    Y = [maps[x^1] for x in plus]+extra
    # Both full histograms on all users, and every named item subset.
    def full(rows):
        return Counter(tuple((x>>j)&1 for x in rows) for j in range(M))
    assert full(X)==full(Y)
    ntests = 0
    for k in range(1, t+1):
        for h in masks(M,k):
            assert Counter(x&h for x in X)==Counter(y&h for y in Y)
            ntests += 1
    return X,Y,M,ntests


def balanced_profits(rows, y):
    # Row scores for X binary, never converted to signed entries.
    scores = [2*(x&y).bit_count()-x.bit_count() for x in rows]
    a = sorted(scores)
    n = len(a)//2
    return sum(a[n:])-sum(a[:n]), scores


def brute(t, variant):
    X,Y,M,tested = build(t,variant)
    N = len(X)
    if variant == "square":
        assert M==N==(1<<t)+2*int(t%2==0)
    if variant == "items":
        assert M==2*((t+1)//2)+2
    actions = list(masks(M,M//2))
    values = [(balanced_profits(X,y)[0],balanced_profits(Y,y)[0]) for y in actions]
    u = max(a for a,_ in values)
    assert u==max(b for _,b in values)
    w = max(a+b for a,b in values)
    # Matching upper guarantee via a fair lottery between swapped policies.
    assert 2*u>w and (u,w-u) in values and (w-u,u) in values
    delta = F(u,N*M)
    reg = F(2*u-w,2*N*M)
    if variant == "items":
        d = (M-2)//2
        assert reg==F(comb(2*d,d)-comb(2*d,d-1),2*M*4**d)
    print(variant,t,N,M,tested,len(actions),delta,reg)
    if variant == "five":
        assert tested==1585 and len(actions)==924
        assert delta==F(3,16) and reg==F(1,32)
        all_opt = []
        for rows in [X,Y]:
            users = set()
            for y in actions:
                score,v = balanced_profits(rows,y)
                if score==u:
                    assert v.count(0)==0 and sum(k>0 for k in v)==N//2
                    users.add(tuple(j for j,c in enumerate(v) if c>0))
            all_opt.append(users)
        assert all_opt[0]==all_opt[1]
        # Exactly one member per paired orientation in every differing subset.
        distinct = [h for h in masks(M,6)
                    if Counter(x&h for x in X)!=Counter(y&h for y in Y)]
        assert len(distinct)==64
        assert all(all(((h>>(2*j))&3) in (1,2) for j in range(6)) for h in distinct)
        assert all(a==b for a,b in values if a!=u and b!=u)
        print("score pairs", sorted(Counter(values).items()))
        print("common full set of optimal user assignments",len(all_opt[0]))
        print("distinguishing sixth subsets",len(distinct))


brute(5,"five")
for t in (2,3,4):
    brute(t,"square")
for t in (2,3,4,5,6,7,8,9,10):
    brute(t,"items")

def median_score(H):
    n = sum(H.values())
    need = n//2
    raw = 0
    for x,k in sorted(H.items()):
        raw += x * (k-2*min(k,need))
        need -= min(k,need)
    assert not need
    return raw


def square_edge(t):
    # Group identical weights. No iteration over 2**t rows.
    m = t+1
    s = 1<<t
    A = s//2 + m%2
    q,r = divmod(A,m)
    H = [Counter(),Counter()]
    for i in range(m-r+1):
        for j in range(r+1):
            field = A-2*(q*i+(q+1)*j)
            count = comb(m-r,i)*comb(r,j)
            H[(i+j)%2][field] += count
            if m%2:
                assert (m-2*(i+j))*field>0
    assert all(sum(h.values())==s for h in H)
    N = 2*A
    if m%2:
        assert H[1]==Counter({-x:n for x,n in H[0].items()})
        # The convex relaxation's four vertices up to the orientation symmetries.
        K = A-q
        pay = [(median_score(H[a]+Counter({x:2})),
                median_score(H[1-a]+Counter({x:2})))
                for x in (K,-K) for a in (0,1)]
        high = max(H,key=lambda h: sum(h[x] for x in h if x>0))
        def order_stat(rank):
            for x,n in sorted(high.items()):
                if n>=rank:
                    return x
                rank-=n
            raise AssertionError()
        lo,hi=order_stat(s//2),order_stat(s//2+1)
        assert 0<lo<=hi<=K
        predicted = F(lo+hi,2*N*A)
    else:
        pay = [(median_score(H[a]),median_score(H[1-a])) for a in (0,1)]
        B = sum(x*abs(k)*v for x,h in zip((1,-1),H)
                for k,v in h.items())
        predicted = F(abs(B),2*s*N)
        if m>=10:
            # |B_equal| > m/2 checked using exact integer comparisons.
            assert 2*A*comb(m-2,(m-2)//2) > m*m*(1<<(m-2))
    gain = max(a for a,b in pay)
    best = max(a+b for a,b in pay)
    assert (gain,best-gain) in pay and (best-gain,gain) in pay
    assert predicted==F(2*gain-best,2*N*N)>0
    return predicted


r = [square_edge(t) for t in range(2,129)]
assert r[5]==F(5,256)
print("square sizes",len(r),"through order 9",list(map(str,r[:8])))


def words(m):
    L = 64*m*m
    A = L//(2*m)
    b = F(1,2*m-1)
    # The tails correspond to mean S=j/m and sign kappa=+,-,+,...
    terms = [(j*comb(2*m,m-j),(-1)**(j+1),L//2+j*A) for j in range(1,m+1)]
    mass = sum(w for w,c,z in terms)
    assert sum(w*c for w,c,z in terms)==mass*b
    avg = F(sum(w*(2*z-L) for w,c,z in terms),mass*L)
    g = F(1,m)
    assert sum(w*(1-F(2*z-L,L)**2) for w,c,z in terms)/(mass*(L-1))<(g/8)**2
    # Fixed ordinary letters and an observed + special sign. Complementation
    # and replication do not affect equality on these representatives.
    tests = 0
    for r in range(2*m):
        cd = []
        for a in range(r+1):
            cross = sum(w*c*(comb(z,a)*comb(L-z,r-a)-comb(L-z,a)*comb(z,r-a))
                        for w,c,z in terms)
            cd.append(cross)
        assert all(x==0 for x in cd) if r<2*m-1 else any(x for x in cd)
        tests += len(cd)
    # Evaluate all 2**(L+1) pure actions using orbits under letter permutations.
    pairs = [[0,0] for k in range(L+1)]
    common = lcm(*(comb(L,z) for _,_,z in terms))
    for w,c,z in terms:
        multiplier = w*(common//comb(L,z))
        for k,row in enumerate(pairs):
            lo,hi = max(0,k+z-L), min(k,z)
            count = comb(k,lo)*comb(L-k,z-lo)
            total = 0
            p=q=0
            for i in range(lo,hi+1):
                t = 2*z-L+2*k-4*i
                p += count*abs(t+A*c)
                q += count*abs(t-A*c)
                total += count
                count = count*(k-i)*(z-i)//((i+1)*(L-k-z+i+1))
            assert total*multiplier==w*common
            row[0]+=multiplier*p
            row[1]+=multiplier*q
    unit = 2*(L+A)*mass*common
    opt = max(x for x,y in pairs)
    shared = max(x+y for x,y in pairs)
    assert [k for k,(x,_) in enumerate(pairs) if x==opt]==[0]
    assert [k for k,(_,y) in enumerate(pairs) if y==opt]==[L]
    assert all(x==pairs[L-k][1] for k,(x,y) in enumerate(pairs))
    assert [k for k,v in enumerate(pairs) if sum(v)==shared]==[0,L]
    oracle = F(opt,unit)
    regret = F(2*opt-shared,2*unit)
    assert oracle == (avg+g*b/2)/(2+g)
    assert regret == g*b/2/(2+g)
    print("fixed words",m,L,tests,len(pairs),oracle,regret)


for m in (2,3,4):
    words(m)
PY
~~~
