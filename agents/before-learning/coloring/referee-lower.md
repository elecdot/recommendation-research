# 图着色下界的独立复核

2026-12-25。复核时仓库基线为 `6e66108`，以下六个工作稿尚未纳入该提交。可用 SHA-256 前十二位核对版本。

| [主文](paper.tex) | [列表](lists.tex) | [组图](layer.tex) | [列团](cliques.tex) | [合并](conclusion.tex) | [上界](upper.tex) |
| --- | --- | --- | --- | --- | --- |
| bde6fb5ee935 | bc7522f5c384 | 1408a4922154 | 48a5dee80f49 | 1a4d1886a694 | 88503d01e249 |

**审稿结论。** 这两个普通简单图构造给出的下界成立，足以否定 Kushnir–Shapira 猜想 1.3 中关于 $k$ 一致的上界。组图构造单独足以否定全范围统一上界。列团构造还排除了把每个 $k$ 的适用区间缩小到任意正阈值以下的解释。逐个固定 $k$ 时关于 $1/\varepsilon$ 的线性结论仍成立。未发现需要改动主定理的反例。现有证明没有覆盖 $c/k$ 至 $1/(2k)$ 的全部过渡区，也没有给出逐边查询的匹配界。

## 猜想、优先权和适用范围

- [Kushnir 与 Shapira，RANDOM 2026 正式版，第 1、2 节](https://drops.dagstuhl.de/storage/00lipics/lipics-vol392-approx-random2026/html/LIPIcs.APPROX-RANDOM.2026.35/LIPIcs.APPROX-RANDOM.2026.35.html)以至少删去 $\varepsilon n^2$ 条无向边定义远图，要求随机顶点样本以至少 $2/3$ 的概率诱导出不可着色图。猜想 1.3 之后，他们另将 $C(k)/\varepsilon$ 列为中间目标。定理 1.1 的证明先定 $k$ 再选足够小的误差，构造无限多个图阶。因此最有说服力的反驳是，即使给定任意正函数 $\varepsilon_0(k)$，取 $\varepsilon\le\min(c/k,\varepsilon_0(k))$，本稿仍给出 $S_k(\varepsilon)\varepsilon/\log k\ge a\log k$。他们的引理 2.3 有随机图大集边密度与图扩张的先例，给出的是一个对数。
- [Xu，arXiv:2610.31489v2，定理 1.1](https://arxiv.org/pdf/2610.31489v2#page=2)给出绝对常数的 $O(k\log k/\varepsilon)$。与本稿相容。[Gishboliner 与 Shapira，arXiv:2508.16878v1，问题 2.8](https://arxiv.org/pdf/2508.16878v1#page=10)另问能否只付出多对数的颜色数依赖。本稿回答了这个子问题。
- [Bernasconi 等，arXiv:2608.00203v1，定理 6.2](https://arxiv.org/pdf/2608.00203v1#page=27)的约束检验上界含字母表的对数平方，但误差因子为 $\widetilde O(\varepsilon^{-7})$。[Shapira 与 Stagni，SODA 2024，定理 1.4 及第 4 节](https://www.math.tau.ac.il/~asafico/test-partition.pdf)的分区下界针对指定图的扩张，要求控制更多边密度，不能直接转成着色下界。[Ben-Eliezer 等，第 1、4 节](https://www.math.tau.ac.il/~krivelev/testkcol.pdf)分别分析不同查询方式和平均度，比较时要区分按顶点计费、逐边查询、查询邻居。
- 检索了作者公开[论文目录](https://www.math.tau.ac.il/~asafico/papers.html)、会议正式版、网页和 arXiv 全文索引，关键词包括作者名、猜想、dense CSP subsampling、robust non-k-colorability、tolerant testing 和带列表的着色。没找到在同一模型先给出本下界的原始结果。未公开、刚更新或未收录的稿件仍可能影响优先权。标准线性映射、团转化列表、随机图大集边数各自无需声称首创。

## 逐项尝试推翻下界

### 1. 先固定映射，再揭示角色

取 $A_0=10^7$、$\gamma=10^{-3}$、$c_1=\gamma\exp(-6001)$ 即可同时满足三处概率要求。这些数字只用于检查常数选择的顺序。

1. 独立实验中单个颜色的上尾指数为 $A_0\alpha\log(\alpha 2^{40}/e)>10.607$。对 $k^6$ 个组色对求和仍趋零。事件对所有颜色同时有效，所以事后按着色选代表锚点也安全。
2. 堆叠矩阵选 $h$ 个块时，失败概率的对数至多为 $[0.051752-1/4]\log k+O(1)$。满行秩会传给所有更小的块集。因此存在同一组确定映射适用于每组。给定组内至多 $h$ 个不同下标，右端向量在两个实验中同为独立均匀的字串，经过确定性的取列表操作仍同分布。重复抽中同一行的副本只复制先前的字串。
3. 可先取独立于列表的随机结构及有序无放回角色序列，再把每个新名字映射到下一个角色。即使下一名字依赖已见列表和测试器随机数，这一过程与预先均匀置换等价。应当条件于预抽的角色序列，切勿条件于依赖列表的自适应名字序列。共同扩张及补孤点后每组的顶点份额至多 $t/n_0$。超过 $h$ 次命中任一组的概率至多 $k^5(e c_1/\gamma)^{h+1}\le k^{-1}$。额外信息可包含组图或列关联结构，但不能包含未检视名字的角色对应表或全部锚点的实际邻居名单。
4. 令 $\rho_Y,\rho_N$ 为两个实验各自不满足承诺的概率。一项两侧错误至多 $1/3$ 的测试，在两种未条件化混合上的接受率之差至少为 $1/3-2(\rho_Y+\rho_N)/3$。因此可先分析未条件化的全变差，再使用高概率承诺。对标准诱导子图测试，还可直接得到独立实验平均拒绝率 $\le\rho_Y+\mathrm{TV}$。条件于独立图确实远后，平均拒绝率至多再除以 $1-\rho_N$，故存在单张远图使拒绝率趋零。这个推论消除了从混合实验到原猜想最坏输入的疑问。

### 2. 组图中尝试重复锚色、放弃列表及分散用色

独立双胞胎占用同一外部邻域。在全局最优着色上逐类改为同一种最佳回应，先前统一的类不会重新分裂，总损失也不会增大。故每条带权边的代价恰为权重乘积。锚点若缺 $B$ 色，至少花 $BW^2$，其余每个违背代表列表的行另花至少 $W$。不必证明代表唯一。

植入时先限定各前缀请求数，失败概率至多 $q\exp[-M/(3q)]$。贪心步之前不能查看通向未来的边。在此前提下，不同候选色考查互不相交的旧组集合，可用颜色数期望至少 $\tfrac12 k^{3/4-8a_0}=\tfrac12 k^{0.67}$。失败概率可对至多 $k^5$ 步求和。

独立时对 $u\ge L$，固定集合的失败率乘集合数至多 $\exp[u(\log(ea_0k/100)-(100/32)\log k)]$，可对全部 $u$ 一致求和。转移两项质量时只有它们之间的边产生二次项，系数非正。取较小的端点值直到仅余一个分数项，再用 $\lfloor z/b'\rfloor\ge z/(2b')$，确得 $pz^2/32$。缺失色不受列表限制，应用上限 1。这样小质量颜色总计仍不超过 $0.0022M$。另扣掉代表违规的至多 $\beta pM$，余量超过 $M/2$，给出 $pM^2t^2/(128k)$ 的代价，严格大于假设。可取 $c_2=\beta a_0/9$。

### 3. 列团中尝试恶意重排、少量缺色和绕开列表

植入时必须先定组色，再抽列关联。每个颜色的组数超过 $1.1M/k$ 的总概率为 $k\exp[-\Omega(k)]$。固定这些组色后，可用矩阵不同格使用互不相交的独立关联变量。各格可用概率下界是 $k^{-0.825-o(1)}\ge k^{-0.9}$。若 Hall 失败，在一侧可取 $j\le\lceil k/2\rceil$ 个点，同另一侧 $k-j+1$ 个点间无边。稿中计数的几何比 $k^2\exp(-k^{0.1}/2)$ 比任何负幂都小，足够对 $100k$ 团求和。

独立时，若任一团重复用色，单条冲突已付 $w^2\ge C_0 M t w\log k$。否则按锚重命名，枚举所有列团排列即可，无须独立枚举锚排列。对每个固定排列，所有 $(i,c)$ 的计数彼此独立。指数下界 $0.75-\nu+\nu\log(\nu/0.75)=0.7423799\ldots>0.73$。使用 $\binom{Mk}{2M}\le(ek/2)^{2M}$，总坏概率至多 $\exp[(-44\log k+O(1))M]$。此处不能先选最优排列再宣称独立，原稿的并集顺序正确。

轻组色对至多容纳 $2\alpha Mt$ 个合规行。其余每行至少有一种冲突，行的另一端是列或锚，按行求和不会双计。锚重 $W\ge C_0w\log k$ 保证仅违背列表也足够贵。可取 $c_3=(1-2\alpha)\nu/(9C_0)$。这部分概率只依赖 $k$，与 $w$ 无关。

### 4. 极小误差、任意大图阶及有限个小 $k$

第一段 $M\asymp\log k/\varepsilon$。切换时未取整的 $w$ 至少为 $(c_3/c_2)t k^3$，大于 $w_0=O(tk^2\log k)$。第二段 $n_0\asymp M w\asymp t\log k/\varepsilon$，而组数固定为 $k^2$。无论 $1/\varepsilon$ 增长多快，抽样风险中都不会多出与之成正比的并集项。若 $r=\lfloor n/n_0\rfloor\ge1$，扩张后距离恰乘 $(rn_0/n)^2>1/4$。两段都预留了四倍距离。

有限例外处原稿缩小 $c$ 的处理有效。也可以保留 $c=c_2/8$。对 $\varepsilon\le1/(16k^2)$ 且 $n\ge4k$ 用稿中小部图，其余有限例外 $k<K_0$ 上取完全图和空图。此时 $D_k(K_n)\ge 1/(2k)-1/(2n)\ge1/(4k)$，且 $\log^2(2k)/\varepsilon\le16K_0^2\log^2(2K_0)$，只需把下界前系数减小到保证至少检查一个顶点。

### 5. 补充审查有限图阶及十点例子

[有限图阶附录](finite.tex)（`fa5f423ba303`）的单侧命题成立。关键是测试器始终接受可着色输入。对固定的 $n$，可同时丢弃所有正例上导致误拒的零测随机种子。任何可着色的观察记录都能用孤点补足，因此此时测试器不能拒绝。大图情形可取 $B\ge4A/c$ 和 $c'\le c$。小于 $2k$ 的图阶直接用完全图。中间的高密度随机图中，任一着色至少有 $n^2/(4k)$ 个同色对，固定着色的失败指数 $Dn\log k/16$ 足够对全部 $k^n$ 个着色求和。

确定模式的那一段，给定各组命中数，排列确实按组独立且均匀。$d<t$ 保证不同循环起点不会选出相同模式，故每个旧组对同一模式最多占一个候选颜色。不同模式之间可以有相关性，在同一组内并集估计即可。建议明确一下，末段循环补齐仅用来选模式，真正分配颜色的只有末段原来的行。当 $s_i=t$ 且 $d$ 不整除 $t$ 时，补取的位置可能已经着色。这个澄清无需改动构造。

[十点例子](example.tex)（`fd2a35a98bcc`）中，奇校验时前两式唯一确定的颜色和第三行之间恰有一条需要删的锚边。去掉一个三角形顶点后用两种色覆盖三行，去掉一个锚点后可用其空出的颜色。穷举也确认了所有真诱导子图均可着色。

## 上界交叉复核

对称表在同一顶点的任意标签对上取零，保证逐点最佳回应和导数公式正确。配对对称化先固定交并集，对差集作随机配对和独立定向，再在未用顶点平均补符号。减去固定成员后，上确界中有零，故双向绝对值的期望至多是单向的两倍加固定成员的均方根。局部估计下尾按最优均值 $z$ 控制，$z=0$ 的坐标恰为零。

逆向链的关键是相邻对具有所需边缘律，不能用 $(X,G_j)=(X,Z^{b_j})$ 替代。对新鲜观测有 $bU_j(b)=I(X;Z^b)-I(G_j;Z^b)$。随 $j$ 非增来自数据处理，随 $b$ 非增来自可交换性。按奇偶望远镜求和，内部正项用更大的 $b$，合计至多 $2D$。吸收 $1/64$ 项后得到 $128D/63$。式 (7) 的比较正确使用了一次后验重抽。$3/8<1$ 足以控制累计误差。最后 $\eta^{-3/4}$ 可积，倍增尺度的因子可求和。容错检验只需固定比例间隙，和全范围加性估计要分开表述。

## 可选的定量加强

以下是复核中另外推导的上界，不影响前述主定理判断。用同一条逆向链，可以把命题中隐含的 $C_\xi=O(\xi^{-4})$ 改到 $O(\xi^{-2}\log(2/\xi))$。这里没有尝试证明该因子最优。

沿用 [上界](upper.tex) 的记号。令 $P_v$ 为给定 $G_v$ 的条件期望，$\|a\|_{2,m}^2=m^{-1}\sum_i a_i^2$，取 $Q\le b_0\le Q+3$ 为三的倍数，链深取 $J+R$。定义

$$
 W_j=\mathbb E\frac1m\sum_i w_j(f_i),\qquad
 w_j(z)=\begin{cases}
 z^2/u_j & z<u_j/128,\\
 z & u_j/128\le z\le128u_j,\\
 u_j^3/z^2 & z>128u_j.
 \end{cases}
$$

按几何级数有 $\sum_j W_j\le C\bar f$。对 $v\ge j$，从真实目标抽 $b_v$ 次得到中位数估计 $T_v$，有 $\mathbb E\|F_j-g_j(T_v)\|_{2,m}^2\le C u_v W_j$。中间范围直接用式 (2a) 和 Lipschitz 性。两端真值为零，要有非零估计，分别要求偏差至少 $u_j/128$ 或 $z/2$。式 (3) 配合 $g_j\le64u_j$ 和 $u_v\le u_j$ 给出该界。

对有限下标集 $I$ 记 $H_I=\sum_{j\in I}F_j$。每个坐标对同一 $T_v$ 只有至多四个非零差项，所以 $H_I$ 的直接估计均方误差至多 $C u_v\sum_{j\in I}W_j$，其中 $v\ge\max I$。令 $d_v=\mathbb E\|H_I-P_vH_I\|_{2,m}^2$。用 $G_v$ 形成上述估计，插入后验目标 $X'$ 并用平方误差的正交投影最优性，得

$$
 d_v\le 4d_{v+1}+C u_v\sum_{j\in I}W_j .
$$

这里给定 $G_{v+1}$ 时 $X,X'$ 独立同分布，故两份 $H_I$ 之差的均方恰是 $2d_{v+1}$。从链顶 $d_{J+R+1}=0$ 展开，因 $4/64<1$，有 $d_v\le C u_v\sum_{j\in I}W_j$。

现分解 $\sum_{j=0}^J P_{j+R}F_j$，将同一 $t$ 的差分合并。取 $I_t=[t-R,t-1]\cap[0,J]$ 的整数点，令

$$
 A_t=\mathbf 1_{t\le J}P_t F_t+(P_t-P_{t-1})H_{I_t},\qquad
 \sum_{t=0}^{J+R} A_t=\sum_{j=0}^J P_{j+R}F_j .
$$

空集项为零。马尔可夫性给出 $P_{t-1}P_tH=P_{t-1}H$，故差分均方至多是 $H_{I_t}$ 在 $t-1$ 处的 $d_{t-1}$。结合 $b_tu_{t-1}=64b_0$、每个 $j$ 仅出现在 $R$ 个集合中，以及 $g_t^2\le64u_tg_t$，得到

$$
 \sum_t b_t\mathbb E\|A_t\|_{2,m}^2\le C(1+R)Q\bar f .
$$

每项只需观测 $(G_t,G_{t-1})$，其与 $X$ 的互信息仍为 $k_t$。按式 (4) 一次 Cauchy–Schwarz 给出符号内积和上界 $CQ\sqrt{(1+R)\bar f/m}$。余项沿原稿 (6)、(7) 从 $j+R$ 开始求和，至多 $C8^{-R}\bar f+u_J$。令 $J\to\infty$，再取 $R=\lceil\log_8(B\xi^{-1}\sqrt{m/(s\eta)})\rceil$，$B$ 为足够大的绝对常数。积分并对倍增尺度求和得到

$$
 C Q\sqrt{\frac{\varepsilon}{s}\log(2B/\xi)}
 +C\xi\varepsilon/B.
$$

这里使用 $\int_0^1\eta^{-1/2}\sqrt{1+\log(1/\eta)}\,d\eta<\infty$ 及 $\sum_{a\ge0}2^{-a/2}\sqrt{1+a}<\infty$。选择上述量级的样本即可。取截断值 1 可得全范围加性误差推论，图的距离上界较小时还可取更小截断值。

## 有限算例和复现

下列算例只检验局部步骤。实验无外部数据或随机种子，使用根 uv 环境 Python 3.12.16。把文末代码从仓库根目录传给 `uv run --offline --no-sync python -` 即可复算。

- 三个字串位取 $U,V,U\oplus V$ 或三个独立公平位，每行两个副本，另有锚和孤点。穷举全部名字置换和字串。增强观察的前三个深度的全变差为 $0,0,1/14$。第三次后须恰好看到三种行，概率 $8/\binom83=1/7$，此时奇偶约束的条件全变差为 $1/2$。
- 穷举四点图的 64 种边集和三色着色，权重 $(1,2,1,2)$ 的压缩最优值均等于展开图最优值。五点图的 248832 个边集与权重组合均满足转移结论。
- 一个三色列团、三个锚、两行组，每组列表依次为三个不同单元素集，列和锚权重都为 2。64 种关联下，穷举锚和列的全部着色，逐行取最佳回应，均达到重复色或重组色对给出的下界。
- 对 $2\le t\le7$ 的 133 组 $(t,d,s_i)$，枚举全部排列，得到每个模式的请求概率恰为 $\lceil s_i/d\rceil/\binom td$。十点例子的 8 种校验位全部符合预期。

```python
from fractions import Fraction as F
from itertools import permutations, combinations, product
from collections import Counter
from math import log as ln, e
A=10**7
ell=40
alpha=1e-7
gamma=1e-3
print('row-tail exponent',alpha*A*ln(alpha*2**ell/e))
print('rank union exponent',gamma*ln(e*(A+1)/gamma)+ell*gamma*ln(2))
print('hit exponent upper',5+gamma*(-6000))
print('greedy exponent',0.75-8*0.01)
print('discard fraction upper',200/0.01*(alpha+1e-8))
nu=1.e-3
r=0.75-nu+nu*ln(nu/0.75)
print('column-tail exponent',r,'union exponent plus o(1)',100+2-1.46*100)
print('c2, c3',1.e-8*1.e-2/9,(1-2*alpha)*nu/(9*100))

# Toy hidden lists. Two copies of each of three roles, plus anchor, isolate.
# Reveal full role and its list (one bit) when a row is chosen.
def trace(permutation, bits):
    available = list(range(8))
    index = 0
    observed=[]
    for step in range(3):
        name=available.pop(index)
        role=permutation[name]
        bit=bits[role//2] if role<6 else 2
        observed.append((name,role,bit))
        index=(name+role+2*bit) % len(available)
    return tuple(observed)
c=Counter()
for p in permutations(range(8)):
    for b in product((0,1),repeat=3):
        c[trace(p,b)] += 1-2*(sum(b)%2)
for depth in (1,2,3):
    d=Counter()
    for path,v in c.items(): d[path[:depth]]+=v
    print('enhanced transcript TV',depth,F(sum(map(abs,d.values())),2*40320*8))
    assert F(sum(map(abs,d.values())),2*40320*8)==[0,0,F(1,14)][depth-1]

def edge_sets(n):
    edges=list(combinations(range(n),2))
    for mask in range(1<<len(edges)):
        yield [ij for i,ij in enumerate(edges) if mask>>i&1]
def cost(edges,x,w):
    return sum(w[i]*w[j] for i,j in edges if x[i]==x[j])
weights=[1,2,1,2]
owner=[i for i,w in enumerate(weights) for _ in range(w)]
for edges in edge_sets(4):
    expanded=[(i,j) for i,j in combinations(range(6),2) if (owner[i],owner[j]) in edges]
    assert min(cost(edges,x,weights) for x in product(range(3),repeat=4)) == min(cost(expanded,x,[1]*6) for x in product(range(3),repeat=6))
print('verified twin optima',2**6)
V=list(product(range(3),repeat=5))
for edges in edge_sets(5):
    def quadratic(v): return sum(v[i]*v[j] for i,j in edges)
    minima={s:min(quadratic(v) for v in V if sum(v)==s and v.count(1)<=1) for s in range(11)}
    assert all(quadratic(v)>=minima[sum(v)] for v in V)
print('verified mass transfers',2**10*len(V))

# One column clique with k=3. W=w=2. Two groups with lists {0},{1},{2}.
# A repeated color on anchors or columns costs at least four.
# Each light pair serves exactly one compliant row, threshold at one neighbor.
assignments=list(product(range(3),repeat=3))
for incidence in product((0,1),repeat=6):
    best=10**8
    for anchor in assignments:
        for column in assignments:
            subtotal=4*(sum(anchor[i]==anchor[j] for i,j in combinations(range(3),2))+
                        sum(column[i]==column[j] for i,j in combinations(range(3),2)))
            for g in range(2):
                for row in range(3):
                    subtotal+=2*min(sum(anchor[i]==c and i!=row for i in range(3))+
                        sum(column[j]==c and incidence[3*g+j] for j in range(3)) for c in range(3))
            best=min(best,subtotal)
    assert best >= min(4,2*sum(incidence))
print('verified column bounds',2**6)

# Extended pieces determine patterns only. Count requests for all group sizes.
from math import comb
cases=0
for t in range(2,8):
    orders=list(permutations(range(t)))
    for d in range(1,t):
        for s in range(t+1):
            freq=Counter()
            for order in orders:
                patterns=[frozenset(order[(i+h)%t] for h in range(d)) for i in range(0,s,d)]
                assert len(patterns)==len(set(patterns))
                freq.update(patterns)
            assert all(n*comb(t,d)==len(orders)*((s+d-1)//d) for n in freq.values())
            cases+=1
print('verified pattern symmetry',cases)

# Four anchors, three triangle vertices, three rows. Test odd instances
# directly for colorability, also after deletion of each vertex / one edge.
def is_colorable(edges,removed=None):
    vertices=[i for i in range(10) if i!=removed]
    colors={}
    def extend(r):
        if r==len(vertices):
            return True
        i=vertices[r]
        for c in range(4):
            if any(c==c0 and (i0,i) in edges for i0,c0 in colors.items()):
                continue
            colors[i]=c
            if extend(r+1):
                return True
            colors.pop(i)
        return False
    return extend(0)
for y in product((0,1),repeat=3):
    edges=set(combinations(range(4),2))|set(combinations(range(4,7),2))
    edges.update(product(range(4,7), range(7,10)))
    for a,b in product((0,1),repeat=2):
        edges.update((2*a+b,7+i) for i,z in enumerate((a,b,a^b)) if z!=y[i])
    assert is_colorable(edges)==(sum(y)%2==0)
    if sum(y)%2:
        assert all(is_colorable(edges,i) for i in range(10))
        assert is_colorable(edges-{(2*y[0]+y[1],9)})
print('verified ten-vertex parity cases',8)
```
