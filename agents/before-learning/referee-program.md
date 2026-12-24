# 三篇独立论文的交叉审阅

2026-12-25（UTC+8） · 审阅版本 `c4f5082` · [委托边界](opening.md) · [研究首页](README.md)

**按委托允许转向相邻领域的约定，本轮已达到“有独立贡献值得冲击相关领域顶会顶刊”的门槛。** 我把公开问题的分量、相对最近结果的增量和证明能否独立复核放在首位。据此首选 [coloring](coloring/paper.pdf)，其次 [queries](queries/paper.pdf)。两篇各有独立的理论计算机科学投稿理由。若首要标准改为直接回答推荐系统在学习前损失了什么信息，我会首选 [intersections](intersections/paper.pdf)。三篇都未发现推翻主定理的错误。以下是内部审阅，不能代替外部同行评议或保证优先权、录用和实际推荐效果。

## 一、coloring 的短证明能否成立

我按 [upper.tex](coloring/upper.tex) 和 PDF 中的引理 3 审查。`chain.tex` 没有被定稿引用。最容易错的地方是把两个样本**无条件**共享的信息换成某个条件互信息，或默许第二批来自重抽的目标。以下推导完全不引入重抽的随机变量，可以单独核对式 (3)。

记 $Y=E[X\mid A]$、$R=E[Y\mid B]$。由条件期望的正交性，

$$
E\langle X,F\rangle =
E\langle X-Y,F-V(A)\rangle+
E\langle Y-R,F-V(B)\rangle+
E\langle R,F\rangle .
$$

前两项各按绝对值计，至多为 $2E\|F-V(A)\|_1$，因为两个残差的坐标均在 $[-2,2]$ 且 $(X,A),(X,B)$ 同分布。任意确定向量 $v$ 满足

$$
E\exp\langle v,Y\rangle \le E\exp\langle v,X\rangle
=\prod_i\cosh v_i \le \exp(\|v\|_2^2/2).
$$

固定 $B=b$，对 $P_{A\mid B=b}$ 与 $P_A$ 用相对熵变分下界，测试函数取 $\langle R(b),Y(A)\rangle$。所得下界为 $\|R(b)\|_2^2/2$。平均后即 $E\|R\|_2^2\le2I(A;B)$，最后一项用柯西不等式即得式 (3)。这也说明原稿的后验抽样正确，原稿的 $E[X'\mid B]$ 就是上述 $R$。若误用 $I(A;B\mid X)$，取单个符号且 $A=B=F=X$，右端会变成零。

式 (4) 用 $J(b)=I(X;Z^b)$ 可直接复算。条件独立同分布给出 $I_b=2J(b)-J(2b)$，因此至第 $d$ 层的和恰为 $2J(b_0)/b_0-2J(2b_d)/(2b_d)$，且 $J(b_0)\le b_0J(1)$。这一步允许不同层复用同一无限序列。[Dębowski 式 (12)](https://arxiv.org/pdf/0810.3125#page=7)已有块熵恒等式，[Zhou、Tian 与 Liu](https://arxiv.org/pdf/2201.12192#page=5)已有跨尺度随机链。本文值得强调的是用同层估计误差换取两批之间的互信息，再按损失值分层。单独的熵恒等式没有新颖性。

我还检查了三个可能丢掉对数或引入循环依赖的环节。

- 先给定父图和 $t<1$，再取所有满足权重上下界与最优响应的类。这一步使类与随机子集脱钩。无自环保证改变一个标签的公式精确，封顶后的有限条二次曲线下包络可逐段积分。两份不放回样本在对称差上配对翻转可恢复原条件分布。补入未用坐标的独立符号只会增大期望绝对上确界。
- $z=0$ 时真正的最小动作几乎必然给出零。$0<z<u_j/8$ 时，估计最小值错入第 $j$ 层，必有一个固定真最小动作的经验均值达到 $u_j/2$。故只需控制其上尾，避免再付一遍 $k$。取 $b_0\ge4$，$(2ez/u_j)^{b_0/2}/(z/u_j)^2\le64(e/4)^{b_0/2}=O(b_0^{-2})$。另一侧用式 (2a)。两侧几何求和为 $O(z)$，式 (7) 的平方范数只需 $g_j^2\le2u_jg_j$。
- 代入 $b_0=\lceil A_1 Q\sqrt{m/(s\eta)}\rceil$，两个主项都带 $(s/m)^{1/4}\eta^{-3/4}$。端点积分为 4，逆向倍增的父图规模给出有界几何和。未见遗漏 $\log(1/\varepsilon)$ 或 $\log n$。每层的两批是证明工具，实际测试只读一次均匀诱导子图。

## 二、两种下界各自做了什么

[Kushnir 与 Shapira 定理 1.1、猜想 1.3、引理 2.3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol392-approx-random2026/LIPIcs.APPROX-RANDOM.2026.35/LIPIcs.APPROX-RANDOM.2026.35.pdf#page=4)已用随机图、大集合密度和放大得到 $\Omega((\log k)/\varepsilon)$。[Xu v2 定理 1.1](https://arxiv.org/pdf/2610.31489v2)的上界为 $O(k\log k/\varepsilon)$，固定 $k$ 时已得到逆线性。本文最值得投的结论是在 $k\ge2$、$0<\varepsilon\le c/k$ 时，最优顶点样本量为 $\Theta(\log^2(2k)/\varepsilon)$，上下界常数均与 $k$ 无关。它否定猜想中常数与 $k$ 无关的上界，并肯定回答 [Gishboliner 与 Shapira 问题 2.8](https://arxiv.org/pdf/2508.16878#page=10)中特别提出的多对数依赖问题。整个非空区间的精确联合阶仍未给出。

1. [共同构造](coloring/lists.tex)把同组约 $\log k$ 个局部限制藏进锚点团的普通边。给抽样者额外透露已查顶点角色、清单和独立生成的其余边，仍无法从未查名字定向找同组成员。补足到固定长度后，角色序列等价于均匀不放回样本。每组至多 $h$ 行时联合清单分布严格相同。满秩只需对同一套映射的行子集做一次并集界，超额抽中和独立实验中的清单计数才对组数做并集界。先用原分布比较，再扣掉两边不满足承诺的概率，顺序正确。
2. [第一种图](coloring/layer.tex)揭示第二个对数的来源。组间随机图提供约 $(\log k)/\varepsilon$ 个组，揭露一个组还需约 $\log k$ 行。一个低成本着色可能让组内各行使用不同颜色，让锚点重色，或直接付费违背清单。重色缺失数不超过 $\beta pk$，丢弃的违规行比例不超过 $\beta p$。把其余每色质量逐对移至约束端点不会提高组间代价，小质量颜色合计不足 $M/4$，剩余部分至少付 $pt^2M^2/(128k)$。三种做法都无法把成本降到假设的阈值以下。这已足以沿一列联合参数反驳统一上界，单独使用却无法保证每个大 $k$ 下任意小的距离。
3. [第二种图](coloring/cliques.tex)补上更强的量词。把组数固定为 $k^2$，用权重 $w$ 稀释行，同时让违约代价线性增加。单纯补孤点会把距离按稀释比例的平方缩小。给定植入行颜色后，同团各列和颜色的可用性由不交的独立边决定，Hall 并集界足够。反向只能对**预先固定**的列排列声称各 $N_{ic}$ 独立，再对全部排列并集。指数中 $1.46C_0>C_0+2$，足以支付该选择。重色的 $w^2$ 代价及清单罚重 $W$ 也足够。由此才能在固定的大 $k$ 让 $\varepsilon$ 任意趋零，仍有一致的额外对数。

[拼接](coloring/conclusion.tex)中跨过 $M_1=k^5$ 时所需 $w$ 已至少为常数倍的 $tk^3$，超过 $w_0$。整数放大再补孤点最多损失四倍距离。我的评价是第一种图给出主要反例，第二种图使结论经得住对“充分小”的最严解释。两者共享关键构造，合起来是一项结果。允许两侧出错的自适应下界限于足够大的 $n$，[所有规模的补充结果](coloring/finite.tex)只证单侧。显式抽样常数含 $e^{-6001}$，对现实样本量几乎没有指导意义。结果也没有确定单边查询数或快速求解方法。

[高元推论](coloring/higher.tex)和 [Bernasconi 等定义 1.3、定理 6.2 与第 7 节](https://arxiv.org/pdf/2608.00203#page=27)的布尔可满足性和 $n^r$ 分母一致。$r^5\log^2(2k)/\varepsilon$ 支持其逆线性测试问题，对元数最优指数和无封顶的加性估值需另作判断。

## 三、另外两篇的独立分量

### queries

**在 $N$ 个顶点的稠密图中，以 $\varepsilon N^2$ 加性误差估计最大割最优值，即使自适应选边也需要 $\Omega(\min\{N^2,\varepsilon^{-4}\})$ 次查询。** 达到已知上界，偶数 $N$ 时仅用已知度数 $N/2-1$ 的正则图便能证明。 [He v2 的定义 5.1、引理 7.5 与评注 7.6](https://arxiv.org/pdf/2611.00682v2#page=38)已给出隐藏符号实验、可预测查询向终端后验计费、非自适应四次阶和自适应三次下界。[Bei 与 Wu 定理 4 及第 8 节](https://arxiv.org/pdf/2611.03468#page=32)明确留下自适应逐边问题。[Bender 与 Krauthgamer](https://arxiv.org/pdf/2611.03205)已有最优顶点抽样。把顶点数平方不能推出逐边下界。

我重点检验了算法先读完整星形邻域、再根据回答选点的可能性。[噪声控制](queries/noise.tex)按每个方向的可预测增量和前缀方差做界，再对支持集取并，未把最终查询图当作独立固定图。[连续后验](queries/posterior.tex)对低度点积分，边际对数密度的正协方差项由 $QQ^\top\preceq D+\xi I$ 控制，负对角项来自似然本身，抵消后余量可随固定 $a$ 选择。停止在首次违规的回答**之后**，该步的前缀仍好。[散度证明](queries/transcript.tex)用 $p_1=O_a(1/q)$ 乘上剩余至多 $O_a(B/q)$ 的代价，取消提前停止后的总散度仍是 $O_a(B/q^2)$。正则图归约能将一条图查询模拟成至多一个新符号请求。这条主线足以独立支撑定理。

[二值附录](queries/binary.tex)直接处理 He 的模型，加强了可比性。这里勘误一处，A.4 选择 $\gamma,c_a$ 的 “Section 1” 应指 A.1。二值证明和连续证明共用前缀噪声界，不能视为完全独立的双重验证。公开主张应限于最坏情形加性估值的阶，有限输入自适应仍可获益。用户物品表的零假设检测、容错检测和交付分组是三个不同任务，首项依赖精确无噪声读数。在每行每列均值为一半的二值表中，精确零增益假设本身为空。

### intersections

**最值得投的是两个带标识的 Gram 算子共同约束下，符号范数的锐阶及保持两侧恒等式的二值构造。** [Kirkland](https://server.math.umanitoba.ca/~kirkland/actor_event_paper_revised.pdf)和 [Kim 与 Kirkland](https://doi.org/10.1016/j.laa.2022.03.001)已有双投影碰撞及奇异空间结构。[Aksoy 等第 4.2.3 节](https://sinanaksoy.com/publication/aksoy-2023-scalable/aksoy-2023-scalable.pdf#page=18)已有下游统计量区分这类表。[Nikiforov](https://arxiv.org/pdf/0912.0336)研究单个矩阵的割范数和谱。仅给出一组投影碰撞或一个变化的决策量，增量有限。

[不等式](intersections/inequality.tex)的关键是同时固定左右坐标后的对角块比较。截断迹避免为全部小奇异方向付费，乘子估计在 $p=1/4,3/4$ 的因子均为 $\sqrt{\pi/8}<1$，两个权重窗口各以 $dt/t$ 积分为 8。这使 $b^2\log(e/b)$ 强于仅一侧可保证的二次阶。[匹配例](intersections/lift.tex)中掩码两种交叉概率相等，两个独立细坐标使交叉均值分解，故细尺度的逐项 Gram 恒等式保留。把残差范数压到最小行列均值几何平均以下，能保持最优值，再加正扰动可使最优分组唯一，整体换号视为同一分组。**即使已知全部最优分组，估值仍可能相差任意倍数**，这比只讲数据不可恢复更有力。

外推限制较重。极值例允许复制行列，使用精确带编号的双侧计数。最坏例不代表常见情况。按[已提交的汇总表](intersections/survey.tex)，对同一批 2,000 人和 10 项分别考察 9 个阈值，双投影均通过唯一恢复秩检验，单侧在五个内部阈值存在决策差距。此处仅审查论证与汇总，没有接触个人记录或重跑档案求解。该观察没有验证极值阶在真实人群中普遍出现，也没有给出利用原始边或奇数步传播的 LightGCN 上限。若投综合理论会议，这篇比前两篇更需向读者证明问题本身的普适价值。

## 四、独立反例搜索与复核范围

以下检验只针对式 (3) 和式 (4)，不调用稿内程序。取两个独立公平符号作为四个状态。每个状态的条件伯努利概率取 $0,1/8,\ldots,1$，块长取 $1,2,4,8$。给定每个坐标的四个目标值次序，绝对误差的最佳估计用后验中位数。相邻目标值的每个间隙，对应的风险系数是各观测下间隙左右两侧联合概率较小者之和。由此扣除四倍最小风险后，剩下一个关于有序目标值的线性式。将其系数投影到单调锥，得到该次序内单位球上的最大值。穷举次序即覆盖实值目标，负向由取反覆盖。各坐标分别最大化后按平方和合并，均匀四态的二范数带来因子 4。

在根项目 Python 3.12.16 下，26,244 个信道和块长组合含 36 个零信息情形，未见违反。正信息情形中，扣除估计项后的最大值与式 (3) 根号项的比值最高约 0.851856，式 (4) 有限求和恒等式的最大绝对残差为 $2.36\times10^{-16}$。对数和最终比值用浮点计算。这些仅是有限检查，普遍性来自第一节证明。复核时将以下代码存入 `/tmp/lightgcn-referee-program.py`，在仓库根运行 `.venv/bin/python /tmp/lightgcn-referee-program.py`。

```python
from itertools import combinations, permutations, product
from math import comb, fsum, log, sqrt


def projection_squared(values):
    blocks = []
    for v in values:
        blocks.append((v, 1))
        while len(blocks) > 1:
            a, m = blocks[-2]
            b, n = blocks[-1]
            if a * n <= b * m:
                break
            blocks[-2:] = [(a + b, m + n)]
    return sum(a * a / m for a, m in blocks)


signs = list(zip(*product((-1, 1), repeat=2)))
orders = list(permutations(range(4)))
D = 8
peak = error = checks = zeros = 0
for P in product(range(D + 1), repeat=4):
    info = {}
    for b in (1, 2, 4, 8, 16):
        total = 4 * D**b
        rows = [[comb(b, j) * p**j * (D-p)**(b-j) for p in P] for j in range(b + 1)]
        info[b] = fsum(x/total * log(4*x/sum(r)) for r in rows for x in r if x)
        if b == 16:
            continue
        info[-b] = fsum(
            x/total**2 * log(x/(sum(r)*sum(s)))
            for r in rows for s in rows if (x := 4 * sum(a*c for a, c in zip(r, s)))
        )
        risk = {}
        for j in (1, 2, 3):
            for S in combinations(range(4), j):
                left = [sum(r[i] for i in S) for r in rows]
                risk[S] = sum(min(z, sum(r)-z) for r, z in zip(rows, left))

        def best(sign):
            def score(order):
                c = [0]
                for j in (1, 2, 3):
                    S = tuple(sorted(order[:j]))
                    c.append(-sum(sign[i] for i in S)*(total//4) - 4*risk[S])
                c.append(0)
                return projection_squared(x-y for x, y in zip(c, c[1:]))
            return max(map(score, orders))

        num = 4 * sum(best(row) for row in signs) / total**2
        den = 2 * info[-b]
        checks += 1
        zeros += den == 0
        assert num <= den + 1e-13
        if den > 0 and num/den > peak:
            peak, example = num/den, (P, b)
    residue = sum(info[-b]/b for b in (1, 2, 4, 8)) - 2*info[1] + info[16]/8
    error = max(error, abs(residue))
print(checks, zeros, sqrt(peak), example, error)
```

另用根项目 Python 3.12.16、NumPy 2.5.5 顺序重跑三个纯合成校验，输出均与已提交的 `verify.json` 逐字节相同。无随机种子、数据拆分或硬件计时主张。原文核查和补充检索涵盖上述公开版本及围绕猜想、逐边自适应下界和双投影范数的文献，未查到覆盖三个主定理的直接先例。检索不能排除不同术语的既有结果或尚未公开的同期工作。

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for d in coloring queries intersections; do
  git show "c4f5082:agents/before-learning/$d/verify.py" | .venv/bin/python - > "/tmp/lightgcn-program-$d.json"
  git show "c4f5082:agents/before-learning/$d/verify.json" | diff -u - "/tmp/lightgcn-program-$d.json"
done
```
