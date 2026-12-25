# 四阶交集已足以选物品，估准收益还要多少信息？

2026-12-25 · 委托内独立审阅 · [事先写明的比较](survey-design.md) · [被审程序](survey.py) · [被审汇总](survey.json) · [二阶问题](../intersections/README.md)

**四组的端点、固定决策保证和最小最坏遗憾全部通过。** 下面的核验重新编码每种表、重新建立求解问题和整数证书。仅复用校验过的问卷读入函数、同一开发集与 SciPy 的 HiGHS 求解器。另有三个在原计划后提出的问题，分别是怎样补一次测量，能否用抽签替代更多信息，以及抽签的两项最坏保证能否同时达到。仍是静态问卷上的检查，未检验预测或干预。

## 结论

把每人的前 $k$ 名都视为肯定。只给出这一行大小、总人数和至多 $t$ 件的全部具名交集，独立讨论该阈值下所有 2,000 人的相容表。两边各平分成两组。固定物品分法后允许见到整张表再按最优方式分配用户。记物品分法 $j$、相容人群 $w$ 上相对于均匀推荐的最优增益为 $F_j(w)$，记 $V(w)=\max_j F_j(w)$。使用的单位为基点，100 基点合 1 个百分点。仅列高于原二阶检查且尚不能由固定行大小直接确定所有行频数的四组。

| $k$ | $t$ | 原表 $V$ | $V$ 的最小值与最大值 | 固定分法能保证的最高收益 | 固定分法的最小最坏遗憾 |
|---:|---:|---:|---:|---:|---:|
| 4 | 3 | 1519 | 1427 至 1529 | 1412 | 92 |
| 5 | 3 | 1440 | 1365 至 1575 | 1364 | 193 |
| 5 | 4 | 1440 | 1434 至 1452 | 1434 | 0 |
| 6 | 3 | 1542 | 1492 至 1564 | 1492 | 50 |

固定保证为 $\max_j\min_w F_j(w)$，遗憾为 $\min_j\max_w[V(w)-F_j(w)]$。从信息中估计 $V$ 的最坏绝对误差以两端的中点达到，依次为 51、105、9、36 基点。用各端点的相容人群可证明没有更好的统一保证。即使固定分法能保证达到所有相容人群各自最优值里的最小值，它仍可能在某些人群上选错。最后一行中，1492 这一保证已经达到该上限，遗憾却为 50 基点。

### 四阶时能证明更具体的结论

当 $k=5,t=4$ 时，给每个物品平分计算收益下界，选取最大下界对应的分法即可。它在**每张**相容表上都至少达到 1434 基点，任何其他分法在所有相容表上都至多达到 1427。把互换两组名称视为同一分法后，最优物品分法唯一。还存在同一张相容表使第一、第二名之差正好为 7 基点。我没有检查用户分组是否唯一。

**最优增益的全部可能值恰为 1434、1440、1446、1452 基点。** 只需再取一条指定的五件交集，就能确定究竟是哪一个。取上述物品平分的一半 $J$。记 $Z$ 为一人在 $J$ 中肯定了多少件，$h_z$ 为 $Z=z$ 的人数。从已给信息可求出

$$
 \sum_{z=0}^5 {z\choose l}h_z =
 \sum_{B\subseteq J,\ |B|=l}\#\{\text{在 }B\text{ 中全部肯定的人}\},
 \qquad 0\le l\le4 .
$$

左侧矩阵前五列构成对角为一的三角阵。因此所有整解之差都是 $((-1)^{5-z}\binom{5}{z})_{z=0}^5$ 的整数倍，最后一项为该倍数。用全部四阶信息给 $h_5$ 定价，整数下界和上界之间只有四个可能整数。每一个都找到了相容表。四者的 $\min_c\sum_z |z-c|h_z$ 就是上列四个不同的数。新测量可以直接取 $h_5$，也可以先后两次询问这一数量是否超过一个阈值，用二分取出对应值。在只允许返回一个二元答案的逐次补测协议下，两次是保证精确估值的最少次数，因为四个输入需要四种不同的输出。这里仅计算补测答复的数量，未计算构造或检查交集所需成本。

### 如果可以抽签，仍会选错吗？

令 $p$ 是对 126 个物品平分的任意概率分布。外界先看 $p$ 再指定相容人群，随后按 $p$ 抽一次物品平分。观察后仍可选择适合实际表和该次抽签的用户分组。这两个优化目标分别为

$$
 G=\max_p\min_w\sum_jp_j F_j(w),\qquad
 R=\min_p\max_w\left[V(w)-\sum_jp_jF_j(w)\right].
$$

下表为本次复核增加的结果。分数均为确切有理数，单位为基点。括号中的大小表示达到结果的一种抽签需用几个物品分法。对 $R$，证明还给出最优分布的唯一性。

| $k$ | $t$ | 最大保证 $G$ | 最小遗憾 $R$ | $R$ 的小数近似 |
|---:|---:|---:|---:|---:|
| 4 | 3 | 1427（2） | $6097/101$（2） | 60.366 |
| 5 | 3 | 1365（3） | $119280930/692519$（5） | 172.242 |
| 5 | 4 | 1434（1） | 0（1） | 0 |
| 6 | 3 | 1492（1） | $2475/59$（2） | 41.949 |

每行 $G$ 都达到了 $\min_w V(w)$。相比[用二阶资料时的严格损失](../intersections/README.md)，三阶时已经可以用很少的随机化消除**最坏收益保证**与获悉人群以后再分组之间的差距。但三阶时 $R$ 仍严格为正。当实际人群未知时，达到一个共同的底线和接近该表的最优决策是不同要求。

三阶时，**无法用同一项抽签同时达到两项最优保证**。把唯一的遗憾最小化分布 $p_R$ 固定，重新计算它所能保证的最小收益 $\min_w\sum_j p_{R,j}F_j(w)$，得到以下结果。每个下界都由价格给出，每个上界都有相容的整数人群。

| $k$ | $t$ | 只优化遗憾时的最坏收益 | 相对 $G$ 少了多少基点，近似值 |
|---:|---:|---:|---:|
| 4 | 3 | $143807/101$ | 3.168 |
| 5 | 3 | $927577171/692519$ | 25.575 |
| 6 | 3 | $86869/59$ | 19.644 |

因此从“即使先抽签也不损失最坏收益”还推不出“同一套抽签在每个人群中都好”。这两项风险的取舍需要先说明。四阶那一行两者可以兼得。遗憾最小化分布的这项额外比较和随机化保证均是本次内部复核的新推导，仍需另行复审。

## 对初稿的核查与独立证明

### 如何取得并验证所有单次决策的界

[被审版本](survey.py)使用了此前研究的[中位数分支](../intersections/survey_minimum.py)和[联合定价](../intersections/survey_projection.py)。我未发现影响这些结论的逻辑错误。独立检查始终用前 $k$ 项的十位二进制集合表示行，$k=6$ 时仍用六件表示，没有沿用原程序的补集编码。每个互补等价类取不含最后一件的半边。两套程序都利用已给信息，但采取了不同的原始问题和候选证书。

- 设 $w$ 为所有 $k$ 元行模式的频数向量，$C$ 记录哪些 $t$ 元子集被哪些模式包含，$b$ 为已给 $t$ 阶交集。对任何 $l<t$，把一个固定 $l$ 元集合的所有 $t$ 元超集的计数相加，等于该 $l$ 元交集乘以 $\binom{k-l}{t-l}$。故 $Cw=b$ 已包含所有低阶约束。每个整数见证都重新检查 $0$ 至 $t$ 的全部原始约束。
- 写 $Z_j$ 为各行模式在半边 $j$ 内的肯定项数向量。让 $u,v$ 为参与两组的人数向量，$u+v=w$，$\sum(u-v)=0$，即各 1,000 人。增益以基点计为 $Z_j^\top(u-v)$，因为 $2\cdot10^4/(2{,}000\cdot10)=1$。对给定 $w$，排序后取两半总数差即最优，等价于 $F_j(w)=\min_c L_{jc}^\top w$，其中 $L_{jc}=|Z_j-c|$。逐表用两种办法核对，中心取 $Z_j$ 范围内所有整数。
- 把所有模式按人的组号一分为二。用 $x=(u,v)$ 和 $Ax=b'$ 代表 $C(u+v)=b,\sum (u-v)=0$。这样可以直接给一个竞争分法的收益和其他分法的任意线性惩罚之差求上界，无需猜竞争者的中位数。若分支中还有 $Bx\le h$，取整数价格 $d,r$，其中 $r\ge0$。对于整数目标向量 $a$ 和正整数 $S$，计算 $\mu=\min_i(d^\top A+r^\top B-Sa^\top)_i$，则

$$
  a^\top x\le (d^\top b'+r^\top h-2{,}000\mu)/S .
$$

反方向用 $Cw=b$ 和相反目标类似处理。每个 $L_{jc}^\top w$ 和 $Z_j^\top(u-v)$ 都与 $Z_j^\top w$ 同奇偶，且后者的奇偶由已给的一阶计数固定。上界向下取整到正确奇偶值，下界向上。原程序用于绝对上界的向零截断，在负的遗憾候选上可能略宽，仍然安全。
- 最小值证书先对每个 $(j,c)$ 定价。若声称最小值为 $m$，尝试 $V\le m-1$，每个物品分法必须保留至少一个中心。当某些分法仅剩一个允许的中心，记这些行的代价和经奇偶修正的上界为 $J,H$。给出非负权重 $z$ 和交集价格 $r$，令 $\beta=\max_i(r^\top C-z^\top J)_i$。检查 $r^\top b-2{,}000\beta>z^\top H$ 即排除该情形。四组中，单个物品分法的直接下界或者这一张证书就可给出所需下界。另找整数人群达到端点。没有从找不到整数解推断不可行。
- 固定保证上界要找到一组相容人群，逐一把所有物品分法的保证压至宣称的水平。固定遗憾下界则用相容人群证明每个分法都能被其他某个分法拉开足够差距。相反方向只需要一个分法对所有人群有效。程序用价格界剪枝，仅对未被覆盖的竞争者与中心检查新的上界，顾及 $i=j$ 时遗憾恰为零。在四阶时特意排除 $i=j$，得出次优竞争者的最大优势为 $-7$ 基点。

### 随机化的精确上下界

把每张相容表的 126 个损失组成一行。取损失 $V-F_j$ 时求 $R$，取 $-F_j$ 时求 $-G$。先在少量可行整数表构成的矩阵上提议两个有理分布。对手在人群上的分布 $q$ 给出下界，因为统计所有列的 $q$ 加权损失后取最小值，对任意物品抽签都有约束力。若固定某个已知物品抽签，直接算这组人群上的最大期望损失就是下界。

对提议物品分布 $p_j=a_j/D$ 给上界时，逐个检查竞争分法 $i$。以该竞争者为参照时，最坏期望遗憾乘 $D$ 为

$$
 \max_{w,(c_j)_{j\ne i}}\left[
  (D-a_i)F_i(w)-\sum_{j\ne i}a_j L_{jc_j}^\top w\right].
$$

只枚举有正权重的其余分法的中心。$F_i(w)$ 前的系数非负，因此仍可用前节的 $x=(u,v)$ 表达。保证收益的相反数同样处理，去掉第一个加项并纳入所有有权分法。按独立的单项价格上界剪掉不可能影响结论的组合。若价格仍宽，对整数行频数或已知奇偶性的整数分数作完备二分。每个关闭的叶子都重新检查价格不等式。找价时允许付费放松分支约束，只用所得非负乘子和未经放松的右端计算整数上界。二分未关闭时仍保留原上界，尝试从中找新的人群继续。两侧界相等时停止。

最优遗憾分布的唯一性可以从对手证书直接验证。取 $q$ 的正权重行集 $I$，取使该下界取等的全部列集 $J$。任何最优 $p$ 都只能支持在 $J$ 上，而且必须使 $I$ 上每一行的期望损失都等于 $R$。每行期望损失都不能超过 $R$，否则方案不会最优。若 $I$ 中某行严格更小，加权后便低于 $R$，与下界矛盾。三种三阶比较都得到方形子阵，在这组等值约束和 $\sum p_j=1$ 下，以有理消元验证解唯一。四阶比较中，严格正的分法间差距直接保证唯一性。以上结论限于互补分法视为同一项且用户可在表揭示后最优分配。每项抽签只用于核验这个相容集合上的存在性。下界的对手可用原问卷人群作为一个相容例子。上界所需的分布可通过列举相容表并求有限博弈得到。程序有时用原表为这个搜索提供起点，未声称只依赖摘要就能高效求解，也未利用身份数据构造可部署的用户评分器。

## 可复现核验

本次审阅核对的 [survey.py](survey.py) 和 [survey.json](survey.json) 的 SHA-256 前缀分别为 d637bf2cfaee 和 65edca7dea9d，方案在 e33c509，仓库基线为 74a2df9，下面为完整独立检查程序。根环境 CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1，锁文件 SHA-256 前缀 fbc425c3b208。复用 [menu_a](../intersections/survey_projection.py) 核对和读取 2016 年压缩包。读入脚本 SHA-256 前缀为 5b59afe75b3a，压缩包为 4f8bbf3acd6f。沿用 NumPy 默认生成器种子 461903，在 5,000 个位置的随机排列中取前 2,000 人，仅用共同菜单 A 的次序。其余计算不涉及抽样、训练或留出。程序只输出聚合值。下列 Python 源码 SHA-256 前缀为 80691281c6cf。

定价和新表生成均由浮点求解器提议，证书回查不以数值容差或求解器报告的最优性为依据。所有通过的比较使用整数或有理数。单个交集价格向量与目标按程序保留的倍率计算，整型乘法中价格绝对值小于 $10^{13}$，交集约束右端之和不超过 $2{,}000\binom63$。有分支的价格乘法直接使用 Python 整数。若环境变化导致搜索提议改变或未在预算内闭合，程序报错，不作无解声明。仓库根目录运行

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=agents/before-learning/intersections
taskset -c 4,5 uv run --offline --locked python -B -u -W error - <<'PY'
"""Independent checks from the survey loader. Never emit rows or table counts."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, floor, lcm

import numpy as np
from scipy.optimize import LinearConstraint as LC
from scipy.optimize import linprog, milp
from survey_projection import menu_a

if not __debug__:
    raise RuntimeError("Use Python without optimization.")
n = 2000
scale = 10**8


def masks(k):
    return [a for a in range(1024) if a.bit_count() == k]


def prices(v):
    assert np.isfinite(v).all() and abs(v).max() < 10000
    return np.rint(v * scale).astype("int64")


def down(x, p):
    return int(floor(x) - (floor(x) - p) % 2)


def up(x, p):
    return -down(-x, p)


class Audit:
    def __init__(self, data, k, t):
        self.k, self.t = k, t
        m = masks(k)
        assert len(m) == comb(10, k)
        count = Counter(sum(1 << int(a) for a in order[:k]) for order in data)
        self.w0 = w = np.array([count[j] for j in m])
        assert min(w) >= 0 and w.sum() == n
        cuts = [j for j in masks(5) if j < 1024 // 2]
        self.Z = np.array([[(a & b).bit_count() for b in m] for a in cuts])
        self.cols = np.arange(max(0, k - 5), min(5, k) + 1)
        self.L = abs(self.Z[:, None, :] - self.cols[None, :, None])
        assert len(cuts) == 126
        self.mat = [
            np.array([[(a & b) == a for b in m] for a in masks(l)], "int64") for l in range(t + 1)
        ]
        self.C = C = self.mat[-1]
        self.b = b = C @ w
        self.p = (self.Z @ w) % 2
        self.A = np.r_[np.c_[C, C], np.r_[np.ones(len(m)), -np.ones(len(m))][None, :]].astype("int64")
        self.rhs = np.r_[b, 0]
        self.ws = []
        self.scores = []
        self.add(w)
        assert (self.scores[0] == self.scores[0].max()).sum() == 1
        self.U = np.array([self.cap(i) for i in range(126)])
        self.D = np.array(
            [[up(self.floor(r), self.p[i]) for r in block] for i, block in enumerate(self.L)]
        )
        assert np.all(self.U >= self.scores[0]) and np.all(self.D.min(1) <= self.scores[0])
        self.best = int(self.scores[0].argmax())
        if t == 4:
            self.exact5()
        print(
            k,
            t,
            "observed",
            self.scores[0].max(),
            "range bounds",
            self.D.min(1).max(),
            self.U.max(),
            "opponent upper",
            np.delete(self.U, self.best).max(),
        )

    def add(self, w):
        w = np.rint(w).astype("int64")
        assert (w >= 0).all() and max(w) <= n and sum(w) == n
        for M in self.mat:
            assert np.array_equal(M @ w, M @ self.w0)
        if any(np.array_equal(w, u) for u in self.ws):
            return
        # Sum differences of the two halves, independently of the median formula.
        z = np.sort(self.Z[:, np.repeat(np.arange(len(w)), w)])
        scores = z[:, 1000:].sum(1) - z[:, :1000].sum(1)
        assert np.array_equal(scores, (self.L @ w).min(1))
        assert np.array_equal(scores % 2, self.p)
        self.ws.append(w.copy())
        self.scores.append(scores)

    def floor(self, c):
        # Threshold values have a lower bound by ordinary prices of marginal constraints.
        res = linprog(c, A_eq=self.C, b_eq=self.b, method="highs-ds")
        assert res.success
        u = prices(res.eqlin.marginals)
        correction = int((u @ self.C - c * scale).max())
        return Q(int(u @ self.b) - n * correction, scale)

    def cap(self, i, c=0, parity=0):
        # A column partition i. Split the mass of each pattern into two groups,
        # with equal total mass in each group. Subtract c @ w if needed.
        z = self.Z[i]
        objective = np.r_[z - c, -z - c]
        res = linprog(-objective, A_eq=self.A, b_eq=self.rhs, method="highs-ds")
        assert res.success
        v = prices(-res.eqlin.marginals)
        margin = int((v @ self.A - objective * scale).min())
        return down(Q(int(v @ self.rhs) - n * margin, scale), int((self.p[i] + parity) % 2))

    def exact5(self):
        j = int(self.D.min(1).argmax())
        assert j == self.best
        # Fix all binomial moments of degree 0 through 4. The null lattice is
        # the primitive fifth forward difference vector.
        d = np.array([(-1) ** (5 - k) * comb(5, k) for k in range(6)])
        mat = np.array([[comb(k, l) for k in range(6)] for l in range(5)])
        assert not (mat @ d).any() and d[-1] == 1
        q = np.array([int((self.Z[j] == k) @ self.w0) for k in range(6)])
        u = (self.Z[j] == 5).astype("int64")
        low, high = ceil(self.floor(u)), -ceil(self.floor(-u))
        gains = []
        for b in range(low, high + 1):
            res = milp(
                np.zeros(len(u)), integrality=1, constraints=(LC(self.C, self.b, self.b), LC(u, b, b))
            )
            assert res.x is not None
            w = np.rint(res.x).astype("int64")
            self.add(w)
            h = np.array([int((self.Z[j] == a) @ w) for a in range(6)])
            assert np.array_equal(h, q + (b - q[-1]) * d)
            cost = np.abs(np.subtract.outer(range(6), range(6))) @ h
            assert cost.min() == (self.L[j] @ w).min()
            gains.append(int(cost.min()))
        assert sorted(gains) == [1434, 1440, 1446, 1452]
        print(
            "Projected attainable gains",
            sorted(gains),
            "lead bound",
            min(gains) - np.delete(self.U, j).max(),
        )

    def integers(self, obj=None, ineq=None):
        if obj is not None:
            A, b = self.A, self.rhs
            u = milp(
                -obj,
                integrality=1,
                constraints=LC(A, b, b),
                options={"node_limit": 600, "mip_rel_gap": 0.0},
            )
            if u.x is None:
                return False
            self.add(u.x.reshape(2, -1).sum(0))
        else:
            q, h = ineq
            u = milp(
                np.zeros(self.C.shape[1]),
                integrality=1,
                constraints=(LC(self.C, self.b, self.b), LC(q, -np.inf, h)),
                options={"node_limit": 1000, "mip_rel_gap": 0.0},
            )
            if u.x is None:
                return False
            self.add(u.x)
        return True

    def maximum(self):
        i = int(self.U.argmax())
        z = self.Z[i]
        self.integers(np.r_[z, -z])
        assert np.max(self.scores) == self.U.max()
        return int(self.U.max())

    def minimum(self, m):
        if m > self.D.min(1).max():
            forced = []
            for i, row in enumerate(self.D):
                opts = np.flatnonzero(row < m)
                assert len(opts)
                if len(opts) == 1:
                    forced.append((i, int(opts[0])))
            J = np.array([self.L[i, u] for i, u in forced])
            H = np.array([down(m - 1, self.p[i]) for i, u in forced])
            a, b = self.C.shape
            # Farkas certificate directly. The vector of weights z >= 0 sums
            # to one. z @ J >= r @ C, so z @ H >= r @ b for feasibility.
            res = linprog(
                np.r_[H, -self.b],
                A_ub=np.c_[-J.T, self.C.T],
                b_ub=np.zeros(b),
                A_eq=np.r_[np.ones(len(H)), np.zeros(a)][None, :],
                b_eq=[1],
                bounds=[(0, None)] * len(H) + [(None, None)] * a,
                method="highs-ds",
            )
            assert res.success
            z = np.maximum(prices(res.x[: len(H)]), 0)
            r = prices(res.x[len(H) :])
            correction = int((r @ self.C - z @ J).max())
            assert int(r @ self.b) - n * correction > int(z @ H)
        else:
            assert int(self.D.min(1).max()) == m
        # Obtain a compatible population by using one feasible median per partition.
        # Examine guessed medians, branching only to find a witness.
        H = m - (m - self.p) % 2

        def feasible(sub):
            J = np.array(sub)
            L = self.L[np.arange(126), J]
            if self.integers(ineq=(L, H)):
                assert min(w.max() for w in self.scores) == m
                return True
            return False

        idx = np.arange(126)
        if not feasible((self.L @ self.w0).argmin(1)) and not feasible(self.D.argmin(1)):
            # Exact binary indicator selects one center per partition.
            rows, cols = np.nonzero(self.D <= m)
            L = self.L[rows, cols]
            t = len(rows)
            D = self.C.shape[1]
            res = milp(
                np.zeros(D + t),
                integrality=1,
                constraints=(
                    LC(np.c_[self.C, np.zeros((len(self.b), t))], self.b, self.b),
                    LC(np.c_[np.zeros((126, D)), idx[:, None] == rows[None, :]], 1, 1),
                    LC(np.c_[L, 10000 * np.eye(t)], -np.inf, H[rows] + 10000),
                ),
                options={"node_limit": 1000, "mip_rel_gap": 0.0},
            )
            assert res.x is not None
            self.add(res.x[:D])
        assert min(w.max() for w in self.scores) == m

    def fixed(self):
        f = int(self.D.min(1).max())
        for j in np.argsort(-self.D.min(1)):
            if np.min(self.scores, 0)[j] <= f:
                continue
            for c in np.argsort(self.D[j]):
                L = self.L[j, c]
                self.integers(-np.r_[L, L])
                if np.min(self.scores, 0)[j] <= f:
                    break
        assert np.min(self.scores, 0).max() == f
        return f

    def worst(self, j):
        # Rigorous upper bound on the best competing action's advantage.
        options = sorted(
            [
                (int(self.U[i] - self.D[j, c]), i, c)
                for i in range(126)
                if i != j
                for c in range(len(self.cols))
            ],
            reverse=True,
        )

        def attained():
            return max(int(np.delete(v, j).max() - v[j]) for v in self.scores)

        hi = lo = attained()
        for v, i, c in options:
            if v <= hi:
                break
            L = self.L[j, c]
            val = self.cap(i, L, self.p[j])
            if val > hi:
                z = self.Z[i]
                self.integers(np.r_[z - L, -z - L])
                lo = attained()
                hi = max(hi, val)
        assert lo <= hi
        return hi

    def difficulty(self):
        # Unless a single robust maximizer exists, the minimum competitor
        # advantage equals the pure minimax regret without truncation.
        def lower():
            w = np.stack(self.scores)
            return (w.max(1, keepdims=True) - w).max(0)

        if self.t == 4:
            j = self.best
            hi = self.worst(j)
            lo = max(int(np.delete(v, j).max() - v[j]) for v in self.scores)
            print("margin against all competitors", -hi, -lo)
            assert hi == lo == -7
            return 0
        hi = 10000
        for j in np.argsort(lower()):
            if lower()[j] < hi:
                hi = min(hi, self.worst(j))
        lo = int(lower().min())
        assert hi == lo
        return hi


def rational(v, gran):
    q = [Q(float(x)).limit_denominator(10**6) for x in v]
    den = lcm(*(r.denominator for r in q))
    if den > gran:
        w = np.rint(np.array(v) * gran).astype("int64")
    else:
        w = np.array([int(r * den) for r in q], dtype="int64")
    assert min(w) >= 0 and sum(w) > 0
    return w


def integer_vector(q):
    den = lcm(*(r.denominator for r in q))
    return np.array([int(x * den) for x in q], "int64")


def solve(A):
    # A row per pure opponent. Solve equalizing strategies on active supports.
    A = [[Q(int(x)) for x in a] + [Q(-1), Q(0)] for a in A]
    n = len(A)
    A.append([Q(1)] * n + [Q(0), Q(1)])
    for i in range(n + 1):
        j = next(j for j in range(i, n + 1) if A[j][i])
        A[i], A[j] = A[j], A[i]
        d = A[i][i]
        A[i] = [x / d for x in A[i]]
        for j in range(n + 1):
            if i != j:
                A[j] = [x - A[j][i] * y for x, y in zip(A[j], A[i])]
    return [a[-1] for a in A[:n]]


def exact(P, Z, cost):
    I, J = np.flatnonzero(Z > 1e-9), np.flatnonzero(P > 1e-9)
    if len(I) != len(J):
        return None
    p, z = np.zeros(len(P), "int64"), np.zeros(len(Z), "int64")
    C = cost[I[:, None], J]
    try:
        p[J] = integer_vector(solve(C))
        z[I] = integer_vector(solve(C.T))
    except (StopIteration, OverflowError):
        return None
    if min(p) < 0 or min(z) < 0 or max(sum(map(int, p)), sum(map(int, z))) > 10**8:
        return None
    return p, z


def branch_check(a, obj, den, parity, threshold, splits, net, limit=3000):
    n1, n2 = a.A.shape
    stats = [0]

    def recurse(K, H):
        stats[0] += 1
        if stats[0] > limit:
            return False
        h = np.asarray(H, dtype="int64")
        B = np.asarray(K, dtype="int64").reshape((-1, n2))
        # A common penalized positive slack keeps the pricing LP feasible.
        fit = linprog(
            np.r_[-obj / den, 10],
            A_eq=np.c_[a.A, np.zeros(n1)],
            b_eq=a.rhs,
            A_ub=np.c_[B, -np.ones(len(h))],
            b_ub=h,
            method="highs-ds",
        )
        assert fit.success
        S = int(den) * 2000000

        def rounded(x):
            return np.array([round(y * S) for y in x], dtype=object)

        v = rounded(-fit.eqlin.marginals)
        r = rounded(np.maximum(-fit.ineqlin.marginals, 0))
        assert all(x >= 0 for x in r)
        margin = min(v @ a.A + r @ B - obj.astype(object) * 2000000)
        cap = down(Q(int(v @ a.rhs + r @ h - 2000 * margin), 2000000), parity)
        if cap <= threshold:
            return True
        x = fit.x[:-1]
        if fit.x[-1] > 1e-7:
            return False
        opts = []
        for s, p in splits:
            h = s @ x
            lo = down(h, p)
            f = h - lo
            opts.append((min(f, 2 - f), s, lo, lo + 2))
        # A single row-pattern mass is also an integral branch variable.
        q = x.reshape((2, -1)).sum(0)
        for cut in net:
            for i in np.flatnonzero((a.Z[cut] == 0) | (a.Z[cut] == 5)):
                lo = floor(q[i])
                ss = np.zeros(n2, "int64")
                ss[i] = ss[i + n2 // 2] = 1
                f = q[i] - lo
                opts.append((3 * min(f, 1 - f), ss, int(lo), int(lo + 1)))
        if max(v[0] for v in opts) < 1e-7:
            q = x.reshape((2, -1)).sum(0)
            i = np.argmax(np.abs(q - np.rint(q)))
            lo = floor(q[i])
            s = np.zeros(n2, "int64")
            s[i] = s[i + n2 // 2] = 1
            f = q[i] - lo
            if min(f, 1 - f) < 1e-7:
                a.add(q)
                return False
            opts = [(min(f, 1 - f), s, int(lo), int(lo + 1))]
        _, s, l, u = max(opts, key=lambda o: o[0])
        return recurse(K + [s], H + [l]) and recurse(K + [-s], H + [-u])

    return recurse([], [])


def propose(a, regret, refine=False, gran=200000, trial=None):
    mat = np.stack(a.scores)
    cost = -mat
    if regret:
        cost = cost + mat.max(1, keepdims=True)
    n, m = cost.shape
    r = linprog(
        np.r_[np.zeros(m), 1.0],
        A_ub=np.c_[cost, -np.ones(n)],
        b_ub=np.zeros(n),
        A_eq=np.r_[np.ones(m), 0][None, :],
        b_eq=[1],
        bounds=[(0, None)] * m + [(None, None)],
        method="highs-ds",
    )
    assert r.success
    P = np.maximum(r.x[:-1], 0)
    z = rational(np.maximum(-r.ineqlin.marginals, 0), gran)
    lower = Q(int((z @ cost).min()), int(z.sum()))
    p = rational(P, gran)
    if refine:
        sol = exact(P, np.maximum(-r.ineqlin.marginals, 0), cost)
        if sol is not None:
            p, z = sol
            lower = Q(int((z @ cost).min()), int(z.sum()))
    if trial is not None:
        assert not regret
        p = trial
    assert min(p) >= 0 and min(z) >= 0 and 0 < p.sum() <= 10**8 and 0 < z.sum() <= 10**8
    active = np.flatnonzero(p > 0)
    den = int(p.sum())
    worst = int((cost @ p).max())
    upper = worst
    if trial is not None:
        lower = Q(worst, den)
    opts = []
    for i in range(m) if regret else [-1]:
        others = [j for j in active if j != i]
        d = den - p[i] if regret else 0
        if regret and not others:
            upper = max(upper, 0)
            continue
        D = np.asarray([p[j] * a.D[j] for j in others])
        constant = int(a.U[i] * d - D.min(1).sum())
        if constant <= worst:
            continue
        allow = [np.flatnonzero(constant - (D[j] - min(D[j])) > worst) for j in range(len(others))]
        for cc in product(*allow):
            score = int(d * a.U[i] - sum(p[j] * a.D[j, u] for j, u in zip(others, cc)))
            if score > worst:
                opts.append((score, i, cc))
    assert len(opts) < 15000

    for score, i, cc in sorted(opts, reverse=True):
        if score <= (worst if refine else upper):
            break
        others = [j for j in active if i != j]
        d = den - p[i] if regret else 0
        L = sum(p[j] * a.L[j, u] for j, u in zip(others, cc))
        parity = int(d * a.p[i] + sum(p[j] * a.p[j] for j in others))
        obj = np.r_[d * a.Z[i] - L, -d * a.Z[i] - L]
        fit = linprog(-obj / den, A_eq=a.A, b_eq=a.rhs, method="highs-ds")
        assert fit.success
        unit = max(1, 10**9 // den)
        v = np.rint(-fit.eqlin.marginals * (den * unit)).astype("int64")
        assert abs(v).max() < 10**13
        margin = int((v @ a.A - obj * unit).min())
        cap = down(Q(int(v @ a.rhs) - 2000 * margin, unit), parity)

        if refine and cap > worst:
            splits = [(np.r_[a.Z[i], -a.Z[i]], a.p[i])]
            for j, u in zip(others, cc):
                s = a.L[j, u]
                splits.append((np.r_[s, s], a.p[j]))
            if branch_check(a, obj, den, parity, worst, splits, [i] + others):
                continue
        if cap > upper:
            upper = cap
            a.integers(obj / den)

    if regret and Q(int(upper), den) == lower:
        # For any optimal randomization, only columns best against the dual can
        # have positive mass. The payoff against each used row must equal value.
        J = np.flatnonzero(z @ cost == (z @ cost).min())
        I = np.flatnonzero(z > 0)
        assert set(active).issubset(set(J))
        C = cost[I[:, None], J]
        assert len(I) == len(J)
        zz = solve(C)
        assert zz == [Q(int(p[j]), den) for j in J]
        a.unique = p.copy()
    return lower, Q(int(upper), den), len(active)


def mixed(a, regret, target):
    for h in (False, True):
        for _ in range(16):
            before = len(a.scores)
            low, high, s = propose(a, regret, refine=h)
            assert low <= high
            if low == high:
                assert low == target
                print("exact game", low, "support size", s)
                return
            if len(a.scores) == before:
                break
    raise RuntimeError("open mixed-game gap")


if __name__ == "__main__":
    rows = menu_a()
    # k, t, T, U, guaranteed gain, pure regret, mixed regret
    for k, t, m, v, f, r, q in (
        (5, 4, 1434, 1452, 1434, 0, 0),
        (4, 3, 1427, 1529, 1412, 92, Q(6097, 101)),
        (6, 3, 1492, 1564, 1492, 50, Q(2475, 59)),
        (5, 3, 1365, 1575, 1364, 193, Q(119280930, 692519)),
    ):
        a = Audit(rows, k, t)
        a.minimum(m)
        assert a.maximum() == v and a.fixed() == f and a.difficulty() == r
        print(k, t, "range", m, v, "fixed", f, "regret", r)
        if r:
            mixed(a, True, q)
            mixed(a, False, -m)
            for _ in range(6):
                old = len(a.scores)
                lower, upper, _support = propose(a, False, True, trial=a.unique)
                if len(a.scores) == old:
                    break
            achieved = {4: Q(143807, 101), 5: Q(927577171, 692519), 6: Q(86869, 59)}
            assert -lower == -upper == achieved[k] < m
            print("guarantee at unique minimum-regret lottery", -upper)
PY
~~~

## 追加审阅单项交集补测

[补测程序](purchase.py)的 SHA-256 前缀为 8f34776a8013，属于方案后的探索。程序先从已有交集给 126 个分法分别算上界，按上界从高到低评估，未评估者的上界严格低于当前最好值时才停止。因此并列最优也能保留。所有后续决策只依赖起初交集和此前补测回答。原始表只用于生成供给的计数及核对结果。以下复核替换了提供补测回答的函数，逐次检查请求的阶数和去重情况。

当 $k=5,t=4$ 时，程序在原表和四个不同可能收益的见证上均提问**同一个**五件集合，各只问了一次且返回正确最优分法与收益。全部相容表均适用的理由是，只有一个分法可有高于 1427 的收益，它的上界也最高。补测所得的最后一格与前四阶矩已足够恢复这个分法的直方图。该分法至少给出 1434，故程序必在核验它以后停止。四个互不相同的可能值同时证明，若没有任何补测就不可能统一精确估值。若只想选对物品分法，则已经不需要补测。

$k=5,t=3$ 时，补测一个分法及其补集的五件计数，即得到 $h_5,h_0$，其余四个未知数由零至三次矩确定。对于 $k=4$ 直接处理四件肯定，对于 $k=6$ 先用包含排除改为处理四件未被肯定。一个五件半边内有五个四元组，它们的计数相加给出 $h_4$。每个这样的四件交集只用一次四阶补测，包含排除的其余项已给定。代码使用的插值基在每个剩余节点取值一、在其他剩余节点取值零，有限差分即给出其二项式基系数，可精确求解。这三种三阶起点从原始开发样本获得正确最优值时，$k=4,5,6$ 各补测 5、16、10 条，无重复。这三者只给该程序这一次执行的开销，没有证明次数最优或所有相容表上开销相同。

把上一段的 Python 源码按原样保存为 `/tmp/ordsvstable.py`，在仓库根使用相同的环境变量执行

~~~bash
export PYTHONPATH=agents/before-learning/intersections:agents/before-learning/orders:/tmp
taskset -c 4,5 uv run --offline --locked python -B -u -W error - <<'PY'
from ordsvstable import Audit, masks, menu_a, np
from purchase import solve
from itertools import combinations
rows = menu_a()
def selected(j):
    half=next(h for i,h in enumerate(combinations(range(10),5)) if i==j)
    return sum(1<<k for k in half)
k,t=5,4
p=Audit(rows,k,t)
x=masks(k)
given={s:sum(int(v) for i,v in zip(x,p.w0) if i&sum(1<<j for j in s)==sum(1<<j for j in s))
       for j in range(t+1) for s in combinations(range(10), j)}
L=set()
J=set()
for w in p.ws:
    used=[]
    def ask(s):
        a=sum(1<<j for j in s)
        assert len(s)==5
        used.append(a)
        return int(w[x.index(a)])
    score,j,tests=solve(k,t,given,ask)
    assert tests==len(used)==len(j)==1 and score==(p.L@w).min(1).max()
    assert selected(j[0])==used[0] and used[0] in (masks(5)[p.best],1023-masks(5)[p.best])
    J.update(used)
    L.add(score)
assert len(J)==1 and sorted(L)==[1434,1440,1446,1452]
print("same single query for all four attainable gains")
for k,t,need,tests,score in ((4,3,5,1,1519),(5,3,16,8,1440),(6,3,10,2,1542)):
    # Use an independent order on indices. Check the oracle is called only for paid sets.
    ws=[sum(1<<int(i) for i in a[:k]) for a in rows]
    def count(s):
        mask=sum(1<<i for i in s)
        return int(sum((mask&a)==mask for a in ws))
    given={s:count(s) for j in range(t+1) for s in combinations(range(10),j)}
    used=[]
    def ask(s):
        assert len(s)==min(k,10-k)
        used.append(s)
        return count(s)
    gain,choice,calls=solve(k,t,given,ask)
    assert gain==score and len(choice)==1 and calls==tests
    def achieved(h):
        z=sorted((a&h).bit_count() for a in ws)
        return sum(z[1000:])-sum(z[:1000])
    got=selected(choice[0])
    assert achieved(got)==score
    assert all(achieved(h)<score for h in masks(5) if h not in (got,1023-got))
    assert len(used)==len(set(used))==need
    print(k,t,"purchase verified",len(used),calls,gain)
PY
~~~
