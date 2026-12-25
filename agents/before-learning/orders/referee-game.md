# 抽签博弈与四个可能收益的复审

2026-12-25（UTC+8） · 本地基线 74a2df9 · 委托内独立核验 · [受审稿](referee-survey.md) · [计算前方案](survey-design.md)

在原定义的有限相容集合内，$k=4,5,6$ 时的三阶博弈都通过核验。在这三组中，同一项物品抽签不可能同时达到最大保证与最小最坏期望遗憾。第四阶、每人选五件的情况则能同时达到两项最优值，唯一的最优物品平分不依赖相容人群。它相对所有其他平分的最小领先为 7 基点，最优收益有且只有 1434、1440、1446、1452 基点四个可能值。下表单位均为基点，100 基点为一个百分点。

| 每人肯定件数 | 交集阶数 | 最大保证 | 最小最坏期望遗憾 | 最小遗憾抽签能保证的收益 |
|---:|---:|---:|---:|---:|
| 4 | 3 | 1427 | $6097/101$ | $143807/101$ |
| 5 | 3 | 1365 | $119280930/692519$ | $927577171/692519$ |
| 5 | 4 | 1434 | 0 | 1434 |
| 6 | 3 | 1492 | $2475/59$ | $86869/59$ |

## 决策顺序与解释范围

决策者先公布各种物品分组的概率，外界据此选择相容人群，随后抽签。决策者在看到抽签结果与整张表后才给用户分组。若外界在看到实际抽签结果后才确定人群，它可逐分法选取最不利人群，故两项目标分别退化为确定分组的对应最优保证。若先定每个人的分组，也改变了问题。互补平分计作一个动作。最小遗憾抽签的唯一性指动作上的分布，不能推出用户分配方式唯一。对这三组三阶比较，未主张最大保证抽签唯一。每个 $k$ 分别求解。原开发数据既被用来形成汇总，也曾给候选解搜索提供起点，证书核验的是这个汇总上存在何种策略。它没有给出仅靠汇总高效求解的算法、需求变化下的稳健性或实际干预效果。

## 改换上界证书

复用受审稿的候选物品分布与候选相容人群，另建一个不划分用户组的证书。每个相容人群的变量 $w$ 仅表示可能的行模式出现次数。行按组合字典序排列，物品平分用含第一位置的一侧代表。重新生成 $t$ 件交集矩阵 $C$ 与右端 $b$，每个候选频数向量需逐项为非负整数，分量和为 2,000，同时满足 $Cw=b$。每人肯定件数固定为 $k$，这约束自动固定所有低阶交集。令 $Z_j$ 为每种行在第 $j$ 项分法指定的半边内的肯定项数，$L_{jc}=|Z_j-c|$。允许事后最优分配用户时 $F_j(w)=\min_{c=0,\ldots,5} L_{jc}^\top w$。这里按 $Z_j$ 大小平分用户后，上半部和下半部的 $Z_j$ 总和之差恰好是以基点计的收益。

取损失为遗憾或负收益。对手在人群上的混合给出下界。任意物品分布的最坏损失至少为对手混合下逐列期望损失的最小值。该界通过逐表重算 $F_j$、$V=\max_j F_j$ 及全部列的期望损失得到。最小化遗憾时，任何最优物品混合都只能使用对手分布下损失最小的列，且必须让对手正权重行的期望损失全等于博弈值。否则把这些行按对手分布平均，将严格低于下界。将这些行的损失矩阵限制到最小列，再加一行全一。新程序在模 1,000,003 下消元验证其列满秩，因此这组等式在实数域上只有一个解。固定这项分布再求最大负收益，能重新核验表中最后一列。三种三阶比较中，该列都严格小于最大保证。

核验物品抽签 $a_j/D$ 的损失上界时，枚举竞争者 $i$，将同一分法的两项合并，留下 $d=D-a_i\ge0$。对其余有权重分法枚举中心 $c_j$。于是该部分的目标乘以 $D$ 后为
$$
 \min_u \left(d L_{iu}-\sum_{j\ne i}a_jL_{jc_j}\right)^\top w.
$$
此处从竞争者的所有中心 $u$ 中取最小值。外层对其余分法的中心和相容人群取最大值。计算负收益时没有竞争者，令 $d=0$，对所有带权分法选中心。剪枝仅使用先行核验的单项上下界。

具体地，将上式的系数写成矩阵 $A$，设分支条件为 $Bw\le h$。取任意整数价格 $v$ 和非负整数向量 $u,\mu$ 且 $\sum \mu>0$，定义
$$
 c=\max_j(\mu^\top A-v^\top C-u^\top B)_j .
$$
对该分支内每张表，
$$
   \min_l (Aw)_l\le
       \frac{v^\top b+u^\top h+2000c}{\sum\mu}.
$$
新程序用 Python 整数验证该式分子。浮点线性规划仅提议价格和分支位置。因 $L_{jc}^\top w\equiv Z_j^\top w\pmod 2$，各项的奇偶性由一阶交集决定。目标上界向下取整到可行的剩余类，模数取 $d$ 与各参与惩罚的 $a_j$ 之最大公因数的两倍。若仍大于所称上界，则对某一频数或某个带固定奇偶性的整数分数穷尽二分，直到全部叶子通过。未能关闭的分支将触发断言，不能证明无解。

## 第四阶下为何只有四个值

设 $J$ 是取得最佳保证的物品半边。用 $z$ 表示一人在 $J$ 内的肯定数。由每张相容表中 $F_J\ge1434$、其余 $F_i\le1427$，知道 $J$ 始终严格最优。有完整的相容表使该分法与次优分法同时取到这两个端点。用价格再分别给 $z=5$ 人数的上下界，取整后的两个界相差三。下一步检验是否每个整数都能对应到整张相容表，不能只用一个半边的标量矩。

令 $h_z$ 为各个 $z$ 值上的人数，$m_l=\sum_z\binom{z}{l}h_z$。程序对每个 $0\le l\le4$ 按照与 $J$ 的重合项数 $v$，给所有四件集合的计数乘以 $\binom{v}{l}$ 再求和，除以 $\binom{5-l}{4-l}$，逐行模式核对所得即为 $m_l$。补上 $m_5=h_5$ 后直接反演
$$
        h_z=\sum_{l=z}^5(-1)^{l-z}\binom lz m_l.
$$
给 $m_5$ 代入候选四个整数，计算出的四项收益都不同。候选相容表中，每项收益都由一整张表实现，核查了非负整数频数、总人数和每个四阶约束。因此可能的收益恰好是四个值。一次问 $h_5$ 可解决，零次无法保证精确。若每次只返回一个二元回答，按阈值适应性二分两次达到最少次数。这里仅适用于已知的这份准确四阶汇总和每行恰有五个肯定的约束。这个结论不涉及补测是否便宜。

## 范围、整数与复现

本次重放了[前次审阅程序](referee-survey.md)的首段，另写价格校验器。新程序在内存中保留同一个搜索器提出的候选解，另用新的规划重新核验所有单项上界、单项下界与给定抽签的最坏损失上界，并以另一套约束检查每个候选人群和最小遗憾策略的唯一性。原程序的交集等式价格向量乘目标右端时，普通价格绝对值小于 $10^{13}$，右端绝对和不超过 $40000$，乘积的绝对和远小于 $2^{63}$。分支定价使用 Python 整数。原程序和新程序在相容表的排序与中位数算式上交叉核对。新程序混合目标使用分母不超过 $10^8$，除价格以外的单项成本在加权前不超过五，因此组合的每个行模式系数都远小于 $2^{63}$。新程序在所有价格内积上使用任意精度整数。对手混合的确切下界、逐分支的整数上界、模素数满秩一起提供了与浮点拟合误差无关的核验。

两套程序使用相同的问卷读入函数、求解器和同一批开发样本。复用 [menu_a](../intersections/survey_projection.py) 核验的 SUSHI 2016 A 菜单开发样本，NumPy 默认生成器种子 461903，由 5,000 人中抽得先前使用的 2,000 人。只输出汇总。CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1，根锁文件 SHA-256 前缀 fbc425c3b208。前次审阅文档 SHA-256 前缀 89a370acd8ae。运行检查器时先核对其首段程序完整哈希，再在内存中对返回处增加一项记录，未修改受审文件。

每次单项上界或下界、每个混合目标分支结点各计一次价格核对。按 $k,t$ 列出这些操作的总数和其中混合目标需细查的组合数。这里不计原程序为搜索候选解做的求解。

| $k$ | $t$ | 核对价格次数 | 混合目标组合 | 额外二分结点 | 关闭叶子 |
|---:|---:|---:|---:|---:|---:|
| 4 | 3 | 890 | 8 | 0 | 8 |
| 5 | 3 | 4587 | 17 | 1844 | 1861 |
| 5 | 4 | 884 | 0 | 0 | 0 |
| 6 | 3 | 890 | 6 | 1 | 7 |

以下 Python 源码 SHA-256 前缀 959e29eee687。按[原始问卷使用约束](../intersections/survey-design.md)，具备本地研究档案时在仓库根执行

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=agents/before-learning/intersections:agents/before-learning/orders
taskset -c 4,5 uv run --offline --locked python -B -u -W error - <<'PY'
"""Read proposed strategies from audited source, independently verify minimax and uniqueness."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, floor, gcd
from hashlib import sha256
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import linprog
from survey_projection import menu_a

root = Path("agents/before-learning/orders")
source = (root / "referee-survey.md").read_text().split("<<'PY'\n")[1].split("\nPY\n")[
    0
] + "\n"
if (
    not __debug__
    or sha256(source.encode()).hexdigest()
    != "80691281c6cfc48e1306c017dd888903bb4511e092d3218942d03395e338c221"
):
    raise RuntimeError("Check source version and do not disable assertions")
# The only change exposes the proposal at an exact return, never printing it.
target = "    return lower, Q(int(upper), den), len(active)"
assert source.count(target) == 1
source = source.replace(
    target,
    """    if lower == Q(int(upper), den):
        a.extracted[(regret,trial is not None)] = (p.copy(), z.copy(), lower)
"""
    + target,
)
names = {"__name__": "original"}
exec(compile(source, "audited_source", "exec"), names)
n = 2000
stats = Counter()


def integral(a):
    return np.asarray([round(v) for v in a], dtype=object)


def rankmod(mat, p=1000003):
    a = [[int(x) % p for x in row] for row in mat]
    r = 0
    for j in range(len(a[0])):
        h = next((i for i in range(r, len(a)) if a[i][j]), None)
        if h is None:
            continue
        a[h], a[r] = a[r], a[h]
        for i in range(r + 1, len(a)):
            a[i] = [(x * a[r][j] - z * a[i][j]) % p for x, z in zip(a[i], a[r])]
        r += 1
    return r


class Check:
    def __init__(self, old, k, t, data):
        self.k, self.t = k, t
        # Different row coding, independent balanced action representatives.
        self.rows = [sum(1 << i for i in s) for s in combinations(range(10), k)]
        A = [sum(1 << i for i in s) for s in combinations(range(10), 5) if s[0] == 0]
        self.N = len(self.rows)
        self.Z = np.array([[(j & w).bit_count() for w in self.rows] for j in A])
        self.L = abs(self.Z[:, None, :] - np.arange(6)[None, :, None])
        orig = [sum(1 << int(i) for i in v[:k]) for v in data]
        self.C = np.array(
            [
                [int((x & w).bit_count() == t) for w in self.rows]
                for x in [sum(1 << i for i in s) for s in combinations(range(10), t)]
            ]
        )
        self.w0 = q0 = np.array([orig.count(v) for v in self.rows])
        self.b = self.C @ q0
        self.p = (self.Z @ q0) % 2
        alt = [a for a in sorted(A + [1023 - z for z in A]) if a < 512]
        self.alt = [alt.index(min(i, 1023 - i)) for i in A]
        assert len(set(self.alt)) == 126
        assert all(1000003 % j for j in range(2, 1001))
        self.S = []
        for w, y in zip(old.ws, old.scores, strict=True):
            q = np.array([int(w[j]) for j in np.argsort(np.argsort(self.rows))])
            assert (
                min(q) >= 0
                and max(q) <= n
                and q.sum() == n
                and np.array_equal(self.C @ q, self.b)
            )
            vals = (self.L @ q).min(1)
            assert np.all(vals == y[self.alt])
            self.S.append(vals)
        self.S = np.array(self.S, dtype=object)
        self.Co = self.C.astype(object)
        self.bo = self.b.astype(object)
        self.U = np.array([self.bound(v, 1, z, 2) for v, z in zip(self.L, self.p)])
        self.D = np.array(
            [
                [-self.bound(-r[None, :], 1, z, 2) for r in block]
                for block, z in zip(self.L, self.p)
            ]
        )
        assert np.all(self.U >= self.S.max(0)) and np.all(
            self.D.min(1) <= self.S.min(0)
        )

    def bound(self, score, den, base, period, cuts=()):
        # max over w >= 0, Cw=b, Bw<=h of min_v score[v] w.
        # No split of w into the two user groups. Slack makes the proposal
        # LP feasible even on an empty branch. Branch scores are integer.
        levels = len(score)
        d = self.N
        C = self.C
        B = np.asarray([v for v, _ in cuts], dtype=np.int64).reshape((-1, d))
        h = np.asarray([a for _, a in cuts], dtype=np.int64)
        rows = np.r_[
            np.c_[-score / den, np.ones(levels), np.zeros(levels)],
            np.c_[B, np.zeros(len(h)), -np.ones(len(h))],
        ]
        fit = linprog(
            np.r_[np.zeros(d), -1, 30],
            A_ub=rows,
            b_ub=np.r_[np.zeros(levels), h],
            A_eq=np.c_[C, np.zeros((len(C), 2))],
            b_eq=self.b,
            bounds=[(0, None)] * d + [(None, None), (0, None)],
            method="highs-ds",
        )
        assert fit.success
        self.x = fit.x[:d]
        s = 10**8
        mu = integral(np.maximum(-fit.ineqlin.marginals[:levels], 0) * s)
        u = integral(np.maximum(-fit.ineqlin.marginals[levels:], 0) * s * den)
        v = integral(-fit.eqlin.marginals * s * den)
        assert min(mu) >= 0 and sum(mu) > 0 and all(x >= 0 for x in u)
        # Python integer certificates. No rounding assumption on the dual residual.
        slack = max(mu @ score.astype(object) - v @ self.Co - u @ B.astype(object))
        top = v @ self.bo + u @ h.astype(object) + n * slack
        assert type(top) is int and type(slack) is int
        q = top // sum(mu)
        stats["prices"] += 1
        return int(q - (q - int(base)) % int(period))

    def fourth(self):
        j = int(self.D.min(1).argmax())
        keep = (self.Z[j] == 5).astype(np.int64)
        lo = -self.bound(-keep[None, :], 1, 0, 1)
        hi = self.bound(keep[None, :], 1, 0, 1)
        assert hi - lo == 3
        assert min(self.D[j]) == 1434 and np.delete(self.U, j).max() == 1427
        feasible = sorted(set(self.S[:, j]))
        assert feasible == [1434, 1440, 1446, 1452]
        assert min(self.S[:, j] - np.delete(self.S, j, axis=1).max(1)) == 7
        # Compute the binomial moments entirely from the supplied intersections.
        ks = []
        for l in range(5):
            m = np.array([comb(int(z), l) for z in self.Z[j]])
            # The value can also be obtained by summing all the t-way
            # counts, each weighted by the number of its l-subsets in j.
            # Sum over each t-subset of the subset cardinality, using
            # row frequencies only for an independent check.
            tgroups = list(combinations(range(10), 4))
            inner = sum(1 << i for i in combinations_list[j])
            price = np.array(
                [comb(sum(bool((1 << i) & inner) for i in S), l) for S in tgroups]
            )
            assert np.array_equal(price @ self.C, m * comb(5 - l, 4 - l))
            ks.append(int(price @ self.b) // comb(5 - l, 4 - l))
        got = []
        for b in range(lo, hi + 1):
            vk = ks + [b]
            hist = [
                sum((-1) ** (r - z) * comb(r, z) * vk[r] for r in range(z, 6))
                for z in range(6)
            ]
            assert min(hist) >= 0 and sum(hist) == 2000
            got.append(
                min(
                    sum(mass * abs(z - c) for z, mass in enumerate(hist))
                    for c in range(6)
                )
            )
        assert sorted(got) == feasible
        print("independent attainable set", feasible, "strict margin", 7)

    def certify(self, score, den, base, period, target, branchforms, cuts=()):
        val = self.bound(score, den, base, period, cuts)
        if val <= target:
            stats["leaves"] += 1
            return
        stats["branches"] += 1
        assert len(cuts) < 40
        # Split on the best fractional parity-constrained marginal or cell.
        options = []
        for r, parity in branchforms:
            y = r @ self.x
            floor2 = floor(y) - (floor(y) - int(parity)) % 2
            options.append((min(y - floor2, floor2 + 2 - y), r, floor2, floor2 + 2))
        i = int(np.argmax(abs(self.x - np.rint(self.x))))
        y = self.x[i]
        v = np.zeros(self.N, dtype=np.int64)
        v[i] = 1
        options.append((min(y - floor(y), floor(y) + 1 - y), v, floor(y), floor(y) + 1))
        f, r, a, b = max(options, key=lambda z: z[0])
        assert f > 1e-6
        for sub in ((r, a), (-r, -b)):
            self.certify(score, den, base, period, target, branchforms, cuts + (sub,))

    def certify_strategy(self, pack, regret, trial=False):
        p, z, value = pack
        p = [int(p[i]) for i in self.alt]
        assert sum(p) <= 10**8
        nz = sum(map(int, z))
        den = sum(p)
        assert min(p) >= 0 and den > 0 and min(z) >= 0 and nz > 0
        full = (self.S.max(1)[:, None] if regret else 0) - self.S
        assert max(full @ np.asarray(p, dtype=object)) == value * den
        if not trial:
            lower = np.asarray(list(map(int, z)), object) @ full[: len(z)]
            assert min(lower) == value * nz
            if regret:
                j = np.flatnonzero(lower == min(lower))
                i = np.flatnonzero(z)
                minor = full[i[:, None], j]
                eq = np.vstack((minor, np.ones((1, len(j)), dtype=object)))
                assert rankmod(eq) == len(j)
                assert set(np.flatnonzero(p)).issubset(set(j))
                assert all(
                    int(c) == value * den
                    for c in (full[i] @ np.asarray(p, dtype=object))
                )
        lim = value * den
        assert lim.denominator == 1
        active = list(map(int, np.flatnonzero(p)))
        for i in range(126) if regret else [-1]:
            d = den - p[i] if regret else 0
            J = [j for j in active if i != j]
            ceil_value = d * int(self.U[i]) if regret else 0
            remain = ceil_value - sum(p[j] * int(self.D[j].min()) for j in J)
            if remain <= lim:
                continue
            choices = [
                [
                    k
                    for k in range(6)
                    if remain - p[j] * (int(self.D[j, k]) - int(self.D[j].min())) > lim
                ]
                for j in J
            ]
            for centers in product(*choices):
                if (
                    ceil_value
                    - sum(p[j] * int(self.D[j, k]) for j, k in zip(J, centers))
                    <= lim
                ):
                    continue
                score = self.L[i] * d if d else np.zeros((1, self.N), dtype=np.int64)
                score = score - sum(p[j] * self.L[j, k] for j, k in zip(J, centers))
                base = d * int(self.p[i]) - sum(p[j] * int(self.p[j]) for j in J)
                period = 2 * gcd(d, *(p[j] for j in J))
                forms = [(self.L[j, k], self.p[j]) for j, k in zip(J, centers)]
                if d:
                    forms += [(c, self.p[i]) for c in self.L[i]]
                self.certify(score, den, base, period, lim, forms)
                stats["weighted"] += 1
        print("direct robust bound", regret, trial, value, len(active))


combinations_list = [s for s in combinations(range(10), 5) if s[0] == 0]


def run():
    data = menu_a()
    for k, t, m, v, f, r, gain in (
        (5, 4, 1434, 1452, 1434, 0, None),
        (5, 3, 1365, 1575, 1364, 193, Q(119280930, 692519)),
        (4, 3, 1427, 1529, 1412, 92, Q(6097, 101)),
        (6, 3, 1492, 1564, 1492, 50, Q(2475, 59)),
    ):
        stats.clear()
        a = names["Audit"](data, k, t)
        a.extracted = {}
        a.minimum(m)
        assert a.maximum() == v and a.fixed() == f and a.difficulty() == r
        if r:
            names["mixed"](a, True, gain)
            names["mixed"](a, False, -m)
            for _ in range(6):
                x, y, _ = names["propose"](a, False, True, trial=a.unique)
                if x == y:
                    break
            assert (
                x == y
                and -x
                == {4: Q(143807, 101), 5: Q(927577171, 692519), 6: Q(86869, 59)}[k]
                < m
            )
            assert np.array_equal(
                a.extracted[True, False][0], a.extracted[False, True][0]
            )
        test = Check(a, k, t, data)
        if t == 4:
            test.fourth()
        else:
            for reg, trial in [(True, False), (False, False), (False, True)]:
                test.certify_strategy(a.extracted[reg, trial], reg, trial)
        print(k, t, stats)


run()
PY
~~~
