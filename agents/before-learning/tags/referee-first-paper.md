# 单次随机标记论文终审

2026-12-25 · 仓库基线 `147127f` · [主文](paper.tex)及其九个输入，15 页 PDF 的 SHA-256 前缀 `bc2473ec7873`。按 `paper,model,position,statement,events,grid,upper,intermediate,mass,literature` 顺序连接十个源文件，SHA-256 前缀为 `cd9f777fba76`。以下行号均指该版。审查使用证明、公开文献及合成表，不接触个人答卷。

**判断。** 正文定理 3–6 按所写的域与量词通过。没有发现需要改变量级或撤回定理的反例。建议送审前改正摘要两处范围表述，补上外部资料固定的条件，并正面比较线性部分监控中已有的定量定义。最值得保留的是同一记录核能保护哪些幅度的变化、归一化后的匹配反例，以及同表和可换表为何不同。本文没有给出从一次自然观测判断某个人是否获益的方法。

## 两处范围表述会改变结论

1. [摘要第 42–46 行](paper.tex)的 “within the attainable range” 应直接写成 $0<\rho_0\le\rho\le R_*$，其中 $R_*$ 是**要求原报告逐表匹配**时的最大差。未约束的两条规则也能达到 $R=1$。取 $m=3,n\ge6,r=1,\rho=1$，则 $R_*=3/4$，由引理 7 有 $\eta\ge1/(4C_3)$，而 $\delta=1/(n-1)$ 趋零。[定理 5](statement.tex)的最后一式已经正确处理此例。第 72–74 行的“常数保证当且仅当”也应限定在末位身份的 $\mathcal V_*$ 或 $0<\rho\le R_*$。对超上限分支和整列量 $\mathcal L$ 都不能这样概括。
2. 摘要对整列只说 “entire forced query lists”，[第 3 节第 20 行](position.tex)只说 “every nonzero entry”。两处都应明说 **forced prefixes of distinct reports**。取 $m=3,n=4,s=3$，两臂都等概率先选 $12$ 或 $21$。前两答不同皆选 3，相同时第一臂在 $12$ 后选 3、在 $21$ 后选 4，第二臂交换。即使记录完整末件身份，每张表上联合记录仍同分布，$R=0$，但 $|D_{(a,a)}|_1=2$。这也解释了为什么不能把[定理 6](statement.tex)的分母改成所有前缀上的最大值。本文实际的 $L=0$，定理正确。

[定理 4](position.tex)中若想突出“最优核也能隐藏最大差”，建议同时写出 $n\ge m(r+2)$。此时每类能放 $r+2$ 件，最优核下的隐藏上限等于 $R_*$。表与策略可针对核同时选择，不能将其理解为任一给定表均可。标记较早位置的 $2/m$ 只对给定整族 $q(\cdot)$、允许重新设计两臂且对表取最大值的定理 3 成立。固定基准、既定一对策略或同一张表均须另外判断。

## 模型与应用

- 建议在[第 2 节开头](model.tex)恢复[原模型](../matched/onset.tex)的约定。固定入场时的外部资料、拟合结果、策略及核，再让 $x$ 取遍所有表。标记的取值不回流，条件于实际有序名单及表，标记按该身份的共同核抽取。允许事先知道核。单表反例里的策略可按目标表来构造，构造之后在每张表上只看已查询答案。这一点关系到换色证明，也关系到如何读“不会预读表”。
- [引例](paper.tex)中的 $b_i$ 可作为假想的已知特征。若意在对应[配套研究第 6 节](../matched/application.tex)和[事后补算](../application/tag.md)，应说明排除焦点参与者所有配对的双向回答，取同场其他双向记录上候选人给出的肯定数加一、记录数加二的比值。档案没有保证时间上在先，也没有保证不同候选的概率互异。参考评分 $X_{I_2}b_{I_2}$ 与随机化评分 $X_{I_2}U$ 的条件均值相同，额外的条件方差为 $X_{I_2}b_{I_2}(1-b_{I_2})$，可为零。此例不需要假定对方真实回答的条件均值就是 $b_i$。
- 这项评分的均值、联合记录 TV、末位身份 TV、双方同意概率是四个量。二元、两次都问、逐表匹配、策略不读对方答案时，至少一次双方同意的概率差原文已证明可用 $q(X)^\top (X\odot Z)$ 消去公式。对这个结果只有肯定类可贡献，最大差为 $2/3$，故六件例子的 $R_x=1$ 不能写成双方同意概率差一。[原单表界](../matched/marginal.tex)给出这个区别。自然记录也未必揭示全部未查询答案。[末节](literature.tex)对隐私、搜表算法及部署推断的保留合适。

## 与先例的直接比较

**建议补入定量先例。** [Kirschner、Lattimore 与 Krause，第 2.2 节第 5 页](https://proceedings.mlr.press/v125/kirschner20a/kirschner20a.pdf#page=5) 定义最坏方向的 alignment constant，[附录 A.1](https://proceedings.mlr.press/v125/kirschner20a/kirschner20a.pdf#page=17)允许同一收益对应不同观测。以下是我对本稿的归约，原论文没有讨论本文的标记设计。

固定 $K,s$。坐标索引取所有确定性策略树。用总和为零的树权重差 $v$ 作方向，若要求匹配则再限制到所有未标记报告事件的公共零空间。用该空间的正交坐标即可。任一非零方向按正负部归一化都能变成两臂的混合树之差。收益向量取每张表、每个末件子集的事件指示，观测向量取每张表、每个联合记录符号检验 $g\in\{-1,1\}^{\mathcal W\times\mathcal U}$ 在各树上的期望。让收益和观测的索引独立组合。对任一策略差方向，最大收益差为 $2R$，因为可取互补子集。最大标量观测绝对值为 $2\eta$，因为可对联合记录差取符号。因此同一个固定核下，去掉幅度约束后的 $\inf_{R>0}\eta/R$ 就是上述常数的倒平方根，其中 $R>0$ 而 $\eta=0$ 的方向对应无穷大常数。相对比值定义本身已有直接先例。该定义并未求出这类受限查询树和低输出核的最优阶，也未保留按正负部归一化后须有 $R\ge\rho$ 的限制。

还有两项容易混同的比较。

- [Acharya 等，COLT 2020 定义 4 与定理 5](https://proceedings.mlr.press/v125/acharya20a/acharya20a.pdf#page=8)研究域压缩。给定任一分布对后，对随机映射的种子取成功概率。本文先固定一个核，对任何策略对作保证，记录中不提供抽取标记用的随机种子，并允许换表。不能直接移用其损失率。
- [Hillas 与 Liu 定义 8](https://econwpa.ub.uni-muenchen.de/econ-wp/game/papers/9605/9605001.pdf#page=7)已经覆盖逐表不可分辨的提问方式。[Golowich、Moitra 与 Rohatgi 假设 1.1](https://arxiv.org/pdf/2201.04735#page=3)要求一个观察通道分开任意混合分布。本文中单表的线性相关障碍是熟知的，值得强调的是保持全表报告匹配时，仍能同时实现精确转移预算和指定表上的联合标记匹配。[末节第 16–17 行](literature.tex)的 “simultaneous protection on the other tables” 宜直接写成 “matching the untagged reports on every other table”。

工具出处核对无冲突。[Xu 式 (3.3)](https://arxiv.org/pdf/math/0401418#page=8)与 [Belovs 式 (13)–(14) 和 Claim 13](https://drops.dagstuhl.de/storage/00lipics/lipics-vol310-tqc2024/LIPIcs.TQC.2024.11/LIPIcs.TQC.2024.11.pdf#page=8)覆盖相邻次数结构及线性下降权重。[Barthe 命题 6](https://arxiv.org/pdf/math/9705210#page=12)与 [Dadush、Ramachandran 定义 2.1](https://arxiv.org/pdf/2402.04799#page=7)支持平衡投影的经典来源。[Pellegrino 定理 1.1](https://arxiv.org/pdf/1501.00965#page=2)和 [Defant 等定理 6.6](https://arxiv.org/pdf/2107.10131#page=29)分别给出混合范数不等式与齐次布尔多项式的相应阶。[Hardin 与 Saff 定理 2.1](https://arxiv.org/pdf/math-ph/0311024#page=9)已经有两点逆距离能量的临界对数。本文还需要在交替和零边界约束下实现这些量级。定向检索不确立优先权。

## 证明复核

| 位置 | 最需要排除的问题及核对结果 |
| --- | --- |
| [引理 1–2](model.tex) | 有序质量与递增元组质量相差 $m!$，而互异前缀恰有 $m!$ 个。删旧代表的面重排后为正，删新代表为负。每步留下 $m-1$ 个重色面，串联后仅保留首尾两个全异面。$C_a$ 可对任意表定义，空类也适用。 |
| [定理 3–4](position.tex) | 固定 $h$ 对表换色才得符号关系。早位标签在末答重复 $h_s$ 时贡献负向量，缺色给相反向量。单表构造应在**固定层**内先对代表积分，指定表上的路径不依赖代表。其他表先固定代表，只要求未标记报告匹配。层间混合后无需再主张给定报告串时标签独立。 |
| [引理 7](events.tex) | 拆并集余下两个相同交叉项，故上界为 $6\eta$。无重复身份使随机分桶系数为 $m^{-m}$。压到至多 $2m$ 类后才可按条目控制有序质量。$\partial H=G$ 中其余各项由 $\partial G=0$ 消去。逆向单行构造共用前缀边际，标记末位时总项需减去末位常数的零缩并，正文已做。 |
| [共同构造](grid.tex) | 禁区计数中 $4r2^{-\lambda}\le k/16$，常数余量为 $(1/3-2/100)\log2-6/100-1/16>0$。相位导数的因子 4 足以处理复数。$\tau>1$ 时 $k\lesssim_m\log(2/R)$，整数格点处的精确消去已足够。 |
| [反例](upper.tex) | 顶点的未饱和数保证误差 $m\sqrt{nmN_0}\le n/2$。选子集时必须同时比较 $T$ 和补集。最优性与熵分解足以给所有分数的尾界，之后权重可依赖分数。混入确定末件时固定同一极值事件，故凸组合确实达到 $\rho$。 |
| [中间幅度](intermediate.tex) | 建议将第 24–25 行明确为前 $r$ 个坐标中**总次数至多** $l+h$ 的单项式，数目才是 $u$。只平衡最高次的投影即可。分层迹估计里的权重上界是 $H_1^{2m}b/N$，故对数损失只为 $O_m(1+\log b)$。未饱和质量至多 $m(1+tu)^2b/N=o(1)$。先取 $C_mc'_m\le1/2$，再增大 $A_m$，即可由 $c_m e^{-p/2}\ge 2e^{-p}$ 核对归一化幅度。没有把有界输入上的估计误用成全算子范数。 |
| [强制整列](mass.tex) | 以 $[2^{-j},2^{1-j})$ 分壳即可涵盖最大欧氏距离 $\sqrt 2$。临界指数 $2-a(m-1)=0$ 给出两个对数。最后一段若 $m+1\le n<2m$，根格没有 $2m$ 件，仍有至少一个外部候选可充锚点，保留概率至少 $2^{-m-1}$。也可明说小 $n$ 的单形边界处理适用于最后一段。 |

独立推导后对照了[首次审阅](../matched/referee-tags.md)、[位置和单表审阅](../matched/referee-tags2.md)、[中间幅度推导](../matched/referee-envelope.md)与[复审](referee-envelope-check.md)。正文略去了任意大字母表下较强但未闭合的上界，没有影响所列定理。$r/d$ 无界且幅度趋零的一般问题仍须保留为未决。

## 不等幅单表构造的独立核验

三种报告、九件物品、标记出一概率为 $1/10,\ldots,9/10$。目标表为 $111222000$。三类分别从中间物品向两端各半转出 $1/3,2/9,1/9$。按活跃类数 $j=1,2,3$ 混合的权重分别为 $2/9,3/9,4/9$。不活跃类取第一件，故层与层之间同一类的标记均值可以不同。每层按引理 1 实现，清去公分母后有序路径差乘以 432。

整数枚举全部 19,683 张表，逐表核验未标记报告相等和三个位置的确切比例。目标表 $R_x=2/3$，连同每位各一个标记的联合律完全相同。换表后 $R=2/3,V=1/4$。另用四件物品的全部 81 张表核对上文重复前缀反例。仅为有限合成核验，无训练、切分或抽样。根项目 CPython 3.12.16，`uv.lock` SHA-256 前缀 `fbc425c3b208`。在仓库根目录执行以下命令。

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache uv run --offline --locked python -B - <<'PY'
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import prod

# Full last identity recorded, but a repeated forced prefix can still change.
for x in product(range(3), repeat=4):
    def records(arm):
        for a,b in ((0,1),(1,0)):
            c = 2 + ((arm ^ a) if x[a] == x[b] else 0)
            yield x[a],x[b],x[c],c
    assert Counter(records(0)) == Counter(records(1))

orders = list(permutations(range(3)))
parity = {p:(-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:]) for p in orders}
eps = {p[:2]:parity[p] for p in orders}
D = Counter()
for j in (1,2,3):
    for endpoints in product((0,2), repeat=j):
        faces = Counter()
        v = [3*b+int(b<j) for b in range(3)]
        for b,t in enumerate(endpoints):
            w = v + [3*b+t]
            for deleted in range(4):
                face = w[:deleted]+w[deleted+1:]
                for p in orders:
                    faces[tuple(face[i] for i in p)] += (-1)**deleted*parity[p]
            v[b] = 3*b+t
        assert sum(map(abs,faces.values())) == 12*(j+1)
        assert all(sum(faces[a,b,c] for c in range(9))==0 for a,b in permutations(range(9),2))
        for path,val in faces.items():
            D[path] += val*2**(3-j)
target = (1,1,1,2,2,2,0,0,0)
paths = [(a,b,c,v) for (a,b,c),v in D.items() if v]
maxR = maxV = 0
for x in product(range(3),repeat=9):
    reports, full = Counter(), Counter()
    single = [Counter() for _ in range(3)]
    q = [0]*9
    for a,b,c,v in paths:
        w = x[a],x[b],x[c]
        change = eps.get(w[:2],0)*v
        if not change:
            continue
        q[c] += change
        reports[w] += change
        for s,i in enumerate((a,b,c)):
            single[s][w] += change*(i+1)
        if x == target:
            for bits in product((0,1),repeat=3):
                full[w,bits] += change*prod((i+1 if bit else 9-i) for bit,i in zip(bits,(a,b,c)))
    assert not any(reports.values())
    V = sum(abs(sum(q[i]*(i+1) for i in range(9) if x[i]==u)) for u in range(3))
    assert [3*sum(map(abs,A.values())) for A in single] == [2*V,2*V,3*V]
    R = sum(map(abs,q))
    maxV, maxR = max(V,maxV),max(R,maxR)
    if x == target:
        assert q == [72,-144,72,48,-96,48,24,-48,24]
        assert not any(full.values())
        print('target',Fraction(R,864),Fraction(V,4320))
print('all tables',Fraction(maxR,864),Fraction(maxV,4320))
PY
~~~
