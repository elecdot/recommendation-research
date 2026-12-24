# 匿名终审 · 保持每个人的反馈分布时，推荐还能改变多少？

2026-12-25。审阅 [主稿](paper.tex) 和全部六份输入文件，核对 18 页 PDF。下文定位按受审稿，PDF 的 SHA-256 前 16 位为 `8b604ce5be4507fa`。实证限于已提交的协议与聚合记录，未访问原始答卷、逐人数据或预测，未重跑涉及人的分析。

**建议小修后支持理论与测量论文。** 我未找到能推翻定理 3、5、6、7 的反例。最有分量的是同一个信息约束同时给出可实现的改动幅度、选定基准的容量和两种决策不同的统计代价。尤其在每项完整记录分布都相同、甚至公开整个报告分布时，替换的困难仍能达到所述量级。档案支持这项测量检验在既有记录上能发现差异。它没有验证样本复杂度，也没有证明应在实际服务中强制保持这个分布。

## 需要改的几句话

1. **摘要第 27–31 行请指明单个位置的选择边际。** 建议用 “The first position at which the marginal distribution of the selected item can differ is $m$, requiring $n\ge m+1$.” 若读成完整身份路径或给定身份历史后的行动，结论会错。令 $n=m=4,T=3$，前两步等概率走 12 或 21。两次回答不同都选 3。相同时甲在 12 后选 3、在 21 后选 4，乙反过来。逐表反馈串同分布，每一位置的身份边际也相同，第三步行动在同一已知历史下却可相反。
2. **摘要第 37–38 行请补回 uniform baseline。** 仅有报告可交换性，连全支撑基准也能有常数增益。令 $m=2$，任意 $n\ge3$，报告独立公平，只有 $Y_2=X_2X_3$ 可非零。基准一半抽全目录均匀有序对，一半等概率走 12、23、31。只在后一分支且首答为 1 时反转三角。它逐表匹配，增益为 $\mathbb E[(X_3-X_1)X_2X_3]/6=1/48$。下覆盖常数仍为 $1/2$，上覆盖常数随目录增长。这也解释了第 5.3 节上界中 $b$ 的作用。
3. **实证第 150–153 行存在向上舍入的下界。** [最不利平局的聚合结果](../application/referee.md#what-if-the-optimizer-chose-different-ties)是 7.706 和 0.998 个百分点。“at least 7.71 and 1.00” 两处都超过了下端点。可写 “The worst-case differences rounded to 7.71 and 1.00 percentage points.” 若保留严格下界，可改用 7.70 和 0.99。
4. **实证第 165–191 行请明确标记的条件独立性及两个不同的上界。** 用外部独立均匀随机数 $U$ 生成 $\mathbf1\{U\le t_{I_2}\}$。标记本身随选择变化。写作 $\eta_b,\eta_a$ 可避免误读为它们数值相等。建议把末句加强为 “Neither bound controls the actual mutual-approval contrast without assumptions linking the rates to the outcomes.”

最后一点有一个三项反例。取引言中的正向环 $1\to2\to3\to1$，设
$$
a=(1/2+\varepsilon,1/2,1/2),\qquad
b=(1/2,1/2+\varepsilon,1/2),\qquad 0<\varepsilon<1/2 .
$$
模型优先选这个方向，预期差为 $\varepsilon^2/3>0$。同一反馈串下，任一标记的两臂条件均值都落在长度为 $\varepsilon$ 的区间内，故两种最坏总变差均不超过 $\varepsilon$。然而取 $x=(1,1,0),y=(0,1,0)$，实际成功差固定为 $2/3$。这与稿中的模型界完全相容，说明即使把“平均总变差”加强到“最坏总变差”也无法直接控制真实差异。

## 逐段反驳检查

| 争点 | 检查结论 |
|---|---|
| [首次变化与可达性](onset.tex) | 指定 $m-1$ 个不同的已报符号后，复制其中一个并把局外物品全设成缺失符号，恰有两条可能的有序表路径。由此得到的换位生成全置换群。边界为零保留更短历史的质量。按集合计数时 $m!$ 个有效前缀恰好抵消从有序表改为集合的 $m!$。自由配对的均匀延伸只需剩余符号计数，不能套用到既有策略的指定后续。 |
| [单表投影](marginal.tex) | 每一类的正负部分都要占用全异集合，公共成本取 $2\max z_a$。双现 $a$、缺 $b$ 的集合按有序对互斥，才可另加 $(m-1)\sum z_a$。逐次换代表时中间全异面相消，分层积分对任意实数质量都成立。单表最优不保证同一个策略对所有人都最优。 |
| [中心化与学习](learning.tex) | 给定终项 $j$ 及整张表，前 $m-1$ 项重排时 $\sigma\epsilon_h$ 不变。中心化余子式为 $\epsilon_h/m$，均匀终项的 $1/m$ 正好给出展开系数。故 $V$ 无需乘 $m$ 或 $m!$。两次平移都只增加含常数列的项，故在循环上目标不变。带符号抽样的平均损失为 $1/2-\langle c,w\rangle/2$，镜像下降的单坐标二次界与正性论证成立。 |
| [稀疏下界](learning.tex) | 漏掉任一指定输入即积分掉偏置，包括给定先前查询路径时。自由采集使用参考分布到备择的散度，强制匹配使用反向散度。后者只需约束前 $m-1$ 个回答互异的路径，在给定以往观测、保留私有随机性的规则下，每个指定集合的有效暴露至多 $2/(md)$。预先固定的设计对隐藏集合平均后，有效暴露至多为 $1/d$，同样足以得到对数因子。 |
| [相同单项分布下的稠密构造](spectrum.tex) | 每一项均有 $\Pr(X=t)=1/m,\ \Pr(Y=1\mid X=t)=\mathbf1\{t=1\}/2$。潜符号按组反对称，固定每组一个符号时仅余乘积项。给定有效查询路径及报告、尚未读终项结果时，每组只见一个副本，条件期望按组相乘。探测矩阵行列式 $m^{-m}$ 再乘终项门控 $1/m$ 正合公式。翻转缺组的方向配对使符号阵列本身满足边界，故学习误差不会投影消失。浅查询的共同潜符号是必要的证明细节，避免多个终项联合泄露。 |
| [谱限制](spectrum.tex) | $\psi$ 用二阶矩，若再去均值，确定且有用的分配会被误判为零。$DD^\top=nP$ 使 $\lambda=\lVert\mathbb Ehh^\top\rVert_{\rm op}/n$。可交换时用 $De_F$ 测得全异概率除以 $m$。稠密下界的重复变量使子式为零，剩余同源项的块大小至多 $a^p$。取整后 $r\asymp_m r_*$，在上端截断时 $a=1$，满足谱限制。独立均匀这一固定已知报告律同时支持大目录下很小的替换收益和 $N\le d$ 时常数量级的自由发现遗憾。该谱量只给类上的最坏界。 |
| [一般基准](spectrum.tex) | 校正 $V/(L_0p_h^0(i))$ 后对任意集合函数 $g$ 的乘积均值为 $d^{-1}\sum_Fg(F)\widetilde w_F$。它没有宣称实际抽样下给定 $F$ 的条件均值不变。误差平方项必须按已知均匀测度计算，稿中已做到。下界用 $[-b,b]$ 中的估计乘后验符号均值，选择小常数使其低于 $a$ 倍的可行最优，解决了非对称可行域的问题。 |
| [单标记推论](application.tex) | $b$ 标记取事件“第二答肯定且标记为一”，在均值为 $a$ 的独立报告上平均。$a$ 标记仅取“标记为一”，在均值为 $a\odot b$ 的另一组表上平均并用反对称性。两次取绝对值分别得同一工作模型差的上界。第二个平均可与实际分布完全不同，观测验证的只有 $b$ 评分。 |

## 证据分量与先例

按[冻结方案](../application/protocol.md)复算[已提交汇总](../application/reserved.json)中三个来源的组等权值，再按来源等权得到 7.75793 和 1.08306 个百分点。四个负组重合，独立组假设下二项上尾为 0.0002667606。由 $2\Pr(\text{至少一次肯定})-\mathbb E[\text{肯定次数}]$ 得仅验唯一肯定的两项成本 0.45212 和 0.39900。[标记汇总](../application/tag.json)的 8.64056 和 1.27368 个百分点与文稿相符。补充材料中已有两个值得正文各给半句的限制。

- [预定直接对照](../application/results.md)保持相同首抽、第二次选剩余最高乘积，成功率 49.29%，平均 1.131 次反查。把它放在事后单次反查的 47.82% 前，读者就能区分预定结果与新增对照。后者核实的是已确认成功，可能漏掉双肯定中的另一项。
- [两组删除范围](../application/reserved.json)显示 Mixmosa 替换差可降到 −0.30 个百分点。“三个来源同向”应限定于冻结留出样本。组符号检验与三来源平均收益的估计对象不同。[后续约见约束](../application/response.md)给出的两个端点可达，区间内部无须逐点可达，稿中只声称端点可达，恰当。

[Hillas 与 Liu 定义 8](https://econwpa.ub.uni-muenchen.de/econ-wp/game/papers/9605/9605001.pdf#page=7)已给出混合策略不可分辨性。[Rowe 与 Vose 定理 3](https://groups.csail.mit.edu/EVO-DesignOpt/gecco2011Proceedings/proceedings/p2035.pdf#page=3)对单张表的对称群已能解释三项例子。[Ghadermarzy 等引理 28](https://arxiv.org/pdf/1711.04965#page=39)在 $r/\gamma^2\le N$ 的边长限制下复制矩阵构造张量，且[多重 Khintchine 定理 3.4](https://arxiv.org/pdf/1704.01029#page=10)已能给出比本文更强的矩常数。难点在于同时实现这些符号、保持完整单项分布、限制自适应观察能得到的信息，并让可行替换同时利用这些符号。一般张量估计误差下界没有直接完成这几步。

[Vitale 等](https://papers.neurips.cc/paper/8047-online-reciprocal-recommendation-with-theoretical-performance-guarantees.pdf#page=3)已有在固定双向偏好上逐步查找的协议。[Yang 等图 4](https://arxiv.org/pdf/2408.09748#page=8)通过手动调整命中展示常用指标一致而双向指标改变。本文能事先选规则，对所有潜在答卷同时保护完整顺序反馈分布，并量化特定基准所余的改动空间。这是我支持的差异。先例核对有针对性，不能据此宣称在所有相关文献中首创。

## 核验口径

下面的命令从仓库根目录复核主差值、标记差值、只验唯一肯定的成本、负组、二项尾概率和预定对照。事后单查与最不利平局取自上文链接的聚合表。程序输入取自 `87c6564` 和 `8aaa507`，不需要人类原始记录。上述反例均为直接枚举可复核的有限构造，无训练、留出或随机模拟。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0,1 uv run --locked --offline python - <<'PY'
import json, math, statistics, subprocess
def aggregate(rev, name):
    path = f"{rev}:agents/before-learning/application/{name}.json"
    return json.loads(subprocess.check_output(["git", "show", path]))
r = aggregate("87c6564", "reserved")
t = aggregate("8aaa507", "tag")["full"]
sources = ("mixmosa", "columbia", "northwestern")
def mean(key):
    return statistics.mean(r[s]["cluster_weighted"][key] for s in sources)
for kind, arm in (("discovery", "forward"), ("replacement", "product_change")):
    print(kind, 100*mean(f"gap.{kind}.any_mutual"), 100*t["equal_sources"][kind]["tag"])
    print(2*mean(f"level.{arm}.any_yes")-mean(f"level.{arm}.reverse_checks"))
    print([(s,i) for s in sources for i,x in
           enumerate(r[s]["contrasts"][kind]["cluster_deltas"]) if x < -1e-9])
print(sum(math.comb(26,k) for k in range(22,27))/2**26)
print(r["mixmosa"]["contrasts"]["replacement"]["drop_two"])
for key in ("any_mutual", "reverse_checks"):
    print(mean("level.direct_second." + key))
PY
~~~
