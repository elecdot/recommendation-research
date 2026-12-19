# 知道新人下一步该怎么选，要多记住多少人群信息？

2026-12-19 · [协同记忆研究](../README.md) · [英文论文 PDF](feedback.pdf) · [LaTeX 主文件](feedback.tex) · [独立先例核对](../novelty-audit.md)

## 问题

给定 $m$ 道二选一题，先压缩可能任意复杂的人群分布，随后一位新人独立到来。均匀抽 $t+1$ 个不同坐标，先揭示前 $t$ 答，再预测最后一答。信息成本只计压缩后保留的人群消息，当前已见回答可直接使用。[最初的定价例子](../example.md)提示最优选择和知道它值多少可能不同。本研究还要求平均误差至多 $\varepsilon$，允许随机编码、随机解码和任意计算。问答抽样独立于偏好，每个答题模式按其真实概率加权。

三项任务分别是预测最后一答、报告固定选正项相对于完整分布最优选择的条件损失、报告公平猜测的相应条件损失。第一项按期望少命中多少计，另两项按逐请求绝对误差的期望计。三个数都在新人目标回答揭晓前产生。若只报告一个全体平均数，提前量化它就可能够用。

## 证据

令 $r=2^t/\varepsilon^2$，固定 $c>0$，取 $t$ 充分大、$m\ge C_c t$、$2^{-ct}\le\varepsilon\le\varepsilon_0$，其中 $\varepsilon_0$ 是足够小的绝对常数。下表是[主定理](feedback.tex)在任意人群分布上的最坏补充位数，对任一任务、三项联合均成立。下界可固定所有坐标均值为 1/4。尤其在第二种条件下，难例共享**完全相同**的公开表。

| 已经免费提供的总体信息 | 最少补充位数的阶 |
| --- | --- |
| 各题正答率 | $m r$ |
| 全部单项和两两概率 | $r^2\log(1+\min\{t,m/r\})$ |

- [上界](upper.tex)按每个画像的谱投影余量选择截断程度，用同一组随机坐标重建多个阶次的统计量，覆盖所有不超过 $t$ 的历史长度。[下界](lower.tex)把许多稀疏变化藏在固定两两表背后，再由行动或损失预测的准确性推出大量画像必须能被近似辨认。给定总体表，另需的完整训练人数为 $\Theta_c(r)$，额外给无限存储也不能改善此阶数。[短目录与稳健性](extensions.tex)对固定小误差覆盖所有 $m>t$，并检验小支持集、带随机翻转的人群和两两独立情形。
- **一张表能认证的例外。** 若所有题公平且两两独立，总体表可把短历史后的最大机会损失限制到 $\Theta(\min\{1,\sqrt{2^t/m}\})$ 的量级。到了约 $\log_2 m$ 道已答题，同一张表已允许零增益和常数级增益并存。一般谱证书见主文式 (1)。
- **两个相反的例子。** [同一张公开表的两个已知分布族](separation.tex)共用全部低阶概率。第一族无需多存就能预测，准确报告相对公平猜测的收益却要 $\Theta_\varepsilon(2^t)$ 位。第二族反过来。分布族身份已知，保证只要求在长度 $t$。当 $m=t+1$ 时免费任务可以完全正确，另一任务仍难，且所有格子的最优选择唯一。把参照改成原先固定选正项时，这两个族的报告都要花钱。

### 同样的训练机会，免费表越大越好吗？

固定编码器自己的 $\lceil Ar\rceil$ 行训练资料，$A$ 是充分大的固定常数。新人独立。令 $m\ge tr$。只给接收方额外一张来自**独立样本**的精确整数单项和两两表，行数 $N$ 已知。编码器也可以看到它。每次只提供一张，无往期表。下列结论由[高维计数熵下界](large.tex)和[候选集合与随机匹配](sides.tex)推出。

| 额外提供的表 | 所需补充位数 |
| --- | --- |
| $N\le\alpha_c r$，$\alpha_c$ 充分小 | $\Theta_c(mr)$ |
| $N=\lceil Ar\rceil$ | 自足上界 $O_A(r^2)$，下界 $\Omega_{c,A}(r^2/\log r)$ |
| $N\ge C r^2t^\delta$，$\delta>0$ 固定 | $\Theta_{c,\delta}(r^2\log t)$ |

中间的**上界**已同时小于两端的**下界**，证明三个规模上的非单调性。中等表限定了一张短名单，里面至少有一份接近真实分布的经验分布。即使编码器看不到表，只需对自己的样本传一组随机校验，接收方就能在名单中选择一个足够近的代表。若两边用同一批数据，还可以补存训练矩阵的一组基列，完全重构那些行，这种对齐不是取得上述风险的必要条件。

[一项有条件的锐化](https://hexagonmath.org/pdf/2612.00850v1#page=9)使用 Blackthorn 定理 3.1 会把中间行压到 $\Theta_{c,A}(r^2/\log r)$。该[预印本页面](https://hexagonmath.org/2612.00850v1)标明主要由 AI 生成，尚无人类理解标记，宣称有 Lean 验证。本次没有重放该验证。其余结论，包括非单调性，均不借助它。较大 $N$ 的条件充分，尚未证实是最小门槛。[熵误差的匹配阶](entropy-precision.tex)仅针对高斯熵近似本身。

**两张不同规模的表甚至可能互相模拟不了。** [另一条独立定理](simulation.tex)允许两个行数相差任意固定正比例。当两种规模与题数都趋于无穷时，存在同一组人群及同一先验，所有一至四阶概率完全相同，而从任一表模拟另一表，最优随机模拟的先验平均总变差仍趋于 1。每个方向都有相应的下一题预测优势。这里的新请求指定活跃分组并报告地址，不能把优势搬给均匀抽题。[推导记录](simulation.md)

## 判断

对题数很大、尚未见到新人的任务，公开总体两两表可把补充成本压到与题数无关的量级。若连表本身的成本也要算，存 $O(r)$ 条完整记录已达到最坏情形的正确阶数。确定性覆盖保证存在性，侧信息解码可能需遍历巨大名单。随机算法的多项式操作量假设提供谱分解、实数运算和公用随机数。没有设备性能或服务收益结论。额外存储不随单次表长单调变化，亦不意味着部署时应删除已有表或丢弃能直接抽样的原始记录。

### 审阅与改动

1. [初次独立数学审阅](audit-core.md)检验随机投影和匹配下界，质疑最初把优势归因于同批数据对齐。现有[独立样本分析](sides.tex)保留反证。小目录的条件化、确定性覆盖的计算代价和固定常数 $A$ 已写明。
2. [大样本初稿](large-N-candidate.md)的充分门槛含十次幂。[第二轮独立核验](large-N-review.md)提供了较短的熵证明。[第三轮](entropy-review.md)用两组独立行控制远端频率。[第四轮](final-large-review.md)重推该论证、候选名单和双向不可模拟结果。主文使用较强的[正式证明](large.tex)。早期笔记保留原始版本和审稿史，旧门槛与待核查状态以这里的记录为准。
3. [独立终审](prediction-referee.md)先看完整手稿，再核对先例。按意见明确了联合概率与单项边际的区别、熵上界的指数余项和 [Rioul 的标量先例](https://perso.telecom-paristech.fr/rioul/publis/202205rioul.pdf#page=5)。还补出了双向不可模拟的反面条件。若各人群均含固定比例的均匀随机回答，且共用所有四阶及以下矩，目标表有 $N\gg m^4$ 行时，直接从同一个高斯分布取整模拟，最坏总变差趋零。前面的反例不满足这种固定比例下界。

以上为不同 AI 代理的独立审阅。[数值核验](checks.tex)和下方公开脚本让关键等式可复查。这些工作尚未有人类同行评审。高阶矩压缩、按列碰撞熵、重构和不确定性量化都有重要先例，贡献判断限于本问题的资源、查询顺序和最坏损失。

### Closest prior work and checks against overclaiming

| Prior result | Distinction to check in review |
| --- | --- |
| [Bresler and Karzand, §3.2](https://arxiv.org/pdf/1604.06749#page=8) bound posterior error from total variation on small sets. [Karzand and Bresler](https://arxiv.org/pdf/2504.19476#page=4) study cumulative online recommendation regret under random type preferences. | Our average over random subsets is weaker than maximum small-set variation. The lower bound must still hold for a sign decision in an arbitrary mixture with no type identifier. |
| [Liberty et al., Theorems 12, 16–17 and Lemma 20](https://arxiv.org/pdf/1407.3740#page=14) analyze storage for binary itemset frequencies, including an average reconstruction step for constant order. [Kasiviswanathan et al.](https://public.websites.umich.edu/rudelson/papers/krsu-privacy.pdf) reconstruct from marginal tables with small distortion. | The query here has growing order and an observed answer pattern drawn from the population. A per-entry error bound loses the dependence on $t$. The converse also fixes the pair table and works when predictions supply no frequency estimates. |
| [Brown et al., Fig. 2 and §3](https://arxiv.org/pdf/2012.06421#page=9) give one-way communication lower bounds for next-symbol prediction. [Feng and Meng](https://arxiv.org/abs/2611.13760) separate state description from recursive maintenance. | The resource here is the population model before the new person's history. A revealed type identifier and a fixed known source each change the experiment. |
| [Gollakota et al.](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.FORC.2025.22) relate predicting one's own loss to multicalibration. [Sevetlidis, §4.1](https://arxiv.org/pdf/2606.04045#page=7) already distinguishes representations needed for classification and probabilities. | The candidate contribution is quantitative and uses the same public table, random query timing, and conditional opportunity costs. In particular the fair-coin gap is exactly one half minus conditional Bayes error. |
| [Odlyzko's theorem](https://www-users.cse.umn.edu/~odlyzko/doc/arch/random.vectors.pdf#page=2) excludes additional sign vectors in a random low-dimensional span. [Kueng and Tropp, Theorem I](https://tropp.caltech.edu/papers/KT21-Binary-Component-I.pdf#page=5) give efficient decomposition under Schur independence. | For $K\le m/2$ independent uniform sign profiles, all mixing probabilities are recoverable from means and pairs with high probability. This rules out using an uncorrected small random profile database to establish the public-pair lower bound in a large catalog. |

The search also considered local marginal learning, data release, distribution compression, one-way source coding, belief-state compression, and finite-memory prediction. It does not exclude a comparable theorem phrased in terms of covering numbers of moment sets or distribution classes. The manuscript uses the [random hyperplane formula](https://www.cs.princeton.edu/courses/archive/spr04/cos598B/bib/CharikarEstim.pdf) and [Bandeira and van Handel, Corollary 3.12](https://arxiv.org/pdf/1408.6185#page=20) for a random matrix norm bound.

## 复现

代码使用仓库根项目锁定环境，基线 `f31d97b`。Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1。五个程序只用合成输入，含随机测试的两个程序种子均为 20261219。没有真实用户、留出切分或设备计时。进入本目录运行。

~~~bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
uv run --locked python check.py
uv run --locked python large-N-check.py
uv run --locked python entropy_check.py
uv run --locked python verify_final.py
uv run --locked python prediction_referee.py
out=$(mktemp -d)
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir="$out" feedback.tex
~~~

[任务与张量计算](check.py)精确区分两族各 16 个分布、每个分布 2,304 格，核对 337,920 格匹配核和 243 种张量输出。[协方差](large-N-check.py)与[熵校验](entropy_check.py)覆盖直接概率、分组、倾斜与有限映射。[独立程序](verify_final.py)枚举局部四人 766,480 份多重集及另一构造的 8,778 个两行表。[独立终审程序](prediction_referee.py)再检验两块同时发生碰撞的十行表，以及给定另一批人的 1,025 份候选时如何用随机校验辨认合格代表。详细定量输出在各轮审阅末尾。

## 下一步

若能在不依赖新计数预印本的前提下闭合中间行的对数因子，或找出所有表长上的转变条件，更新本文的适用区间。若目标换成推荐器自己选择提问或只看到有偏反馈，必须重算信息与成本，不能沿用随机问答下界。
