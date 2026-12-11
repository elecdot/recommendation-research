# 只保留用户活动度和物品流行度，能否重现 Yelp 的 EASE 负残差收益？

## 比较的对象

对一个用户和一件候选物品，$m$ 是该用户历史物品指向候选的 EASE 负系数绝对值之和，$n$ 是保留用户度数和物品度数时对这个和的估计。相对于相同的正分和背景，加入已选系数乘以 $m-n$，1,418 位开发用户的 NDCG@100 增加 0.0045857。这个量受参照表估计和系数选择影响。我们检验在只有两端度数的世界里，同一学习和评价流程有多大概率产生这么大的增量。[原始消融](../../experiments/ease-activity-null/results/degree-centered-fixed.csv) · [模拟前协议](../../experiments/ease-activity-null/pure-null-protocol.md)

Spišák 等在稀疏训练互动上比较 EASE 与取权重绝对值的打分器，考察没有直接同现的物品是否仍可被找回。这个比较提示负权重的幅度可能有用。要决定排序时是否值得保留具体物品对的负幅度，还需知道其中多少排序信息可以从每人有多少互动、每件物品有多流行来重现。[作者的 RecSys 2024 实验与补充材料](https://github.com/matospiso/recsys24-abs-ease) · [前项研究的比较范围](../ease-negative-weight-ranking/README.md)

如果每个互动独立，发生的对数几率仅由用户截距和物品截距相加决定，那么给定行和、列和以后，所有可行的二元矩阵等概率。原因是某个矩阵的概率正比于 $\exp(\sum_u \alpha_u d_u+\sum_i \theta_i f_i)$，其中 $d_u,f_i$ 分别为两端的度数。Favier 等研究活动度与流行度如何产生表面上的物品相关。这里进一步估计每张随机图经求逆、裁剪、分出负权重之后的幅度。即使单个物品对的偏差在零模型下均值为零，正分与负幅度来自同一拟合，排名又是非线性的，因此前 100 名的收益仍需实测。[Favier 等，活动度模型](https://arxiv.org/html/2610.35765v1) · [Steck，EASE 闭式解](https://arxiv.org/abs/1905.03375)

## 训练与评价怎样生成

训练使用 Yelp2018 原划分的 13,710 个用户、38,048 个目录物品和 325,096 条互动。每个模拟世界的输入只有带标签的度数与随机种子。先用最高剩余列度构造一张满足边际的简单二部图，再用 Curveball 重配独占的物品，抽到原地步也计数。实证训练图与四张参照训练图分别抽取、分别拟合。每次使用正则强度 256，在全目录按系数绝对值保留前 1%，保留阈值上的并列值。正分、候选背景、缩放系数都从该世界的训练数据重算。参照先在每张图内按精确的来源和目标物品度数汇总非对角负幅度，再跨四次拟合取平均。[零模型与裁剪](../../experiments/ease-activity-null/nulls.py) · [数据源、划分与输入摘要](../../experiments/ease-activity-null/protocol.md)

1,024 位筛选用户与 1,418 位评估用户分别生成。两组各自保留每位用户的互动总数、输入长度和每件物品在该组的总出现数。同一商户在训练和评价中的流行度仍按原目录对齐。均匀地从生成的完整档案中抽取输入，剩余物品作为目标。筛选组由 14,419 条输入和 57,864 条目标构成，评估组对应 19,033 和 76,148 条。输入与目标互斥，两者各自的物品频次可随遮蔽变化。模型能看到模拟历史，评价物品频次只进入生成器。目录、输入屏蔽、并列次序与 NDCG 的理想分母沿用先导实验。[生成和边际断言](../../experiments/ease-activity-null/evaluation_null.py) · [作者数据遮蔽规则](../ease-negative-weight-ranking/author_data.py)

每份模拟都在自己的筛选用户上走完原有五个模型族的粗网格与局部细化。主读数固定度数模型入选的背景，打开完整模型在该世界选中的残差系数。另报训练尺度残差、两个各自调参模型的差、固定 Yelp 系数的结果和只按训练流行度排序的基线。用户配对区间描述给定拟合和选择下的用户间波动。同一评价组的用户还受固定物品总数约束，重现频率及其二项区间以独立模拟世界为单位。[打分与选参](../../experiments/ease-activity-null/ranking.py) · [各模拟世界的生成和评估](../../experiments/ease-activity-null/pure_null.py)

## 链长与参照精度

共拟合 28 张不同的训练图。最初四条链分别从真实图和只依赖度数构造的图出发，每条链在 4、16、32、64 和 128 次行对尝试/用户处拟合。另四条独立链只在后两个长度拟合。比较表值时按度数组合对应的非对角有向物品对数加权。比较用户分数时，用 128 位固定筛选用户的真实输入，屏蔽历史并减去该用户在可选目录上的平均分。下表给出差的均方根与两种估计中点的均方根之比。[原四链拟合](../../experiments/ease-activity-null/results/chain-length-fits.csv) · [扩充的链与拟合](../../experiments/ease-activity-null/results/chain-length-fits-eight.csv)

| 观测量 | 四链均值，64→128 | 八链均值，64→128 | 同起点的独立单链间差异，128 时的中位数 |
| --- | ---: | ---: | ---: |
| 整张度数负幅度表 | 11.06% | 7.84% | 22.06% |
| 最多 1,000 对物品的单元格 | 13.04% | 9.24% | 25.95% |
| 超过 1,000 对物品的单元格 | 2.09% | 1.54% | 4.37% |
| 全目录可选候选上的参照分 | 5.09% | 3.65% | 10.28% |
| 正分排名前 100 个候选上的参照分 | 7.09% | 5.02% | 14.14% |

四链均值从 32 到 64 时的分数差为 5.00086%，从 64 到 128 为 5.09%，两次都超过事先设的 5% 容差。加入独立链后分数差降至 3.65%。两种起点各取四条链所得表值相差 10.76%，相应参照分相差 5.06%，均低于同起点的单链间波动。采用 128 次行对尝试/用户生成模拟图。八链结果支持这个长度用于估计汇总参照。四次抽样和稀有单元格仍有明显噪声，每个世界独立抽取自己的四张参照图，将这种噪声计入重现频率。[四链判据](../../experiments/ease-activity-null/results/chain-length-decision-128.csv) · [八链判据](../../experiments/ease-activity-null/results/chain-length-decision-128-eight.csv)

两组独立的四条链在延长时是否沿同一方向变化？将每组 128 时的均值减去 64 时的均值，在与上表相同的权重下计算两个变化向量的夹角余弦。按完整表得到 0.007，按用户参照分得到 0.009，按正分前 100 名得到 −0.023。两组变化幅度相近，方向接近正交。这项事后检查支持有限抽样起伏的解释。[两组变化向量的投影](../../experiments/ease-activity-null/results/chain-drift-alignment.csv)

评价用户的档案比训练用户更长，所以在两组评价边际上另做了检查。取每条链与自身初始图的边重叠率，减去同一初始图与其他三条链终点的平均重叠率。筛选组和评估组在长度 4 的最大绝对差分别为 9.05 和 8.56 个百分点，长度 128 时分别为 0.036 和 0.082 个百分点。评估组最热门 100 件物品两两同现次数的均方根，在长度 4 时跨链为 2.31–6.94，长度 128 时为 2.32–2.37。上述诊断针对进入比较的统计量，完整矩阵分布的混合时间仍未知。[评价图诊断](../../experiments/ease-activity-null/results/evaluation-chain-check-128.csv)

## 真实 Yelp 基准对选参的敏感性

在相同筛选和评估用户上，用两组各四条、长度 128 的链分别重跑整个搜索。两次完整模型都选中原来的 $(-2,0,1.75)$。下表的背景系数 $a,c$ 属于原搜索坐标，增量在原始幅度单位固定背景后计算。[原比较](../../experiments/ease-activity-null/results/degree-centered-fixed.csv) · [第一组长链](../../experiments/ease-activity-null/results/matched-yelp/effects.csv) · [第二组长链](../../experiments/ease-activity-null/results/matched-yelp-second/effects.csv)

| 参照表 | 度数模型入选的 $(a,c)$ | 固定该背景的 ΔNDCG@100 [用户配对 95% 区间] | 冻结先导的原始单位系数 |
| --- | --- | --- | ---: |
| 先导四链 | (−2, 1) | +0.004586 [0.003293, 0.005879] | +0.004586 |
| 第一组长链 | (−2.5, 2) | +0.003570 [0.002283, 0.004858] | +0.004531 |
| 第二组长链 | (−2, 1) | +0.004660 [0.003375, 0.005945] | +0.004660 |

对两个入选背景在 1,024 位筛选用户上交叉复算。三组参照下，$(−2.5,2)$ 都比 $(−2,1)$ 高 0.00021–0.00030，但先导和第二组的局部细化都没有考察前者。因此约千分之一的增量差包含了有限搜索对候选背景的取舍。固定系数时，两组长链给出的差距仅为 0.000129。以上敏感性检查保留最初的判定线，并补报两条重选参判定线。[筛选集交叉核对](../../experiments/ease-activity-null/results/degree-choice-sensitivity.csv)

## 24 份纯零模拟的排名结果

**0/24 达到预设的 Yelp 增量 +0.004586。** 在固定度数背景下打开本世界选中的残差，NDCG@100 从平均 0.034365 变为 0.034499，平均差为 **+0.000135**，跨世界均值的 95% t 区间为 **[+0.000028, +0.000241]**。14 份提高，7 份降低，3 份为零。最大的 +0.000676 也低于 +0.002，以及两次长链重选参的 +0.003570 和 +0.004660。零次命中的单侧精确二项 95% 上界为 **11.73%**，双侧 95% 区间为 **[0, 14.25%]**。按模拟前约定的 20% 分界，应转入独立真实数据确认。[重现频率](../../experiments/ease-activity-null/results/pure-null/recurrence-1-24.csv) · [两组真实参照的敏感性](../../experiments/ease-activity-null/results/pure-null/reference-sensitivity-1-24.csv)

![24 个模拟世界的固定背景收益与三组真实 Yelp 对照](../../experiments/ease-activity-null/results/pure-null/world-gains.png)

每个绿色点是一份独立模拟。紫色点来自相同的 Yelp 开发用户，线段为给定该次拟合与选择的用户配对 95% 区间。横轴单位为 0.001 NDCG@100。[矢量图](../../experiments/ease-activity-null/results/pure-null/world-gains.pdf)

| 模拟中改变的打分规则 | 平均 ΔNDCG@100 | 中位数 | 24 份的最小值至最大值 |
| --- | ---: | ---: | ---: |
| 固定本世界度数背景，打开选中的原始单位残差 | +0.000135 | +0.000093 | −0.000283 至 +0.000676 |
| 固定本世界度数背景，统一打开 $\beta=1.75$ | +0.000179 | +0.000161 | −0.000238 至 +0.000679 |
| 完整模型与度数模型各自选参 | +0.000083 | 0.000000 | −0.000387 至 +0.000691 |
| 整套冻结 Yelp 原始单位系数，打开其残差 | −0.000898 | −0.001055 | −0.001645 至 −0.000040 |

21 份模拟选中正残差系数，3 份选中零。度数模型有 21 份把两个背景系数都选到了搜索上界 +5。完整模型相对度数模型在筛选用户上的平均增量为 +0.000395，在独立评估用户上为 +0.000083。直接按训练流行度排序的 NDCG@100 平均为 0.035325，23 份超过度数模型。这些结果说明，只有度数结构时，这套流程也能选中残差并得到小幅改善。按本世界的基线换算，主增量平均为 0.396%，最大的相对增量为 1.979%，历史 Yelp 为 2.965%。[各世界的筛选结果](../../experiments/ease-activity-null/results/pure-null/choices.csv) · [汇总比较](../../experiments/ease-activity-null/results/pure-null/summary-1-24.csv) · [逐次配对结果](../../experiments/ease-activity-null/results/pure-null/effects.csv)

在前 20 名，模拟主增量均值为 +0.000166，真实 Yelp 为 +0.001406，真实用户区间跨零。在前 500 名，模拟均值为 +0.000329，最大 +0.001011，真实 Yelp 为 +0.017176。注册的重现判断使用前 100 名。生成实验同时改变了训练结构与评价档案，能够检验两端度数与整套拟合流程能多常产生目标量级。真实数据中的地点、共同曝光、偏好以及正负分在这些结构下的共同校准，仍是不同的机制解释。[各截断点](../../experiments/ease-activity-null/results/pure-null/cutoffs-1-24.csv)

## 零模型的低基准还留有多少改善空间？

在主结果提交后，另给一个诊断打分器原先只有生成器知道的信息，即评估群体完整档案中每件物品的总出现数。按这个频次对当前用户未输入的物品排序。复原 24 份评估档案并逐份核对摘要后，该打分器的平均 NDCG@100 为 **0.039059**。相对原度数模型 0.034365，平均改善 **+0.004694**，跨世界均值的 95% 区间为 **[+0.004521, +0.004867]**，覆盖 Yelp 的 +0.004586。14/24 份的实际改善达到该线。只给训练频次时平均改善为 +0.000960。可见这些模拟档案的评价尺度容得下 Yelp 量级的改善，但该量级已接近给定整组流行度所揭示的平均空间。注册的 EASE 残差在相同用户上只得到 +0.000135。[逐世界对照](../../experiments/ease-activity-null/results/pure-null/given-cohort-frequency.csv) · [各档位均值与区间](../../experiments/ease-activity-null/results/pure-null/given-cohort-frequency-summary.csv)

这个诊断有一个限定的最优性解释。在精确均匀的固定边际分布下，给定一位用户的输入集合，所有兼容矩阵仍等概率，因为该用户从固定长度档案中抽到这个输入的概率相同。对两个未输入物品 $i,j$，固定其余各列后，有些用户行必须同时包含它们，记这些行数为 $B$。其余需要恰好一个的行之间随机分配 $c_i-B$ 个 $i$ 和 $c_j-B$ 个 $j$。因此 $c_i\geq c_j$ 时，当前用户包含 $i$ 的条件概率至少和 $j$ 一样大。目标数固定使理想 DCG 固定，对所有未输入候选逐对应用这一结论，按评估群体频次排序即可最大化期望二元 NDCG。这一推导限于给定边际和该用户自身历史的决策，逐份实现的排名分数仍有波动，有限长度 Curveball 也只是均匀分布的近似。[小矩阵精确检查和评分实现](../../experiments/ease-activity-null/cohort_frequency.py)

## 独立电影确认

模拟结果触发了真实队列确认。历史 MovieLens-20M 的测试集已在前项研究使用。这里沿用它的 20,108 部电影及并列次序，训练、筛选和最终评价都来自 MovieLens 32M 中最早一条评分在 2020 年 1 月 1 日及以后的用户。两个发行版经一对一 IMDb 标识连上 18,789 部电影。21,529 位日期合格用户留下 1,947,901 条至少四星的评分，其中 1,536,166 条落入固定目录。4,124 位有 18–29 件正例的用户贡献 95,487 条训练互动。在至少 30 件正例的另一组用户中预先抽出 1,024 人筛选、5,000 人最终评估。最终 399,999 个目标中有 24,650 个训练冷物品目标（6.16%），均保留在理想 DCG 内。[预定队列和指标](../../experiments/ease-activity-null/movie-confirmation.md) · [划分与来源摘要](../../experiments/ease-activity-null/results/movie-confirmation/split.json) · [GroupLens 数据来源](https://grouplens.org/datasets/movielens/32m/) · [Harper 与 Konstan，MovieLens 数据集](https://doi.org/10.1145/2827872)

电影的六条诊断链从 64 延长到 128 时，汇总表的相对变化为 38.85%，在筛选历史上的参照分变化为 12.00%。参照分的两种起点差为 17.83%，同起点单链间差异的中位数为 28.91%。通过了该确认协议的相对噪声判据，但表值尤其是稀有单元格仍有较大抽样误差。用于打分的是四条度数起点链的终点均值。[电影参照诊断](../../experiments/ease-activity-null/results/movie-confirmation/reference-check-128.csv)

两组模型在电影筛选集上都选中 $(a,c,b)=(0.75,-0.75,0)$。筛选 NDCG@100 为 0.511657，最优非零候选 $(0.75,-1,0.25)$ 为 0.511647。使用相同网格的确定性重放复现了全部筛选分和赢家摘要。随后将权重、参照、源码指纹和赢家锁定在提交 `af1c901`，才打开最终排名。[冻结记录](../../experiments/ease-activity-null/results/movie-confirmation/frozen.json) · [筛选结果](../../experiments/ease-activity-null/results/movie-confirmation/choices.csv)

| 5,000 位最终用户的比较 | NDCG@100 变化 | 配对增量 [95% 区间] |
| --- | --- | --- |
| 主检验，打开筛选入选的 $\beta=0$ | 0.507194 → 0.507194 | 0（同一打分器） |
| 固定电影度数背景，打开非零候选的 $\beta=0.25$ | 0.507194 → 0.506870 | −0.000324 [−0.000629, −0.000019] |
| 非零候选连同自己的背景，与度数赢家比较 | 0.507194 → 0.507071 | −0.000123 [−0.000546, +0.000301] |
| 固定电影度数背景，打开 Yelp 的 $\beta=1.75$ | 0.507194 → 0.485079 | **−0.022115 [−0.023056, −0.021174]** |
| 使用原 Yelp 背景，在该背景上打开 $\beta=1.75$ | 0.494957 → 0.491373 | −0.003584 [−0.004700, −0.002467] |

主检验的零由系数选择决定。对两种较小系数的实际干预，区间上界都低于预设的 +0.002。把 Yelp 系数直接加到电影度数背景会明显降低前 100 名精度。排序深度也有影响，固定背景的 $\beta=0.25$ 在 @500 提高 +0.002072，带上非零候选自己的背景则变化 −0.029510。独立实现从冻结权重与度数表出发，对全部 5,000 人重新作全目录稳定排序。在 @100，度数规则与两种 $\beta=0.25$ 对照逐用户复现，$\beta=1.75$ 规则的均值因一个近似并列相差不到 $10^{-8}$。[最终逐项结果](../../experiments/ease-activity-null/results/movie-confirmation/final.csv) · [冷目标覆盖与全排序核查](../../experiments/ease-activity-null/results/movie-confirmation/assessment.json)

## 研究判断

Yelp 的正残差收益经受了度数零模型检验。在新电影用户上，直接迁移该强度导致损失。这支持研究**什么条件使负幅度偏差值得加分**。一个可以在同一数据集内检验的条件是有效裁剪密度。电影沿用全目录 1% 规则，但训练只覆盖 4,208 部电影，实际 4,043,317 个保留系数占有向非对角暖物品对的 **22.84%**。Yelp 训练覆盖 36,432 件，对应比例约为 **1.09%**。两域还同时改变了活跃度分布、反馈类型和训练规模，这次对照本身无法将差异归给裁剪密度。

2026-12-11 时，从原始档案两次独立重建了另 7,884 位合格电影用户的有序 ID 摘要，当时尚未评分。[当日保留人群登记](../../experiments/ease-activity-null/results/movie-confirmation/unscored-cohort.json)

**2026-12-12：该队列已评估。** [背景搜索审计](../ease-background-range/README.md)支持进入同域试验。在同一训练图固定电影正分，改变负支持率并逐档重估参照，低减高的开关增量为 +0.001613 [0.001312, 0.001914]。它来自高档开启后的损失，并未达到预设实务量级；用户队列不能再次用于独立确认。[电影负支持密度研究](../ease-negative-support-density/README.md)

## 核验

24 个世界一共使用 120 张不同的 EASE 拟合图和 48 张不同的评价图。由原始边际与种子重跑第 1 份模拟，五张训练图、两组模拟档案和五个入选规则全部重现。更换 BLAS 与 OpenMP 线程数后，436 项筛选平均分的最大绝对差为 $3.25\times10^{-8}$。逐用户 NDCG@20 和 @100 一致，@500 的最大绝对差为 $5.22\times10^{-6}$。另一次独立复核重建了第 7 份模拟的筛选和评估档案及三套真实 Yelp 打分，并从逐用户记录复算 432 项评价汇总，核查了 10,500 行候选系数与入选规则。[重复运行记录](../../experiments/ease-activity-null/results/pure-null/replay-world-1.json) · [五次拟合的图与阈值](../../experiments/ease-activity-null/results/pure-null/fits.csv) · [两组评价档案的种子与摘要](../../experiments/ease-activity-null/results/pure-null/cohorts.csv)

## 复现

从仓库根目录运行。Yelp 划分、真实系数和先导结果的恢复步骤见前一项研究。模拟代码与核验后的生成器见 `c7a13b5`，四链与八链的实测对照见 `7860edf`。本机使用锁定环境的 Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1 和 GCC 13.3.0。模拟主种子为 20261211，每个世界的每张图、每个初态及每份遮蔽使用分开的子种子。小型 JSON 和逐用户分数保存在忽略追踪的 `artifacts/ease-activity-null/pure-null-128/world-*/`。每个世界完成后导出图哈希、系数筛选表、赢家、各项配对差和代码指纹。[输入恢复](../ease-negative-weight-ranking/reproduction.md) · [世界和结果审计](../../experiments/ease-activity-null/analyze_null.py)

```sh
exp=experiments/ease-activity-null
export OPENBLAS_NUM_THREADS=7 OMP_NUM_THREADS=7
uv run --locked python "$exp/chain_stability.py" --extend 128
uv run --locked python "$exp/chain_stability.py" --extend 128 --eight
uv run --locked python "$exp/evaluation_null.py" --length 64
uv run --locked python "$exp/evaluation_null.py" --length 128
uv run --locked python "$exp/matched_yelp.py" --length 128
uv run --locked python "$exp/matched_yelp.py" --length 128 --second
uv run --locked python "$exp/matched_yelp.py" --length 128 --compare-choices
export OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=3
uv run --locked python "$exp/pure_null.py" --length 128 --workers 2 --worlds 1 2
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
uv run --locked python "$exp/pure_null.py" --length 128 --workers 3 --worlds 3 24
uv run --locked python "$exp/analyze_null.py" --length 128 --eight --worlds 1 24
uv run --locked python "$exp/replay_world.py" --length 128 --world 1
uv run --locked python "$exp/world_figure.py"
uv run --locked python "$exp/cohort_frequency.py" --length 128 --workers 3
```
