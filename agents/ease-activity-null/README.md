# EASE 的负残差能否由训练用户活动度和物品流行度重现？

## 研究问题

2026-12-10，elecdot 接受以独立机制问题复核 EASE 的建议。外部专家的后续交接提出，把每位训练用户的正例数和每件物品的训练人数逐项固定，随机重配具体用户与物品。Yelp 的训练档案经过长度筛选。这个条件零模型可以直接容纳这种筛选。我们关心的是，在真实正分、候选背景、历史和候选池给定时，真实物品配对的负幅度还能给留出排序增加多少信息。[先导协议](../../experiments/ease-activity-null/protocol.md) · [上项研究](../ease-negative-weight-ranking/README.md) · [Favier 等的活动度模型](https://arxiv.org/html/2610.35765v1#S5.SS2)

## 证据

专家例子中的 U1、U2 交换了整行。行、列和保持，物品共现矩阵也保持，相同正则的 EASE 得到相同系数。改为交换 U1 的 A 和 U3 的 D，仍保住两端度数，但 AC 的共现由 1 变 2，CD 由 1 变 0。对示例的 12 个带标签的可行矩阵逐一枚举得到 6 种共现矩阵。Curveball 的一步转移矩阵对称，原地概率有 1/2 和 7/18 两种。采样按尝试的交易数推进，保留原地步。[精确枚举和采样器](../../experiments/ease-activity-null/curveball.py) · [均匀平稳分布的依据](https://doi.org/10.1103/PhysRevE.91.042812)

在 Yelp 的 325,096 条训练互动上，四条链逐项保住原行度和列度，也保住 7,493,226 次有向非对角共现的总量。具体哪些物品能互相召回发生了显著变化。在同一批抽取的 128 位验证用户上，原直接候选集合与重配后集合的 Jaccard 相似度，中位数在四个终点为 0.133–0.138。因此主比较固定全目录和实际历史屏蔽规则。每个重配训练图单独拟合 EASE，然后按全目录的绝对幅度保留 1% 系数。对精确来源度数和目标度数相同的非对角物品对，零模型允许交换其标签。按这个对称性平均每次拟合的负幅度，再汇总四次，可减少随机配对本身产生的噪声。[图和候选变化](../../experiments/ease-activity-null/results/rewiring.csv) · [零模型拟合](../../experiments/ease-activity-null/results/null-fits.csv)

沿用 Yelp 的正则强度 256 和真实正权重。1,024 位历史筛选用户用于选系数，另外 1,418 位原先未参与主对照系数筛选或入围复核的验证用户用于检查。两侧都可使用从真实拟合得到的原候选平均负幅度，避免把原有候选校正或正向证据的去留计入个别配对的收益。

| 可用打分信息 | 检查用户的 NDCG@100 |
| --- | ---: |
| 真实正分和原候选背景 | 0.15433 |
| 上述信息加保双边度的负幅度参照 | 0.15464 |
| 同时允许使用真实配对的负残差 | 0.15949 |

第三行相对第二行提高 **0.00485**，用户内配对 95% 区间为 **[0.00358, 0.00612]**。两行各自在原有限网格及局部细化中选系数，第三行在原公式中选中了度数参照系数 $c=0$。用四条链各自的参照替代汇总表、保持已选规则，主增量为 0.00473–0.00484。[筛选结果](../../experiments/ease-activity-null/results/choices.csv) · [各档位结果](../../experiments/ease-activity-null/results/holdback.csv) · [链间敏感性](../../experiments/ease-activity-null/results/chain-sensitivity.csv)

12 月 11 日的外审指出，先前报告的 **+0.00434 [0.00303, 0.00565]** 固定了原式的 $a,c$，加回的是实际负幅度 $m$ 与原候选背景 $e$ 之差。检验相对度数参照 $r$ 的偏差，应将打分写成 $p+\alpha e+\gamma r+\beta(m-r)$，固定 $\alpha,\gamma$，仅把 $\beta$ 从 0 切换到已选的 1.75。代码给四条链平均得到的原始负幅度 $n$ 乘了训练集尺度 0.90747。对这两种参照分别复算，沿用同一批开发用户和已选规则。[原固定系数对照](../../experiments/ease-activity-null/results/fixed-calibration.csv) · [坐标变换与复算协议](../../experiments/ease-activity-null/protocol.md#degree-centered-replay-after-external-review-2026-12-11)

| 固定哪条入选规则的背景系数 | $r=0.90747n$ 的 ΔNDCG@100 [95% 区间] | $r=n$ 的 ΔNDCG@100 [95% 区间] |
| --- | ---: | ---: |
| 度数模型 | +0.00435 [0.00306, 0.00564] | +0.00459 [0.00329, 0.00588] |
| 完整模型 | +0.00519 [0.00391, 0.00647] | +0.00494 [0.00367, 0.00622] |

固定度数模型背景、按原始幅度计算时，NDCG@100 从 0.15464 升至 0.15922。四项固定背景对照在前 20 名的区间都跨零。[逐项得分、配对增量与区间](../../experiments/ease-activity-null/results/degree-centered-fixed.csv)

## 判断

在这项开发比较中，真实配对提供了超出所测度数参照的前 100 名排序信息。这里的区间以拟合、验证选择和四条有限链为条件。相近的终点诊断不能证明链已完全混合。原正分与真实负幅度也来自同一个经验拟合，可能存在共同校准效应。此外，活动度和流行度以外的结构可以来自地点、曝光或口味。本先导不能给这些来源分配因果比例，也没有估计用户活动度对完整打分器的总作用。

## 下一步

12 月 11 日已启动条件零模型研究。独立复核后，将每份模拟在自身验证集选出的残差系数用于固定度数背景的消融，与 Yelp 原始幅度口径的 +0.00459 对照。预定 24 份模拟，每份各自重建训练图、四张参照图、筛选档案和评估档案。四条训练链从 32 到 64 的汇总参照分变化为 5.00086%，已按预设的 5% 容差延长到 128。[模拟协议与判断条件](../../experiments/ease-activity-null/pure-null-protocol.md) · [64 次时的比较](../../experiments/ease-activity-null/results/chain-length-decision-64.csv)

2026-12-11。先在同一条 Curveball 链的多个长度重新拟合负幅度表，跨独立链对照度数组合的表值和它们在固定历史上产生的参照分数。原先导每条链只保留了终点表。参照稳定后，在多份只含固定边际结构的模拟数据上生成训练互动、评价历史和目标，每份都重新拟合正负权重、估计参照、选系数和评价。若这种流程经常重现 Yelp 量级的增量，应优先解释共同拟合与校准如何产生增益。[采样检查点](../../experiments/ease-activity-null/nulls.py)

若真实增量超出模拟波动，再用预先隔离的真实划分确认。1,418 人已用于开发，历史 Yelp 测试结果也曾参与上一项研究的设计。跨数据集优先考虑 MovieLens-20M，BeerAdvocate 需先评估验证样本是否足以选系数。若要进一步区分地理结构，应保留市场或城市条件再重配。[历史测试集使用记录](../ease-negative-weight-ranking/external-protocol.md)

本次排名前的采样器、评分协议和数据图检查保存在 `2ec8890`。从仓库根目录使用锁定的 uv 环境和上一项研究的 Yelp 划分与已留存的 ridge-256 稀疏权重表。该权重表 SHA-256 为 `39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b`。零模型的四份度数表保存在忽略追踪的 `artifacts/ease-activity-null/`，流式裁剪不写出完整稠密物品权重矩阵。[输入恢复与原划分](../ease-negative-weight-ranking/reproduction.md) · [先导参数及验证行顺序摘要](../../experiments/ease-activity-null/results/run.json)

```sh
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
uv run --locked python experiments/ease-activity-null/nulls.py
uv run --locked python experiments/ease-activity-null/ranking.py
uv run --locked python experiments/ease-activity-null/check_ranks.py
```
