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

第三行相对第二行提高 **0.00485**，用户内配对 95% 区间为 **[0.00358, 0.00612]**。第三行在验证筛选时把度数参照权重选为零。把第二行所有已选系数锁住，只加回真实残差，增量仍有 **0.00434 [0.00303, 0.00565]**。这项固定系数比较在前 20 名的区间为 [−0.00114, 0.00285]。用四条链各自的参照替代汇总表、保持已选规则，主增量为 0.00473–0.00484。[各档位结果](../../experiments/ease-activity-null/results/holdback.csv) · [固定系数核对](../../experiments/ease-activity-null/results/fixed-calibration.csv) · [链间敏感性](../../experiments/ease-activity-null/results/chain-sensitivity.csv)

## 判断

在这项开发比较中，真实配对提供了超出所测度数参照的前 100 名排序信息。这里的区间以拟合、验证选择和四条有限链为条件。相近的终点诊断不能证明链已完全混合。原正分与真实负幅度也来自同一个经验拟合，可能存在共同校准效应。此外，活动度和流行度以外的结构可以来自地点、曝光或口味。本先导不能给这些来源分配因果比例，也没有估计用户活动度对完整打分器的总作用。

## 下一步

2026-12-10。这个增量值得在新的用户划分上确认。优先反证同一拟合的正负分是否会在纯零模型数据中也产生表面上的“真实配对优势”。在生成数据上对称重跑打分比较，然后用独立的真实用户检验相同机制。若要进一步区分地理结构，应保留市场或城市条件再重配。

本次排名前的采样器、评分协议和数据图检查保存在 `2ec8890`。从仓库根目录使用锁定的 uv 环境和上一项研究的 Yelp 划分与已留存的 ridge-256 稀疏权重表。该权重表 SHA-256 为 `39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b`。零模型的四份度数表保存在忽略追踪的 `artifacts/ease-activity-null/`，流式裁剪不写出完整稠密物品权重矩阵。[输入恢复与原划分](../ease-negative-weight-ranking/reproduction.md) · [先导参数及验证行顺序摘要](../../experiments/ease-activity-null/results/run.json)

```sh
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
uv run --locked python experiments/ease-activity-null/nulls.py
uv run --locked python experiments/ease-activity-null/ranking.py
uv run --locked python experiments/ease-activity-null/check_ranks.py
```
