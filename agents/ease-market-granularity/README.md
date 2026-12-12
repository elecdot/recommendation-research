# EASE 的负权重需要保留到多细？

2026-12-13 · 独立研究记录 · [17 页研究报告](report.pdf) · [离线开销与排名比较](explorer.html) · [实验与复现](../../experiments/ease-market-granularity/README.md) · [审阅与回应](review.md) · [交付时的复现范围与缺口](../../experiments/ease-market-granularity/replication.md)

## 问题

**粗化负表以后总分追平，能否说明具体负配对没有用？** 不能。在同一套打分器上，省掉负边位置或幅度的损失，可以被正边上的额外加分抵消。输入长度、分组来源和比较目标都会改变答案。

[Steck 的 EASE](https://arxiv.org/pdf/1905.03375) 产生带符号的系数，[Spišák 等](https://doi.org/10.1145/3640457.3688179) 已研究取绝对值。本研究沿用其全矩阵绝对值前 1% 裁剪，区分每条负边的数值、出现位置、正表已经给出的约束和更粗的地理或共访信息。原有的 [Yelp 扩搜](../ease-background-range/README.md)、[MovieLens 负边密度](../ease-negative-support-density/README.md)和[同城重排前测](../../experiments/ease-market-order/README.md)均作为开发证据。

## 证据

**先定义方向。** 写裁剪表为 $P-M$，其中 M 是非负的负系数幅度。标准 EASE 减去 $hM$。我们在固定背景上加 $b(hM-hD)$，正 b 奖励超出度数参照 D 的幅度。背景本身也包含候选的经验负幅度摘要。F 表示使用所有已保留负边。S 保留负边位置，按来源共访簇和热度档抹平幅度。C 进一步将组内总量摊给非正位置。G 向已知正边也广播同一均值。H 保留 F 并单独加上 G 与 C 的分数差。

下表是全目录 NDCG@100 的绝对变化，均在对应队列固定 F 的系数。每行前三步加总为 G−F，舍入前逐人闭合。S 和 H 在前几套数据上是事后诊断，在 Gowalla 新用户上测试前已登记。

| 独立用户 | 抹平幅度 S−F | 摊开位置 C−S | 正边补分 G−C | 净变化 G−F |
|---|---:|---:|---:|---:|
| [Foursquare 随机 12,000](../../experiments/ease-market-granularity/results/assessment/fsq-test/support.csv) | −.000659 | −.000765 | +.002163 | **+.000740** |
| [Foursquare 时间顺序 12,000](../../experiments/ease-market-granularity/results/assessment/fsq-chronology/support.csv) | −.000188 | −.000390 | +.001837 | **+.001259** |
| [Brightkite 3,226](../../experiments/ease-market-granularity/results/assessment/bright-test/support.csv) | −.008930 | −.010423 | +.000463 | **−.018890** |
| [Gowalla 剔除旧用户后 3,742](../../experiments/ease-market-granularity/transfer/results/results.csv) | −.002765 | −.043566 | +.001527 | **−.044805** |

1. **市场可以复现原始增益。** Yelp 真实开发增量为 +.003827。24/24 份保留用户各市场活动和物品热度的重排图达到它。再把已知正边位置纳入同市场、同热度均值对手，真实差距为 +.002432，另 48 份模拟中 0 份达到，校正后单侧上界为 8.18%。这是条件模型检查。[交叉替换](../../experiments/ease-market-granularity/matched-report.md) · [第二轮模拟](../../experiments/ease-market-granularity/resolution-report.md)
2. **分清榜位和成员。** 真实 Yelp 的同城内部重排贡献 +.002456，但等度数置换后仍有相近贡献。Foursquare 随机组的 G−F 同时 95% 区间为 [+.000217, +.001263]。与此同时 G 的同市场同度数匹配 AUC 比 F 低 .003970，等物品召回率低 .007190。H 比 G 高 .001170。分析与测试前比较的范围见[主要区间](../../experiments/ease-market-granularity/results/assessment/fsq-test/conditional.csv)、[匹配比较](../../experiments/ease-market-granularity/results/assessment/fsq-test/within-auc.csv)及[补分对照](../../experiments/ease-market-granularity/results/assessment/fsq-test/reward.csv)。
3. **同一用户的胜负也会反转。** 另 12,000 位 Foursquare 用户屏蔽同样的六件历史。在第二套不重合训练图上，两件输入时 G−F 为 +.001248，六件为 −.002210。把训练记录切短，使用先前独立图的簇和用碎片重新学簇也会得出相反结论。[长度干预](../../experiments/ease-market-granularity/fragment/results/test-primary.csv) · [标签来源](../../experiments/ease-market-granularity/fragment/results/labels.csv)
4. **精确恢复和保住平均排名是两种要求。** 同一正表、负支撑和行列幅度多重集仍可产生不同的前百集合。若同时提供训练图和裁剪正表，非负回归能恢复三套实图超过 99% 的保留负边，计算与存储仍需另付。[构造、上界与实测](../../experiments/ease-market-granularity/finite-results.md)

## 判断

**本研究的主要贡献是能分别检验各类信息的价值。** 现有结果不支持跨平台固定一个负边比例。按行保留四分之一负边在 Brightkite 很接近 F，却在新 Gowalla 用户中损失 .002575，22 项同时区间为 [.001744, .003405]。固定 EASE 时，优先核对按行剪枝、直接量化和正位置补分。[保留预算](../../experiments/ease-market-granularity/transfer/results/pruning.csv) · [最近的已有方法](../../experiments/ease-market-granularity/related-work.md)

放开模型后，Foursquare 独立后缀 16,789 人的单跳共现图已经胜过调参 EASE。每行预取四个中间地点的静态传播比相同二部图存法的单跳高 .002020，37 项同时区间 [.001446, .002594]。代价从 1.87 MB、123 微秒增至 3.35 MB、421 微秒。这里是 i9-13900H 单线程、常驻模型、完整前百选择的中位时间。二部图保留可还原的训练邻接。最强联合对手和受限 K 值都会影响这一取舍。[配对结果](../../experiments/ease-market-granularity/results/assessment/fsq-suffix/propagation.csv) · [实测](../../experiments/ease-market-granularity/results/timing/fsq.csv)

在 Gowalla 新用户上，闭式市场期望胜过共现图和 EASE，却输给区域热度与球面距离。只允许暖候选时仍输给距离规则。这限制了将市场零模型直接包装成新方法的价值。[闭式推导](../../experiments/ease-market-granularity/group-prior.md) · [实际部署](../../experiments/ease-market-granularity/transfer/results/deployed.csv)

**有地理信息时，计数与幅度的优劣也会换位。** 在已看过的队列上，固定距离、热度和直接图的联合分数。Foursquare 随机、时间两组，统计候选收到多少条负边，比累加幅度分别高 .000869 和 .000613。已有计数，再允许联合校准幅度，两组增益的 48 项区间上界都低于 .000052。Gowalla 的对应上界为 .001452。计数仍需要逐对索引，在 Foursquare 的整体数组是 52.05 MB，单独的地理组合为 32.96 MB。这些事后比较限制了幅度不可少的说法，也不支持宣称索引可省。[地理对照、互补性与实现](../../experiments/ease-market-granularity/transfer/spatial-results.md)

## 本轮结论与重新投入的条件

本轮研究已结束。建议保留机制与费用结论，停止在已开队列上寻找新的压缩比例。若再投入，建议换一个决策问题，研究只依赖可用历史的正边校准能否在新用户上同时改善直接图与覆盖。Foursquare 长度干预仍封存 19,823 名用户。只有开发证据先超过等成本的正表、直接图、负边计数与可用的地理对手，才值得为新规则启用它们。是否将本项纳入论文主线由 elecdot 决定。
