# 已知距离与共现后，哪些负边信息还值得加？

这是**事后解释**。Gowalla 的地理对手在其评估前规定，Foursquare 和 Brightkite 的地理迁移以及四组人的负分支加项均在看过原评估后提出。都使用已有开发用户挑选参数。这里没有再打开 Foursquare 传播后缀或保留人群。比较的范围是每套固定基准上的有限候选，不能当成独立验证了一个新模型。[依据、参数范围与顺序](spatial-extension.md) · [原有地理对手](selection.md)

## 先把地理条件交给对手

固定每套训练图已选的单跳共现 W。对候选 j，把历史地点与 j 的球面距离经过衰减后求和或取最大，再乘候选热度项。把这个分数与 W、全局期望 R 线性相加得到 Z。R 的系数可正可负。336 种距离和热度组合可使用冷地点，也可以只考虑暖候选。入选式均为 $(1+d_j)^\gamma\sum_{i\in h}(1+\mathrm{km}_{ij}/r)^{-1}$。前两行使用同一套参数。所有数值是全目录二值 NDCG@100。

| 队列 | $(\gamma,r)$ | 迁移距离参数 | 本地距离 | W | Z |
|---|---|---:|---:|---:|---:|
| [Foursquare 随机](../results/assessment/fsq-test/spatial-followup-36.csv) | (1, 0.5) | .348976 | .348976 | .373375 | .383355 |
| [Foursquare 时间](../results/assessment/fsq-chronology/spatial-followup-36.csv) | (1, 0.5) | .321499 | .321499 | .342567 | .347149 |
| [Brightkite](../results/assessment/bright-test/spatial-followup-36.csv) | (.75, 25) | .283363 | .308934 | .194480 | .315724 |
| [Gowalla](results/deployed.csv) | (1, 0.5) | 来源 | .364579 | .163780 | .369496 |

迁移固定 Gowalla 开发数据选出的距离核与指数，仍用当地的坐标和训练热度。前两行距离参数恰好相同。Z 在前三行分别比静态传播高 .007673、.004193、.060827。这部分 CSV 的 lo、hi 已对 36 项校正。地理元数据是额外输入，不能把这些差距归于更好的纯协同学习。

## 保留索引与保留权重

从同一个 $Z$ 单独增加一项并在开发用户上重新标定斜率。仅在本节中，$N=\mathbf1[M>0]$ 是裁剪后有向负边指示，$hN$ 数历史中有多少物品指向候选。它把所有边设为 1。主分析的 S 也保留负边位置，但给不同共访簇、热度档和候选的边不同均值。两者有不同的约束。$W_4$ 在本节的结果表里简记四个静态入口的第二跳，所扣背景与本次入口总量成比例。

| 队列 | 加负幅度 M | 加负边计数 N | 加四入口二跳 | N 相对 M 的 84 项同时区间 |
|---|---:|---:|---:|---:|
| [Foursquare 随机](../results/assessment/fsq-test/spatial-additions.csv) | +.000430 | +.001299 | +.000483 | [+.000519, +.001218] |
| [Foursquare 时间](../results/assessment/fsq-chronology/spatial-additions.csv) | +.000552 | +.001164 | +.000633 | [+.000291, +.000935] |
| [Brightkite](../results/assessment/bright-test/spatial-additions.csv) | +.000567 | +.000408 | +.002330 | [−.000992, +.000675] |
| [Gowalla](results/spatial-additions.csv) | +.000888 | +.000282 | +.001116 | [−.001345, +.000135] |

加 M 的四个上界均低于 .002。Foursquare 两组和 Gowalla 的下界大于零。故具体负幅度可提供小的边际收益。G、C、S 中任一种都没有在此背景上取得 .002 的点增益。对 Brightkite 的二跳，点估计达到 .002，同时区间 [.001120, .003540] 仍包含较小收益。

**增益发生在哪里。** 对每个用户，把原始折扣后的目标命中按三类相加，沿用包含全部目标的同一理想分母。Foursquare 随机组 N 的 .001299 增益中，有 .001286 来自与至少一件历史有直接共访的候选，另有 .000013 来自没有直接共访的暖候选。Gowalla 加 M 在后一类获得 .002048，直接邻居和冷候选却分别损失 .000771 和 .000389。它是各类目标对同一总分的贡献，未把其他目标移出候选。[随机](../results/assessment/fsq-test/spatial-reach-36.csv) · [时间](../results/assessment/fsq-chronology/spatial-reach-36.csv) · [Brightkite](../results/assessment/bright-test/spatial-reach-36.csv) · [Gowalla](results/spatial-reach-36.csv)

## 两个审阅问题

**负号本身有效吗？** 令 $A=\mathbf1[P>0]$，$T=\mathbf1[P+M>0]$，则 $N=T-A$。在每次只能加一个分数的限制下，对 A、T 和直接共现邻接 J 给同样的正负斜率搜索。在 Foursquare 随机组，计数 T 已能提升 .000866，N 比 T 再高 .000433，48 项区间 [.000089, .000777]。时间组 N 比 T 高 .000411，区间 [.000082, .000741]。N 也超过单独的 A 或 J。有了 T 和 A 即能精确恢复 N，这些数字不足以证明负号是独立的信息来源。在 Brightkite 和 Gowalla，N 相对 T 的区间均跨零。

**数过负边以后，再加幅度有价值吗？** 用相同开发划分，对两个变量分别穷举原来的 35 个档位，两个轴上原入围者均保留在第二轮。表中第一列差值为联合选出的计数与幅度减单独选出的计数。最后一列是计数与二跳联合减单独二跳。均是实际选中规则之间的差距。

| 队列 | 联合幅度后变化 | 48 项同时区间 | 已有二跳时加入计数 |
|---|---:|---:|---:|
| [Foursquare 随机](../results/assessment/fsq-test/spatial-count.csv) | −.000008 | [−.000046, +.000029] | +.000935 |
| [Foursquare 时间](../results/assessment/fsq-chronology/spatial-count.csv) | +.000016 | [−.000019, +.000051] | +.000609 |
| [Brightkite](../results/assessment/bright-test/spatial-count.csv) | +.000331 | [−.000373, +.001035] | −.000124 |
| [Gowalla](results/spatial-count.csv) | +.000732 | [+.000011, +.001452] | 0 |

Foursquare 的计数与幅度联合拟合中，计数斜率与单变量相同。新增幅度的标准化斜率仅 1/1024，单独加入幅度时为 1/16。区间很窄的原因之一是所选模型本身非常接近。在这套选择结果下，可以排除删掉幅度会损失 .001，不能排除其他幅度学习规则的潜力。相比之下，另两个队列的上界均超过 .001。Gowalla 的联合加项选出了负的计数系数和正的幅度系数，联合二跳中的计数系数则是零。[Foursquare 选择](../results/posthoc/fsq-count-audit.json) · [Brightkite](../results/posthoc/bright-count-audit.json) · [Gowalla](../results/posthoc/transfer-count-audit.json)

## 应用条件

用相同 Z 的全目录实现验证上述三个加项。Foursquare 在 38,048 个物品和 9,471,585 条保留负边上，Z、加 M、加 N、加二跳的数组量为 32.96、89.94、52.05、34.13 MB。只存索引省掉每条边四字节的数值，仍须存两字节目的地和每行起点。C++ 与原生分支在三个开发队列逐项比对，Z、M、N 的候选分数完全相同。二跳的浮点求和次序有差别，最大为 $4.77\times 10^{-7}$，各开发队列前百排序未变。四个已评估队列的这四种实现逐人 NDCG@100 均吻合到 $2\times10^{-13}$。参见 [C++](spatial_cost.cpp)、[封装和测量](spatial_cost.py)及[核验](../verify_spatial.py)。

同一批 512 份验证历史，常驻模型预热后按随机顺序测量九轮，固定 i9-13900H 的一枚逻辑 CPU。使用相同的 C++ 打分循环，计时包含清零、打分、屏蔽历史和全目录前百选择，不包含外部 ID 转换、网络和构建。下表单元格依次为数组 MB 与单用户中位微秒。

| 队列 | Z | Z 加 M | Z 加 N | Z 加四入口二跳 |
|---|---:|---:|---:|---:|
| [Foursquare](../results/posthoc/fsq-spatial-serving-cpu.csv) | 32.96 / 3,540 | 89.94 / 3,572 | 52.05 / 3,590 | 34.13 / 3,631 |
| [Brightkite](../results/posthoc/bright-spatial-serving-cpu.csv) | 1.24 / 645 | 13.29 / 649 | 5.30 / 663 | 1.52 / 670 |
| [Gowalla](../results/posthoc/transfer-spatial-serving-cpu.csv) | 3.07 / 1,410 | 26.64 / 1,421 | 11.03 / 1,423 | 3.81 / 1,454 |

Foursquare 上 Z 的 P95 为 5,921 微秒，三个加项为 6,037、6,045、6,031 微秒。以同轮同用户计，三个加项的延时差中位数分别为 +25、+40、+87 微秒。只存索引节约数组空间，未观察到加速。逐项计算球面距离本身很贵。独立实现中，单独的[距离规则](../results/posthoc/fsq-spatial-cpu.csv)与加上单跳图的版本中位都在 3.5 毫秒左右。计时仅对应这里的穷举实现。临近的延时不足以支持通用的快慢次序。空间索引、近似召回或并发服务仍需另测。

首次写出计时汇总时使用了稀疏矩阵不支持的长度操作，已改为读行数。重跑了全部平台和轮次，未改动打分器或参数。

前百变化不能外推到别的列表长度。Foursquare 随机组加 N 相对 Z 的 NDCG@20 变化为 −.000033，@500 为 +.006044。时间组分别为 +.000296 与 +.005233。两组 @500 的召回率也提高。这是额外的截断诊断，不能用更有利的截断位置替换主要指标。[随机组](../results/assessment/fsq-test/spatial-depth.csv) · [时间组](../results/assessment/fsq-chronology/spatial-depth.csv)

本组实验解释了何时索引仍携带可用信号。尚无足够依据将其作为节省全系统资源的新算法。地理项可访问额外数据，计数与幅度都需要先拟合负表，离线模型选择和构建成本也依然存在。
