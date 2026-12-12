# 评审意见、核验和保留的限制

2026-12-13。下表记录哪些批评改变了分析、哪些原建议在验证后没有采用。前序专家交接来自 elecdot，本轮独立审阅由不同上下文的 AI 审阅者完成。两者的证据边界不同。本轮没有向外部上传数据或委托期刊评议。

## 选择和实施

| 时点 | 重要意见 | 核验与处理 |
|---|---|---|
| 继承旧实验 | [旧交接](../../handoff/ease-negative-weights/handoff-1211.md) 指出固定正分时不能再把正负表总量当作负分支的可用额度。前一轮另发现 21/24 份模拟碰到旧背景参数边界。 | 使用[已扩大的 4,338 点](../ease-background-range/README.md)。固定拟合内的剪枝预算仅对已保留有向负边计数，逐项另报总字节。两项早期稀疏例外方案无法装下组表的事实保留在[设计记录](../../experiments/ease-market-granularity/model-plan.md)。 |
| 市场条件零模型 | 应区分保持用户分市场次数、保持物品热度与锁住同一批评价历史。还需确认两张经验表来自同一拟合时的依赖。 | 核对二值边际、跨市场共现总数和历史掩码。审阅者从原始筛选分数重选了 50 组赢家。初版交叉比较漏了未校正的 Q，已在打开这些评分前补入，并增加固定 P、E 时交换 M 的对照。[协议](../../experiments/ease-market-granularity/protocol.md) · [结果](../../experiments/ease-market-granularity/matched-report.md) |
| 数据和外部范围 | 是否复用了用户，地名与坐标能否当作真实候选范围，分组是否偷偷保留具体身份？ | 单独重建词表、用户组、训练和开发档案，并为最终矩阵另加二值和数值摘要。按用户计时队列与训练仍共享观察期。近邻城市中心存在重叠。Brightkite 的地点编号取决于固定发布档案的首次出现次序。Gowalla 与旧研究用户无交集，仍共享若干地点。排除单例、稀薄单元的结果和严格回退版本同时报告。[分组边界](../../experiments/ease-market-granularity/external-design.md) · [独立核对](../../experiments/ease-market-granularity/independent_checks.py) |
| 正表与传播 | 查询级选择、重复扩充、正表传播和按热度校正均有先例。直接图应得到同样的深度选择机会。 | 正表与直接图都比较八个有限深度、完整传播和六个静态前缀。增加按正表单跳赢家的正则重跑。保留原 8、18、25 项区间。对实际存法的联合声明使用 37 项。校准后额外负系数为零时对照必然同分，另报非零挑战者。[设计](../../experiments/ease-market-granularity/operating-assessment.md) · [传播先例](../../experiments/ease-market-granularity/propagation-prior.md) |
| 资源核对 | 同一公式的两种实现也可能改变并列顺序。二部图每次乘法均要去掉自环，静态前缀需要存储。 | 用单点、无正分、冷输入、已见入口、截断处平局等小例对照稠密乘法。硬件报告区分常驻数组、临时工作区、进程峰值和单次调用。工作区外不共享训练邻接。按实物实现重新对照质量和开销。[后缀名单变化](../../experiments/ease-market-granularity/results/assessment/fsq-suffix/ranking-change.csv) |
| 理论与反例 | 保留原负边支撑能否恢复所有幅度？用截断正表回归会不会只漏报、不误报？ | 对同支撑的五点构造核对整数正规方程，80 块恰符合全目录 1% 裁剪，固定长度下界 127 比特。另构造 35 件物品同时发生漏报与误报。全图给定时，非负回归是检验丢失小正边的诊断，仍需拟合和存储输出。[代码](../../experiments/ease-market-granularity/counterexamples.py) · [推导与实测](../../experiments/ease-market-granularity/finite-results.md) |
| 片段与输入长度 | 切段会抹去近九成非对角共访。把完整图学到的簇借给切段图，会引入额外信息。 | 增加期望 Gram 对照，匹配训练物品度与交互数。主比较固定另一训练图给出的簇，另做本块重学、地理标签、打乱标签和组码交叉。三份短查询先在人内平均，成对保留同一目标和同一候选集。[用户干预](../../experiments/ease-market-granularity/fragment/design.md) · [预先补充的标签核对](../../experiments/ease-market-granularity/fragment/label-checks.md) |

## 最影响最终判断的反证

**总分提高时，究竟省掉了什么？** 审阅者要求在 C 与 M 之间插入 S，保留负边支撑只替换幅度。建议另加 H，保留负表，只加 G−C。两项在最初几套数据上是事后分析，在新 Gowalla 上则已预先规定。对每个用户，F 到 G 沿这三步精确闭合。它只是一个替换顺序，另给全次序平均。G 的收益可以来自一个本来没有负边的位置。把它解释为组均值无损恢复了逐对信息，会与[匹配候选的排序](../../experiments/ease-market-granularity/results/assessment/fsq-test/within-auc.csv)及[按物品平均的召回](../../experiments/ease-market-granularity/results/assessment/fsq-test/popularity.csv)矛盾。

**扣掉度数项的影响多大？** 新 Gowalla 的 b 为 16。相对 B 单独加真实负幅度高 0.051735，再扣 D 降 0.005050。同时替换的 0.046685 不宜全归于负边。用统一、物品度数、来源热度档和同组正权重四种补分量，在训练期匹配加权总量。Foursquare 上以同组正权重替代 H 的组负幅度加分，反而提高 0.001561。Gowalla 上 H 的增益相对统一补分没有稳定优势。这些比较不足以支持新颖性来自负表本身。[新用户的额外控制](../../experiments/ease-market-granularity/transfer/results/review-controls.csv) · [首次随机队列](../../experiments/ease-market-granularity/results/assessment/fsq-test/review-controls.csv)

**该不该继续加新数据？** 一项后期意见建议以机制证据收束。之所以追加一次残余用户验证，是因为 Brightkite 开发集上市场多重图的闭式期望明显超过最好的已测传播对手，值得挑战其空间解释。后来发现更便宜的区域热度在全目录上胜过市场期望，球面距离在暖候选上仍明显更好。没有继续挑选新的样本或分区以寻求相反结果。[独立挑战](../../experiments/ease-market-granularity/transfer/design.md) · [暖候选核验](../../experiments/ease-market-granularity/transfer/results/warm-pairs.csv)

**只数负边就能去掉幅度吗？** 在加入更强的地理基准后，独立审阅要求比较总边数、正边数和负边数，并且单独检验计数与幅度同时存在的情形。总边数减正边数恰好得到负边数。Foursquare 的负边数在两个队列上都胜过单独的总边数，但差距只有约 .0004。已有计数时联合校准幅度，仅在 Gowalla 上的 48 项区间下界高于零，Brightkite 和 Gowalla 的区间上界都不能排除损失 .001。又比较了直接读取 W 的邻接指示和利用同一张图的四入口二跳。后者在两个短档案平台均胜过只数负边。[审阅后的对照](../../experiments/ease-market-granularity/transfer/spatial-results.md)沿用已评估队列。审阅者没有提出启用新用户的必要证据。

## 审阅能确认到哪里

前期审阅涉及原始资料、生成程序、筛选锁与小矩阵。运行中本机工具更新，后期新审阅上下文不能重新打开仓库，采用了包含原问题、约束、公式、判据和数字的证据包。后期审阅提供解释和设计质疑。程序和结果由主研究进程用单独实现、全排序及按 SHA-256 的复算核验。后缀列表错误、线程差异及静态传播舍入影响见[复现记录](../../experiments/ease-market-granularity/README.md)。这些步骤仍然不能估计面对另一种收集过程时的泛化误差。

建议把原始数据中的用户保留在既定角色。若日后检验新的学习规则，Foursquare 长度干预保留的 19,823 位用户尚未在本研究中评估。选择这批人也只能给同一平台的另一组证据。
