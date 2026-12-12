# EASE 的负分需要知道用户去过哪家店吗？

## 问题

2026-12-12，elecdot 委托研究负权重的信息粒度，并判断哪些结构值得保留。扩搜后的 Yelp 开发增量为 +0.003827。电影在六档负边密度上直接校准残差都选了零。Yelp 筛选榜上，固定城市位置后重排同城商户仍有收益。在正分给定时，负分这一侧需要具体历史商户，还是每个市场、流行度层或协同分组的历史计数就够用？[搜索审计](../ease-background-range/README.md) · [电影实验](../ease-negative-support-density/README.md) · [榜单前测](../../experiments/ease-market-order/README.md)

## 证据

第一阶段按市场固定两端边际，在整个重组图上拟合和裁剪。历史 Yelp 的所有比较均用于开发。28 次拟合都保留了已知同市场 2,338,644、已知跨市场 1,581,212、至少一端未定位 3,573,370 次有向非对角共现。12 条链的平均参照投影从 64 到 128 次尝试每活跃行变化 5.32%，两个各四条独立参照库相差 9.31%。[预定口径](../../experiments/ease-market-granularity/protocol.md) · [逐图核对](../../experiments/ease-market-granularity/results/market-reference-fits.csv) · [有限链精度](../../experiments/ease-market-granularity/results/stability/training-128.csv)

在原 1,418 位开发用户上，按全部替换路径取平均，榜单上已知市场内部重排贡献 +0.002456。24 次在相同训练度数内全局打乱已定位市场标签时，平均仍为 +0.002506。24 次按每位用户的前百进出状态和候选热度匹配机会后，平均为 +0.002571。由此，看到同市场内的收益不足以证明真实地理标签有特别的解释力。按负边的两端拆分，同市场为 +0.001484，跨市场 +0.000500，未定位来源到已知候选 +0.001121。两个分解针对的操作不同，各自在逐人层面加总到同一个原始增量。[榜位和配对路径](../../experiments/ease-market-granularity/results/development/attribution.csv) · [置换结果](../../experiments/ease-market-granularity/results/development/market-placebos.csv)

已有的图零模型、关系蒸馏、稀疏例外与邻域补分方法会限制算法的新颖性。新的比较把这些操作放在相同正表和相同用户上，进一步区分只看分组计数、利用正表隐含的零值和显式存储负边。按市场与精确热度分组时，排除候选自身后只剩一个来源的格子覆盖了筛选档案可用负幅度的 30.13%。[原始论文、先例和代数推导](../../experiments/ease-market-granularity/related-work.md) · [身份覆盖](../../experiments/ease-market-granularity/results/development/identity-exposure.csv)

在 24 份市场与物品边际固定的模拟中，**24/24** 重现了 +0.003827 的历史增量，平均 +0.010744。换为市场条件均值作对手后，真实增量是 +0.003606，**0/24** 达到。只合并历史来源时，进一步复用正边位置使模拟中的差距消失，却在真实拟合和真实评价同时出现时留下 +0.002432。[选择、交叉替换、区间和数值复核](../../experiments/ease-market-granularity/matched-report.md) · [有限正则与不可辨识性](../../experiments/ease-market-granularity/finite-prior.md)

## 判断

若经过独立校准的分组规则保有完整模型的实用收益且省下额外的负边表，就有压缩价值。若一个只用正表的廉价对照达到同样效果，应以它为竞争者。稀有分组可能隐含具体身份，市场标签也无法记录每次曝光。

## 下一步

在另外 48 份模拟中固定系数复核正边校正，并在新地点数据上以独立档案挑战候选方法。Foursquare 从独立词表队列选了 38,048 个地点，训练用户、互动数与每个档案长度的人数都与 Yelp 匹配。另用 Brightkite 检查极短历史。[第二轮固定判据](../../experiments/ease-market-granularity/resolution-design.md) · [外部划分](../../experiments/ease-market-granularity/external-design.md) · [方法比较和实用门槛](../../experiments/ease-market-granularity/model-plan.md)
