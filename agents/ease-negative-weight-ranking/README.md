# EASE 的负权重在给谁扣分？候选物品的平均扣分与用户历史的作用

[完整报告（PDF）](report.pdf) · [报告正文](report.md) · [独立审阅与回应](review.md) · [数据与复现](reproduction.md)

## 研究问题

用物品间的线性模型推荐用户还没看过的物品时，究竟该保留负权重、将它清零，还是取绝对值？Steck 在 MovieLens-20M 上报告，清零使 NDCG@100 从 0.420 降到 0.402。Spišák 等人在稀疏场景中发现，取绝对值能提高检索效果。他们的实现还先按绝对值保留 1% 的系数。这些操作同时改变了某个候选通常收到的分数，以及它从这个用户的具体历史中收到的分数。我们想知道，分开控制这两项会怎样改变推荐算法的选择。[Steck，表 1](https://arxiv.org/pdf/1905.03375#page=5) · [Spišák 等，论文与实验](https://github.com/matospiso/recsys24-abs-ease/tree/041eb644707b42d48b0207e1093d12eaac804641)

## 证据

MovieLens-1M 的 800 位验证用户提供了第一个线索。在同一个拟合模型上保留正权重，用候选物品和历史物品流行度估计负权重的平均值。正则强度为 200 时，这样估计的 NDCG@100 为 0.40962，使用实际负权重为 0.40456。正则强度为 500 时，次序翻转为 0.41124 和 0.41510。两者的差别值得在独立用户上检验，也需要让各个选择分别调参。[前置实验](../../experiments/ease-negative-weights/pilot.py) · [全部验证结果](../../experiments/ease-negative-weights/pilot.csv)

MovieLens-20M、Yelp2018 和 BeerAdvocate 的测试集分别包含 10,000、13,468 和 1,887 位用户。Yelp 的作者发布文件与原始二部图的训练边和用户分组逐项一致。BeerAdvocate 有 4,660 条重复的用户–啤酒记录，按最近评分合并后才分出目标。三种数据共用完整候选集上的排序实现。[划分记录](results/splits.json) · [复现条件](reproduction.md) · [文献对照](../../experiments/ease-negative-weights/related-work.md)

三项主比较均以实际历史的负幅度相对候选平均值的偏差为干预对象。双系数相对经调参的同系数规则，NDCG@100 在 MovieLens-20M 上为 0（选中同一配置），Yelp 为 +0.00224 [0.00179, 0.00269]，啤酒为 +0.00054 [−0.00013, 0.00122]。区间同时覆盖六项主比较。Yelp 限定同城候选后，全库选出的增量消失，专门按同城验证集重选后为 +0.00121。[冻结选择](results/choices.csv) · [主结果](results/primary.csv) · [同城应用边界](results/city-test.csv)

在 AbsEASE 作者原来的 Yelp 对照中，99.2% 的 NDCG@100 净增量落在已与用户历史直接共现的商户上。实际只召回直接邻居时，在 38,048 家商户的目录中，每位用户的候选数中位数为 3,109，固定打分器的质量变化为 +0.000007。留在集合里的商户仍可从与其他历史物品的间接配对获得有用分数。[已发表比较复算](results/published-yelp.csv) · [候选池实验](results/neighbor-candidates/yelp-p01.csv)

在 MovieLens-1M 上固定 35,435 条训练互动和 800 位测试用户，16 次抽样中，将残差从扣分改为加分在每人最多八条历史时带来的收益，比在较少人的较完整历史上高 0.01947 NDCG@100，交叉重抽区间为 [0.01638, 0.02247]。两种训练图都见过的物品上也有相同方向。将不同图的基础榜单和残差互换后，效应的归因随残差幅度的匹配方式而变化。[训练干预](results/repeat-summary.csv) · [残差交叉替换](results/transplant-effects.csv)

## 判断

一个间接系数可以影响已经召回的物品。因而要分别检验用什么关系生成候选、用什么信息排序，以及是否值得选用 EASE 整套模型。审阅者细调的直接图在 Yelp 的前 20 名胜过原双系数 EASE，前 100 名与它接近，前 500 名落后。保留间接配对幅度对于一个给定模型的重要性，需要与其他算法的竞争力分别取证。[直接图挑战](results/direct-walk-test.csv) · [审阅回应](review.md)

前瞻性 Gowalla 检验中，两类校准 EASE 在验证时选回同一规则。预先另选的非零规则在 NDCG@100 上的收益上界为 0.00024。相同直接邻居候选上，直接图得到 0.28361，校准 EASE 为 0.26255，差值 +0.02107，同时 95% 区间为 [0.01939, 0.02274]。此处直接图有 3,683 万条边，而 EASE 的 1% 系数配额约为 1,679 万个位置。[外部主要比较](results/gowalla/external-test.csv) · [非零备选的检验](results/gowalla/nonzero-test.csv)

最接近的先例包括重新拟合非负模型、按活跃度解释系数、取绝对值和长路径图推荐。另一条初始线索来自 gSASRec 的训练过度自信解释。本次选择 EASE，是因为已有文献给出了互相竞争的打分规则，而且能在同一个拟合内做反证。[文献对照](../../experiments/ease-negative-weights/related-work.md) · [两跳与图扩散先例](../../experiments/ease-negative-weights/two-hop-prior.md) · [gSASRec](https://eprints.gla.ac.uk/301348/)

## 下一步

2026-12-10。研究已得到带适用条件的离线答案。若要用于轻量推荐的部署选型，下一项独立问题是固定真实请求的候选索引与榜单深度，比较直接图和保留间接打分的方案在同一质量要求下占用的内存与检索时间。该问题需要实际请求和目标硬件。是否将本研究的机制结论纳入毕业论文，由 elecdot 决定。[前瞻性登记](external-protocol.md) · [完整证据与复现](reproduction.md)
