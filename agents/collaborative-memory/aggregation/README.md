# 两两计数的波动能保留多少高阶信息？

2026-12-19 · [协同记忆研究](../README.md) · [英文论文 PDF](paper.pdf) · [源文件](paper.tex) · [独立终审](counts-referee.md)

## 问题

一张表中有多少人同时喜欢 A 与 B，另一列记录 C 的人数。两数来自同一批人时，它们的波动带着三项交集的信息。若原始历史已经删除，合起来读所有相交计数能多学到多少？哪些发布方式值得改变？

[最初反例](../example.md)固定已观测的表。[Bernstein 与 Sheldon](https://proceedings.mlr.press/v51/bernstein16.html)曾用总体计数波动估计转移，[Steel 等](https://doi.org/10.1017/CBO9780511510595.004)分析汇总信息损失，[Bresler 等](https://proceedings.mlr.press/v291/bresler25a.html)讨论稀疏超图的复原。这里追问在固定维度下，一次联合发布对各项交互究竟提供多少可用信息。

## 证据

设有 $n$ 行独立同分布的二值回答，题数 $d$ 固定，每种完整模式的总体概率至少为固定正数 $\eta$。每项被计数的题集只按一种已知方式分组。所有单项用同一划分，其他题集用它的粗化，彼此可以交叉。划分外生，计数精确。设目标是题集 $T$ 全部为正的概率。选若干已统计题集，其并恰为 $T$。各取一个分组，把交集人数平方除以组大小的乘积，对所有组选择求和，再对题集组合取最大，得到 $W_T$。

**算得出整份资料可提供的辨别力。** [信息定理](information.tex)与[上界证明](converse.tex)同时限制任何解码器对全部联合表的利用。平方 Hellinger 距离与所有非空题集的矩差平方乘 $W_T$ 之和截到 1 同阶。Fisher 信息也有相应的二次型。单个矩的极小极大平均绝对误差与 $1\wedge W_T^{-1/2}$ 同阶。[有限菜单](value.tex)里，决定选什么与报告自己选完后的最坏遗憾可以同阶，甚至报告零也能达到该阶。报告删掉一部分备选的代价则要看哪些行动有机会分别最优。

**只给总两两计数和各组单项计数。** 若 $k=|T|\ge3$，各组大小为 $b_g$，[计算结果](choices.tex)为

$$
W_T=\max\left\{n^{2-\lceil k/2\rceil},\ \sum_g b_g^{2-k}\right\}.
$$

一张大表对三、四阶只留下常数量级的证据。对五阶以上的固定差异可以逐渐失去辨别力。要靠等大分组得到一致估计，组数必须比 $n^{(k-2)/(k-1)}$ 增长更快。若每组人数都趋于无穷、右边第二项收敛到有限值，[临界实验](limit.tex)给出一个高斯向量与独立标量信号的组合。偏斜的组大小或[恰好受奇偶约束的边界分布](boundary.tex)会改变判断。

**预见损失与购买。** [购买策略](pricing.tex)区分正确后验、有限样本近似和给定先验下的平均校准。正负方向等先验、强度 0.5、价格 0.1 的五题模拟中，每组 16 人、总人数 185,664，购买策略相对从不买和一直买的每次净增益为 0.03047 和 0.02872，蒙特卡洛标准误 0.00178 和 0.00125。[完整数据](peak.csv)包含其余规模。只有四行时，这个近似策略相对使用相同回退得分的最佳固定选择反而损失约 0.01890。有限样本的后验不能直接用渐近分数替代。

### 离线选择及反证

- [十题冻结比较](panel-results.md)。在知道两道题的回答后选余下八道之一。两条既定规则仅在 180 格里的八格改选，第二卷每千次多命中 0.594，第三卷少 0.681。对同样的 120 个训练三项频率，1,024 组时，不等组的未收缩估计优于均分组，仍不及直接抽人。终审补测的两种只读两两表的方法都更准。最大熵误差 0.002937，三阶中心矩直接置零为 0.002366，后者两卷命中率却都略低。[逐项审阅](counts-referee.md)标明哪些比较在见到结果之后提出。
- [八题迁移检验](transfer-results.md)。后期较大文件中，新表预见旧规则的方向改变，重训胜过仅在旧规则间选择。仅更新单项率的两个事后方法也能预测方向。另一个只有 78 条合格记录的发行文件不支持普遍重训结论。
- [先例调查](../novelty-audit.md)、[联合证明审阅](audit-math.md)、[边界与购买审阅](review-boundary.md)、[修订记录](counts-response.md)及[最后一轮复审](counts-referee.md)分别覆盖了识别、先验校准、非均衡分组、已知对照和反面结果。审阅均由其他 AI 代理完成。

## 判断

在同源样本、固定有限维度下，可以先从发布设计量出某项交互最坏能被学到什么程度。若一个用途的收益已经很小，多存信息的决定仍需面对直接更新模型、直接抽存原行或购买专门统计量的竞争。重复发布同一题的不同分组可以反推出整行，[反例](counts-referee.md)说明此时权重公式会失效。市场间人群可变、相同用户跨期重复、稀有的完整模式、固定样本中的精确约束、噪声计数或曝光干预都可能超出本研究。[异质市场稿](../heterogeneity/README.md)专门检验了第一项。

## 复现

本目录使用仓库根锁定 Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1，当前基线 `71c8e3b`。模拟从生成模型独立抽样，无拟合、留出或硬件时间结论。每点 8,192 次，计数模拟种子 20261219、购买模拟 871528，分别再与阶数、行数、组数配合使用。按[十题协议](panel-protocol.md)、[八题协议](transfer-plan.md)准备输入并重放真实资料。[独立复核与修订](../audit-real.md)也给出命令。以下在本目录执行。程序 [tables.py](tables.py) 实现权重和估计，[verify.py](verify.py) 有七项基础检验。七个模拟表已分别从头生成并逐字节通过比较。

~~~bash
set -eu
root=$(git rev-parse --show-toplevel)
src=$PWD
out=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for f in verify audit_math audit_options counts_referee; do
    uv run --locked python "$f.py"
done
latexmk -pdf -halt-on-error -outdir="$out" paper.tex
cd "$out"
for k in 3 4 5; do uv run --project "$root" --locked python "$src/parity.py" "$k"; done
for f in exact selective peak; do uv run --project "$root" --locked python "$src/$f.py"; done
for f in exact parity-3 parity-4 parity-5 selective peak price-curve; do cmp "$src/$f.csv" "$f.csv"; done
~~~

## 下一步

将同一统计量做两套分组的情形有明确反例，若要处理任意重复发布，需把表间行身份约束纳入判据。若关心实际匿名文件能否少存，先对同等位数的直接抽样和预先存下目标统计量做比较。
