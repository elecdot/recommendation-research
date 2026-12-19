# 没有一个三项计数确定，还能决定给谁推荐什么吗？

2026-12-19 · [研究总览](../README.md) · [英文论文](paper.pdf) · [源文件](paper.tex) · [初始设计](plan.md) · [独立终审](end-review.md)

**可以确定很多选择。** 对同一批人的完整二值回答，只留下各小组的精确两两计数。一次请求均匀选一人，揭晓十个回答中的任意两项，在其余八项中选一项，希望答案为正。即使知道完整档案，决策者也不知道抽中哪一行，只能在给定输入的人群中最大化命中率。本研究对每次分组分别枚举**所有相容的整数档案**，问能否给出一个对它们都最优的选择。

[原始资料](../aggregation/panel-protocol.md)为 Jester Dataset 1 卷 2、卷 3，分别有 23,494、24,904 位答全十题的用户，评分大于零记为正。每卷各 32 次独立随机分组，名义组长 8。每次只有一份发布，不能把多次发布叠加。各格按出现频率加权。下面是每次先精确求解、再按卷平均的结果。

| 确定性或最坏情况问题 | 卷 2 | 卷 3 |
|---|---:|---:|
| 全局三项全正计数能唯一确定几个，满数 120 | 0 | 0 |
| 能确定至少一个共同最优项的请求占比 | 95.9587% | 98.8723% |
| 能确定最小编号最优项的请求占比 | 95.6846% | 98.8162% |
| 给每个输入都返回任意最优项，最少补充位 | 7.375 | 2.21875 |
| 同一要求，指定并列时取编号最小者 | 7.875 | 2.3125 |
| 不补充数据，确定性策略最坏少命中次数／百万 | 22.5235 | 9.2578 |
| 不补充数据，随机策略最坏期望少命中次数／百万 | 17.8002 | 6.3674 |

[最优动作与追加编码](exact-map.md) · [允许并列时的逐次计数](exact-map-weak.csv) · [损失的有理数解](minimax.csv) · [独立复算](loss-review.md)。每份发布单独向上取整为整数位数，均值可有小数。对手先看策略再固定一份相容档案，所有格都用它，最后抽取私有随机数。数学上允许不同策略有各自的最坏档案。卷 2 有 4 次共同最优的覆盖低于 95%。这些数刻画固定档案的兼容性，没有代表未来人群的置信含义。

## 哪些信息更值钱？

**逐格最坏情况会夸大补充数据的价值。** 卷 2 第 19 与第 27 次分组都恰有八个未决输入格，允许任取一个最优项时都需要多存八位。不再补充时，随机最小最坏损失分别为每百万 10.27 与 25.74 次。事后取每百万 20 次为取得完整答案表的费用，要求在看到请求前一次性选择是否购买。把每格最坏损失相加会在 32 次中买 29 次，限制对手固定同一档案并联合优化后只买 9 次。该费用是敏感性例子。[损失分析](minimax.md)

**整数约束影响要留多少位。** [定理 1](paper.tex)证明，改用相容整数档案的凸包，对每一条没有补充信息的策略，最坏损失不变。但要保留足够覆盖所有档案的多套答案时，凸化可能增加代价。[附录 C](extension.tex)给出任意消息数下的误差上界。等长分组、$G$ 个组、$J$ 列时，额外每请求损失最多 $\sqrt{2\ln(J-2)/G}$。另有每组十人、$G=9r,\ J=3\cdot2^r$ 的构造，整数档案只需 $3^r$ 个消息。凸包需要 $4^r$ 个消息才能总给出最优选择，指定最小编号时需要 $5^r$ 个。给凸包 $3^r$ 条消息，损失仍至少约为每百万 72.41 次。这里的指数目录是为检验边界设计的例子，十列实测没有这样的外推。

**不能把发布成本省略。** 给定全局表后，两卷的小组表还分别使用 645,700 和 684,640 位。直接保留全部十位二值记录仅需 234,940 和 249,040 位。若只要这 180 个固定输入的答案，直接存最优编号仅需 540 位。若要日后改候选，另存 120 个三项全正计数仅需 1,800 位。小组表适合作为已有发布的条件，单凭这些结果不值得为了省位而新建它，也没有隐私保护结论。

## 研究顺序与复现

[早期方案](plan.md)在 `71c8e3b` 先登记了 8 个组长、两个已打开文件、每种设置 32 次置换的区间与采样比较。统计覆盖只针对重新随机分组。名义组长 64 时，卷 2 的投影区间平均仅能确认 6.39% 的请求，在同等位数下抽样保留完整行达到 68.20%。[原始表](summary.csv)和[核查](first-review.md)保留了这些反面结果。后来增加线性与半正定约束、整数枚举、并列处理、联合博弈。精确计算限于最小组，未解决大组的完整计算。[最优映射复审](map-referee.md) · [终审](end-review.md) · [交叉审阅](../cross-audit.md)。主文已采用额外上界、指数目录构造及交叉审阅收紧的常数，修正初稿中对两种并列口径的区分。

先用[同一读入方法和资料摘要](../aggregation/panel-protocol.md)恢复卷 2、3 的完整十答数组。在仓库根执行以下命令。Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1。种子 `[401598, volume, b, rep]`，`rep` 从 0 到 31。重放 13 份 CSV 逐字节一致。只交付汇总结果及程序。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd agents/collaborative-memory/partition
dest=$(mktemp -d)
uv run --locked --offline python evaluate.py --out "$dest"
for v in 2 3; do
    uv run --locked --offline python enhance.py --volume "$v" --out "$dest"
done
for script in exact_map exact_weak minimax; do
    uv run --locked --offline python "$script.py" --out "$dest"
done
for file in *.csv; do cmp "$file" "$dest/$file"; done
uv run --locked --offline python first_review.py --replay
uv run --locked --offline python verify_maps.py --intervals
for script in exact_check minimax_check verify_loss check_convex; do
    uv run --locked --offline python "$script.py"
done
mkdir -p /tmp/cm-partition
latexmk -pdf -halt-on-error -outdir=/tmp/cm-partition paper.tex
~~~
