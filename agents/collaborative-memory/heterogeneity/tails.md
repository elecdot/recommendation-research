# 已经只剩两两表，再汇总时还要记住什么？

2026-12-19 · [英文论文](tails.pdf) · [源文件](tails.tex) · [异质市场主研究](README.md) · [可执行演示](tail_demo.py)

**有时候，保留两个次数就能查明方向，保留预先指定阶数的整套矩却不行。另一些时候，恰好反过来。** 我们给出同一类任务上的正反构造。在共享方向、零改选费、市场数与市场内人数都增长时，一条合并规则能在两类人群的并集上使最坏期望遗憾趋零。还可以算出只给这两个次数时，任何可靠方法至少要保留多宽的不确定区间。

## 推荐问题与时间顺序

一名新用户已给出两个二元回答 $X,Y$，尚未给出目标回答 $Z$。每个符号取 $-1,+1$。默认用 $-XY$ 预测，可按每次请求的命中成本 $c$ 改用 $XY$。两者在同一行的命中差正好是 $XYZ$。每个市场有自己的完整行分布 $p$。假定 $B$ 个市场独立来自同一混合分布，给定各市场的分布，各自 $n$ 位用户独立同分布。新用户来自另一个独立市场。问题使用完整偏好，这里的收益不代表改变展示的因果效应。

旧档案已经没有原始行。每张市场表只给 $X,Y,Z,YZ,XZ,XY$ 的六个整数和。向未来再压缩这些表时，分别累计有多少市场满足

$$
 \left|\frac{\sum X-\sum YZ}{2}\right|\ge k,\qquad
 \left|\frac{\sum X+\sum YZ}{2}\right|\ge k.
$$

$k$ 是查看结果前按规模确定的整数。若第一种事件极少发生，通常意味着 $X$ 和 $YZ$ 不同的行不会太多。关键困难是市场内的正负错配可以抵消，市场间又可相互混淆。[有限检验](tail-power.tex)把正负错配平衡看作最难检出的情况，取离散概率曲线的下凸包，再将两个二项上限反演为跨市场平均命中差 $T=\mathbb E XYZ$ 的区间。这个区间在允许任意市场混合时仍控制误判概率。

## 能学到和不能学到的量

1. **两个计数的精度有明确边界。** 若两种差值对应的行均值在每个市场均为 $O(1/\sqrt n)$，市场交互 $\theta=p(XYZ)$ 的支持两端为 $a,b$，端点的每个固定邻域都有统一正概率下界，使用论文指定的慢增门槛和逐渐降低的错误水平，区间趋于 $[a,b]$。当 $a>0$ 或 $b<0$ 时可以确认方向。若 $a<b$，只看这两个总数且要求在所有混合上覆盖错误趋零，每个固定的内部闭区间都必须以趋一的概率被覆盖。[对应下界](tail-optimal.tex)没有要求同一份区间同时包含整个开区间。不知道非零中心时可换用[有临时参照的版本](tail-center.tex)，但它在本文中等规模算例上的界是平凡的。
2. **任何固定阶数都可能漏信息。** 每次先指定一个有限 $m$，保留六项表和所有不超过 $m$ 阶的乘积在各市场上的总和。我们能构造两族人群，所有市场的交互分别固定为 $+t$ 或 $-t$，完整经验矩向量的两种分布在总变差下趋同。即使保留所有整数位、允许任意后续计算，强制二选一的最小最坏错率也趋近一半。两个阈值计数能在同样的人群上可靠认证方向。这对市场数和人数任意共同增长成立。构造可以依赖 $m,n$，不能宣称同一对人群骗过一切阶数。[精确匹配](tail.tex) · [整数网格证明](moment-lattice.tex)
3. **反向例子同样重要。** 在每个市场六个报告量的总体均值都恰为零的模型中，两个计数甚至逐市场的两项越阈指示都可能完全同律，却需要相反推荐。此时二阶交叉积已可一致估计平均效用。在这个共享方向且改选免费的实验中，把二阶规则作为默认，仅在尾部检验能认证时改判，就能在该类与可见均值局部变化、交互方向一致且离零有余量的另一类人群的并集上，使市场数和人数共同增长时的最坏期望遗憾趋零。这没有保证在接近无差异时也一致认出符号。[双向分离与合用](tail-reverse.tex)
4. **一条很小的额外记录可能改变能否判断。** 在特定合成人群，每个市场以 3 比 1 的概率选取正、负奇偶方向。市场内每个人在满足 $XYZ$ 等于该方向的四种回答中均匀抽取。取 $n=32,B=1\,024,k=10$。要求在任何平均收益非正的混合上错误确认正号的概率不超过 5%。只依赖上述两个固定总数的任何规则，在这个有利来源上确认正号的概率都低于 5.2%。再记录是否曾经有**同一个市场两项原始差值都非零**，零价直接检验正确确认的概率超过 99.492%。此处用两个直接检验，双重触发时未决。区间交叉时先退回完整区间再判号是另一种规则。新旧状态紧密打包都只需 21 位。若可事前改用 $k=1$，这个来源上不用额外标志就能做得更好。原计数的缺失信息有价值，并不意味着任意存储设计都得多花一位。[证明](tail-flag.tex) · [程序](flag.py) · [独立核验](flag-review.md)

## 具体代价与失败

**有价格的事前判断。** 若再保留六项总计数，就能同时给新人的四种输入下的收益区间。价格低于下端就切换，高于上端就保留，其他情形不替用户宣称证据充分。只在同一固定决策上计算，无须在新顾客中先试错。

[四市场类型的合成例](tail-finite.tex)里，正负两套人群的表均值、协方差和每列各自的分布完全相同。每市场 811 人、512 个市场，仅用两个次数，正确认证全局方向的概率超过 99.20%。换成每市场 101 人和较弱信号，1,024 个市场时也不到百万分之一。两个例子同时改变了信号与规模。它们只匹配前两阶，不能替代任意阶的证明。[完整表](tail.csv)

在 811 人、4,096 个市场的强信号例中，四格真实收益同号。用 5% 总错误水平和每次改选成本 0.05，四格均判对的概率下界为 99.4302%。[有理数计算](context-tail.json) · [复核](instance-review.md)。六个总数加两个计数用 158 位。若能在最初见到逐行回答时就确定用途，六个总数再加一个直接乘积计数只需 154 位。算法适用于已经收不到用户行的环节。

**没有证实排序收益。** [预定开发检查](tail-development.md)用已打开的 Jester 卷 1，16,384 人学习，另 8,569 人计分，120 个三题组合。共 96 次随机分组，另算每项分别保护和所有组合同时保护。五种区间方法的 960 行结果中，没有一次改变两两最大熵模型在具体输入下的答案。按所有组合同时保护，原两个计数没有确认任何整体方向。用相同计数和更紧的概率界，两人一组能平均确认 46.75 个整体方向。此时完整组表已能恢复无序的两行。

直接保存三项计数在这份文件上比最大熵模型每千次多命中 0.539 次。按同一输入事后挑整份评估档案的最优答案也只能增加 0.971 次。审阅中追加的分组中点估计在八人组增加 0.476 次，在六十四人组减少 0.643 次。这些结果没有新留出样本或真实市场转移含义。[全部汇总](development.csv) · [逐次结果](development-repeats.csv) · [独立重算](development-review.md)

## 运行

以仓库根目录、根 `uv.lock` 和本版程序为准。合成示例不读真实用户，五组场景用固定种子 3229849 与场景序号，在给定市场行律下直接抽取多项直方图。旧表输入顺序在这里按列名读取，内部采用 $X,Y,Z,YZ,XZ,XY$，与[购买面板](../assurance/README.md)的列序不同。输入必须是完整行的符号和，不接受缺失或无法由同一组回答生成的表。样本规模和市场数量均需事前确定。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd agents/collaborative-memory/heterogeneity
uv run --locked --offline python tail_demo.py --example partial --price 1/20
uv run --locked --offline python tail_demo.py --example all > /tmp/cm-tail-demo.json
cmp tail-demo.json /tmp/cm-tail-demo.json
~~~

[输出](tail-demo.json)中 `net_gain_per_1000` 是扣费后每千次的预期净增量区间，`switch` 为改选，`stay` 为保留原规则，`unresolved` 为不确定。示例使用完整反演区间并向外取 12 位二进制精度。[四格概率命题](context_tail.py)用固定门槛 $1/4$，两种做法不同。演示用事后设计参数说明三种可能的处理，不能作盲测。自备资料用 `--reports file.csv --n 811 --markets 4096` 替换 `--example partial`，指定真实的固定规模和市场数。CSV 表头必须恰含 `X,Y,Z,XY,XZ,YZ`，列序可变，每行一个市场。文件不会上传。代码不检查市场抽样的独立性。

~~~bash
out=$(mktemp -d)
uv run --locked --offline python tail.py --out "$out/tail.csv"
uv run --locked --offline python tail_loss.py --out "$out/tail-loss.csv"
uv run --locked --offline python tail_plot.py --out "$out/tail-plot.csv"
uv run --locked --offline python context_tail.py --out "$out/context-tail.json"
uv run --locked --offline python flag.py --out "$out/flag.json"
for f in tail.csv tail-loss.csv tail-plot.csv context-tail.json flag.json; do cmp "$f" "$out/$f"; done
for name in check_tail_review check_instance check_lattice_review check_contexts check_flag; do
    uv run --locked --offline python -W error "$name.py"
done
latexmk -pdf -halt-on-error -outdir="$out" tails.tex
~~~

真实记录另依[既有方法](../aggregation/panel-protocol.md)恢复 Jester 卷 1，不涉及未启用的零售确认样本。

~~~bash
uv run --locked --offline python -W error tail_development.py --out "$out"
cmp development-repeats.csv "$out/development-repeats.csv"
cmp development.csv "$out/development.csv"
uv run --locked --offline python -W error check_development.py
~~~

## 审阅与归属

[先例核查](tails-prior.md)指出 Yu 等已用同样的比例偏差事件，Matias 与 Kotekal 已研究有界均值下的噪声识别，Hsieh 等有低阶对称多项式在加噪模型中的联合不可区分结果。本研究的可争取贡献是精确整数统计的双向分离、逐来源区间宽度与有限记录对判断的影响。固定阶数与允许随样本增加阶数是不同问题。

[尾检验复算](tail-review.md) · [格点复审](lattice-review.md) · [区间和反例复审](instance-review.md) · [外审前复核](tails-final-review.md) · [交付复审](closing-review.md)。修复了置信集合交叉时的回退，补充了极端有理水平、非零中心的平凡区间、不同门槛对照和数值精度说明。真实文件的区间反演使用浮点和数值余量，独立实现核对全部字段。核心有限合成算例用整数或有理数界验证。这些是独立 AI 复核，未经过外部同行评审。
