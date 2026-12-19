# 两个尾计数手稿的交付复核

2026-12-19 · [手稿](tails.tex) · 独立 AI 代理终审

**建议送学习理论或统计推断方向外审。** 未发现会推翻主要定理或需要重跑实验的问题。最强的证据来自两个互补的结果。预先固定阶数后，即使所有经验矩精确存储、后续计算完全开放，它们也会漏掉两个尾计数能识别的方向。只给原来的两个总数时，若要求区间在任意混合下覆盖总体均值且误差趋零，那么在每个符合条件的来源上，区间都将以趋于一的概率包含交互强度两端点之间的任意固定闭子区间，子区间须与两端点保持正距离。新增中心化方案和标记方案都改变了可观察量。推荐应用的实测依据限于一次开发检验，尚无改善条件推荐的证据。

我按 [上一轮外审前意见](tails-final-review.md) 和 [格点复审](lattice-review.md) 重新核对了主证明的依赖。固定有限平移得到的内点余量允许逐个 $n$ 精确匹配到 $2m$ 阶。匹配消掉近频展开的二次项差异，均匀立方体成分和次概率截断控制远频积分，恢复丢弃质量只需一次总质量界。两步分别处理 $B$ 极大和 $B$ 增长极慢的风险。有限四类型例子只匹配到二阶，不承担任意阶下界。以下记录增订部分和最易被误读的限定。

## 非零中心的扩展

[式 (6)](tail-center.tex) 成立。令 $a$ 为固定顺序中首个市场的平均，$\pi(a)$ 为独立新市场过阈的条件概率。给定 $a$ 后，剩余计数的试验次数为 $B-1$。总体均值仍以全部 $B$ 个市场估计，使用无条件 Hoeffding 界。分别给出 $\delta/2$ 误差后取并集，允许两项统计量共用样本。

给定 $p$ 且 $V_p\ge v>0$，有 $\mathbb E_p|W-m_p|^3\le 2V_p$。逐端点使用 Berry–Esseen，区间概率的误差至多 $4/\sqrt{nv}$，其中取常数一已足够。[Shevtsova 的原文](https://arxiv.org/abs/1111.6554) 正态密度对称且从中心向外递减，所以长度固定的未过阈区间居中时质量最大。对开区间取分布函数左极限即可处理格点等号。因而

$$
\Pr_\Pi(V_p\ge v)Q(v)\le\pi(a),\qquad
\mathbb E_\Pi V_p\le v+(1-v)\Pr_\Pi(V_p\ge v).
$$

所有 $v$ 共用同一个事件 $\pi(a)\le\hat u$，取下确界不会引入额外的多重检验。独立新市场满足

$$
\operatorname{Var}_\Pi m_p
\le\mathbb E_\Pi(m_p-a)^2
\le\mathbb E[(\bar W-a)^2\mid a]
\le w^2/n+4\pi(a).
$$

加上总体均值平方的上界后得到式 (6)。对两个方向各用 $\delta$，联合错误概率至多 $2\delta$。若两上界为 $U_-,U_+$，可取 $[1-2U_-,2U_+-1]$，相交为空时回退到全区间。

收缩性需要沿用 [支持端点定理](tail-power.tex) 的慢增 $w$。沿收敛子列取 $V_0=R_0-m_0^2<1$，固定 $V_0<v\le1$。首个市场满足 $\sqrt n|a-m_n|=O_{\mathbb P}(1)$。将它限制在任意高概率的固定有界集内，条件均值偏移至多为常数，且方差最终至多 $(V_0+v)/2$。Bernstein 上界的指数系数严格大于 $1/(2v)$，故 $\pi(a)/Q(v)\to0$ 依概率成立。$Q(v)$ 也压过 $\sqrt{\log B/B}$ 和 $n^{-1/2}$。因此极限上界至多 $m_0^2+v$，令 $v$ 降至 $V_0$ 即可，包括 $V_0=0$。$V_0=1$ 时直接用截断。另一方向由误覆盖概率趋零保证。

**有限样本的限制可以定量说明。** 对 $n\le811$，因 $w\ge1.6$ 且 $v\le1$，有

$$
2\overline\Phi(w/\sqrt v)\le 2\phi(1.6)/1.6
<0.13866<4/\sqrt{811}\le4/\sqrt{nv},
$$

其中 $\phi$ 为标准正态密度。首个不等式由对尾积分的被积函数乘上 $x/1.6\ge1$ 得到。故这些规模上所有 $Q(v)$ 都为零。文中有限例子和开发实验使用原计数，不能把那些成功率移给中心化方案。

## 标记与重新选择阈值

[标记证明](tail-flag.tex) 与 [独立复算](flag-review.md) 一致。混合律固定后，同一市场内两个方向使用不相交的活跃位置。给定市场律和位置集，各非空和非零的概率至少为 $1/2$。中间情形下联合概率至少 $1/4$。对潜在事件总数使用无条件二项覆盖，随后仅在标记为零时使用计数，逻辑成立。对原两个计数的有限检验上界使用同边际、不同联合率的反号来源。复算的总变差上界小于 $0.001322$。位数按固定保留状态计算，标记加入后与原计数紧打包都需 21 位。

**$k=1$ 的失败概率小于 $1.41\times10^{-40}$ 只适用于零价直接检验。** 取文中 $n=32,B=1024,\lambda=3/4$，记 $q=1-\binom{32}{16}2^{-32}$。可见计数 $(C_-,C_+)=(192,628)$ 的真源概率由三项分布给出，约 $8.16756567\times10^{-10}$。临界值 408 下直接判正。另一方面，

$$
\Pr\{\mathrm{Bin}(1024,q/4)\le192\}\simeq0.016522,\qquad
\Pr\{\mathrm{Bin}(1024,3q/4)\le628\}\simeq0.018709.
$$

两者均小于 $0.025$，故区间下端超过 $1/2$，上端低于 $1/2$，重置后不能判号。单这个事件的概率就超过稿中直接检验的失败上界。此限定与 $k=10$ 的单价检验和区间区别相同。保留原始大阈值计数的前提也重要，设计时允许改用非零计数就会改变结论。

## 并集上的一致性

[反向定理和推论](tail-reverse.tex) 成立。反向下界在每对 $(n,B)$ 取最坏混合，$\xi=(1-2\eta)g(b)/g(a)$ 可以随阈值变化。两组混合的绝对交互强度同律，奇部 $g$ 同均值，故每市场两位的四格概率完全一致。令 $\eta\downarrow0$、$b<a$ 接近一是在固定它们得到极限下界之后。在 $\mu(p)=0$ 的类里，二次项 $Y_1Y_4/n$ 条件无偏，二阶矩至多 $3-2/n$。证书改判引入的最坏额外遗憾至多 $\alpha_B$。

共同正方向类有 $r_-\le(1-t)/2$ 和 $\sqrt n|m_-|\le R/\sqrt2$。取 $(1-t)/2<v<1/2$，上尾概率及二项上限误差与 $L(n/2)$ 的比值均一致趋零，使用下凸包在 $u=1/2$ 的下界即可。对立方向同理。无需假定各市场有统一的支持端点质量。判号失败时遗憾至多一，故并集的最坏期望遗憾趋于零。

**一致性须指期望遗憾。** 在第二类取平衡端点混合 $\lambda=(1\pm B^{-2})/2$。即使交出每个市场的端点标签，两实验的总变差也至多 $B\cdot B^{-2}=1/B$，按市场耦合即可。两边方向相反，最坏误判率无法一致趋零，但选错只损失 $B^{-2}$。与伴随稿的联系也成立，取 $p_{\pm t}$ 和正定余量 $cI\mp tP$ 即满足 [共用精确表律的条件](matrix.tex)，可与 [方差预算自适应规则](adaptive.tex) 结合。

## 评级文件支持的判断

对照 [冻结设计](tail-development.md)、[实现](tail_development.py) 和 [开发复核](development-review.md)，我从 [逐分组汇总](development-repeats.csv) 重算了 [78 行均值](development.csv)。5 种区间方法、2 种错误分配、6 种规模和 16 次分组共 960 行，条件行动更改数、条件命中增量和冲突数逐行均为零。[表 2](tail-panel.tex) 的阈值、认证数与获认证请求占比均符合显示精度。$n=2$ 时改进包络在全族保护下平均认证 46.75 项全局决策，覆盖 46.9341% 的条件请求。固定三元组分配给出 73.5 项和 55.2369%。后者汇总了逐个外定的检验，没有全族保证。

这些汇总复用同一学习和评价文件，分区只改变分组。固定文件下对随机分区取期望的无偏恒等式成立。标称覆盖的解释依赖独立同分布市场，不能用于声称每次分区都是新的独立验证，亦不覆盖挑选最优方法与规模。文中已把三种事后点估计列为探索，说明直接保留三阶计数的代价，并将有理外包与精确回退限定于合成算例。未读取个人记录，未复跑原始评级分析。事后点估计结果按 [独立复算记录](development-review.md) 交叉核对。

## 复核记录

复读修订稿时，摘要已注明最坏遗憾，推论明确逐个 $(n,B)$ 取上确界，标记小节已把 $k=1$ 的有限数字与直接检验绑定，中心化小节已补充 $n\le811$ 的限制。摘要已按 [定理 5](tail-optimal.tex) 写明覆盖任意固定内闭子区间，避免把结论加强为一次覆盖整个开区间。

基线 `b3d98f6`，首读 22 页 PDF 的 SHA-256 前十二位为 `7cc98937ea13`。首读源码依次为 `tails.tex 7210bf603413`、`tail-center.tex 0f2e8fa9e87d`、`tail-flag.tex 69d3d7b58c94`、`tail-reverse.tex 3ab26e84f6a9`、`tail-panel.tex d772530314f6`。本次另核对的两张汇总表为 `development-repeats.csv bfa693371626`、`development.csv f86b1723d5c3`。采用原设计中的学习量 16,384、评价量 8,569，学习与评价划分种子 20261201，分组种子为 `[981315,n,rep]`，$0\le\mathrm{rep}<16$。

在本目录使用根项目 CPython 3.12.16，各检查串行。前三个程序只用合成数据，重放了 11,968 个条件格点、全部 21 位码字、360 个双总数分布、四格行动的成功下界 $0.99430245$ 和格点差分检查。补充程序只读两张汇总表，以有理数验证上文的区间反例。

~~~bash
for check in check_flag.py check_instance.py check_lattice_review.py
do
    uv run --locked --offline --no-sync --no-cache python -B "$check"
done
uv run --locked --offline --no-sync --no-cache python -B - <<'PY'
import csv
from fractions import Fraction as Q
from math import comb
from statistics import mean
from tail import classify, interaction_interval

B,m,p = 1024,192,628
q = 1-Q(comb(32,16),2**32)
def cdf(j,r):
    a,b = r.numerator,r.denominator-r.numerator
    return Q(sum(comb(B,i)*a**i*b**(B-i) for i in range(j+1)),r.denominator**B)

cell = comb(B,m)*comb(B-m,p)*(q/4)**m*(3*q/4)**p*(1-q)**(B-m-p)
assert max(cdf(m,q/4),cdf(p,3*q/4)) < Q(1,40) and cell > Q('8e-10')
assert classify(m,p,B,32,1)==1 and interaction_interval(m,p,B,32,1)==(-1,1)
print(float(cell),float(cdf(m,q/4)),float(cdf(p,3*q/4)))

with open("development-repeats.csv") as f:
    rows = list(csv.DictReader(f))
with open("development.csv") as f:
    groups = list(csv.DictReader(f))
assert (len(rows),len(groups))==(1248,78)
for group in groups:
    data = [r for r in rows if all(r[k]==group[k] for k in ("n","method","regime"))]
    assert sorted(int(r["rep"]) for r in data)==list(range(16))
    for k,v in group.items():
        if k not in ("method","regime") and v:
            assert abs(float(v)-mean(float(r[k]) for r in data)) < 1e-8
intervals = [r for r in rows if r["regime"]!="point"]
assert len(intervals)==960
assert all(float(r[k])==0 for r in intervals
           for k in ("changed_cells","conditional_gain_1k","conflicts"))
assert all(float(r["decided"])==0 for r in intervals if r["method"] in ("pooled","tail"))
PY
~~~
