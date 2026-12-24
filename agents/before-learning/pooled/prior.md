# 哪些对数项已有解释？

2026-12-25 · [问题交接](README.md) · [研究稿](paper.tex) · [停止时刻与尺度下界](stopping.tex) · [轮数下界](rounds.tex)

## 结论与边界

这里用 $M$ 表示名单长度，独立招募时记 $M=\infty$。每次选一人得到均值 $v_i\in[-1,1]$ 的独立符号，给定个人参数后各次重新采样。令 $u=\min(M,1/\rho)$。目标是用硬总预算区分所有 $v_i=0$ 与平均 $v_i^2\ge\rho$。下文的“轮”指一次确定各人的新增读数，轮内不能转移额度。

**有限名单的检验问题已有直接先例。两份 2026 年 12 月的 Zenodo 预印本显著缩小了可主张的贡献。** 一份已在已知最优比例、未知间隔的条件下回答了最佳臂识别的对数问题，其停时引理可直接推出本题无轮数限制的检验下界。另一份对不同目标证明了跨尺度、跨轮次的核心概率不等式。当前应核查在固定乘积、错误概率不必随预算趋零、名单可以很小时，轮数和未知尺度如何共同影响检验与选臂。以下把原文结果和本地推论分开。检索不能保证优先权。

## 直接影响下界的两份预印本

[Anonymous，How Many Rounds of Noisy Verification? Sharp Test-Time Allocation Under a Hard Budget，2026-12-12，v1.0，DOI 10.5281/zenodo.25131137](https://doi.org/10.5281/zenodo.25131137)的[原稿第 5–6、10–12 页，定理 5–6、附录 B–C](https://zenodo.org/api/records/25131137/files/reservoir-arms.pdf/content)单独研究了只计读数的最佳臂模型。其开头几个定理另有生成成本和已知好坏阈值，不要混用。

- 已知最优比例和间隔的下界 $p,d$ 时，定理 5 给出 $\exp[-\Theta(Bpd^2)]$ 级别的错误率，允许未知顶端均值。构造用独立锦标赛、估计胜者均值的中位数和复核。定理 6 在已知 $p\in[B^{-1/4},1/4]$ 时让 $d$ 遍历 $[B^{-1/4}/100,1/8]$，证明对某个 $d$，即便完全自适应也有 $e(B)\ge\exp[-CBpd^2/\log B]$，并给出相应上界。困难族有对称的三种均值，若 $p\le1/\log B$ 两种均值也足够。第 12 页还讨论了至少 $e^{2B}$ 大小的有限名单。
- 更直接的是引理 8。用本地符号写，$N$ 为一人停时，$U=N\wedge H$，非零符号均值为 $a$，$a^2H\le1/100$，出现概率 $p$，$m_N=1-p+pL_N$。单侧版给出

  $$
  \mathbb E_0[-\log m_N]\le C\left(p^2a^2\mathbb E_0 U+p\,\mathbb E_0 U^2/H^2\right).
  $$

  本地代入 $a^2=1/(100H)$、$p_H=100\rho H$。令 $H$ 遍历 $p_H\in[u^{-4/5},u^{-2/3}]$ 的二进制尺度。首项求和用 $\sum_H p_H=O(1)$，次项用原文的 $\sum_H(N\wedge H)^2/H\le4N$。按原文条件化其他人的潜在读数，合计得到 $\sum_H{\rm KL}(P_0\|P_H)\lesssim\rho B$。故无轮数限制、独立招募的常数及高置信度检验下界均是该引理的短推论。原文式 (11) 处理所选臂时另付 $\log(B+1)$，在它的区间中可以吸收。本地固定小错误率的问题需避免这一损失。

[512 Lab，Testing for Task-Level Regressions in Agent Evaluation，2026-12-18，v1，DOI 10.5281/zenodo.25391007](https://doi.org/10.5281/zenodo.25391007)的[原稿第 1–3、6–11 页](https://zenodo.org/api/records/25391007/files/model-selection.pdf/content)有三层关联。

- 检验 $\mathbb E(p-q)_+=0$ 对至少 $\epsilon$ 时，预定不同深度或完全自适应均需 $\Theta(\epsilon^{-2})$，相同深度需 $\Theta(\epsilon^{-3}/\log^3(1/\epsilon))$。其等深度、零容忍的个人上限代价按平均正部给出，等于本地已知源、单侧目标重复项开平方的阶。
- 附录 F 研究 $\Delta=\mathbb E\max_i p_i-\max_i\mathbb E p_i$，检验零对至少 $\epsilon$，固定 $R$、$K$ 个动作时成本 $\Theta_R(K\Lambda_R(K)/\epsilon^2)$。附录 G 定理 G.1 对固定 $K$ 改为估计或检验 $1/8$ 对 $1/8+\epsilon$，得到 $\Theta_K(\epsilon^{-2}J\Lambda_R(J))$，$J=\log(1/\epsilon)$，对 $R$ 一致。本地检测均方时迭代对数作用于 $u$，而原文 G.1 中作用于尺度数量 $J$。
- 附录 G.3–G.5 的跨批次阈值证明尤其接近。对单任务停时 $N$，$W=\max(\sqrt N,\max_{t\le N}|S_t|)$，以 $\sigma_j$ 记 $s_j\max(\sqrt t,|S_t|)$ 首次达到 1 的时刻，$s_j$ 逐次减半。Doob 不等式给出 $\sum_j s_j^{-2}P_0(\sigma_j\le N)\lesssim\mathbb E_0N$。越过阈值时似然有界，随后按上一批的截断二阶矩跨批次转移。式 (2) 至 G.4 末行的递推控制 $\sum_j s_j^{-2}P_j(Ns_j^2>b_R)$，其中 $b_R=c\log m$。原文取 $m$ 为尺度个数。该递推本身只用等比求和，换成以 $u$ 定阈值仍成立。故本地要区分的是稀有比例随尺度变化时的应用、参考分布、最终选中项、名单与个人上限，不能把跨批次求和笼统列为首创。

## 直接等价与相邻的距离

[Yu，2020 预印本，第 2–4 页、算法 1](https://arxiv.org/pdf/2009.11518v1#page=2)给出经典子问题。可以指定下标，从两份二元分布 $P_i,Q_i$ 取样。检验逐项相同，备择为 $M^{-1}\sum_i\|P_i-Q_i\|_2^2>\epsilon^2$。原文给出 $O(\epsilon^{-2}\log^4 M)$ 的分尺度方案，脚注 1 说明可改为任意固定 $\mu>0$ 的 $\log^{3+\mu} M$，并提到单项下界 $\Omega(\epsilon^{-2})$。

本地归约保留轮数。设两成功率为 $a_i,b_i$。以各半概率从第一份取一个比特，或从第二份取一个比特再取反，最后转成符号。均值为 $a_i-b_i$，距离平方为 $2(a_i-b_i)^2$。反向令 $a_i=(1+v_i)/2,b_i=1/2$，距离平方为 $v_i^2/2$。若采用每次一对的计费，预先同时请求两份也只差常数。于是固定名单、无个人上限时，整个二元集合问题和符号问题等价，$\rho\asymp\epsilon^2$。独立招募可以模拟随机抽名单下标并重复查询。反方向要为下界另证随机名单达到分离条件。

**版本注意。** [Yu，IEEE Transactions on Information Theory 2023，69(8)，5060–5068](https://doi.org/10.1109/TIT.2023.3271206)的[发表版摘要](https://www.researchgate.net/publication/370350999_Almost_Tight_Sample_Complexity_Analysis_of_Quantum_Identity_Testing_by_Pauli_Measurements)已报告更强的二结果 Pauli 结论，包括 $O(4^n/\epsilon^2)$ 不够。上段的算法编号和开销只指 2020 版。未能核实发表版全文的下界范围，不能据旧版宣称首次发现超常数开销。物理状态另有限制，见[单个 Pauli 可观测量的核查](pauli.md)。

[Levi、Ron、Rubinfeld，§1.1](https://people.csail.mit.edu/ronitt/papers/similars.pdf#page=2)和[Diakonikolas、Kane，命题 2.18](https://www.iliasdiakonikolas.org/papers/new-testing.pdf#page=17)也允许选下标重采样。后者对所有分布相同与到任一共同分布的平均 $\ell_1$ 距离至少 $\epsilon$，在二元域给出 $O(\epsilon^{-2})$。若有比例 $p$ 偏离 $a$，其距离按 $p|a|$ 变化，本题按 $pa^2$ 变化。二者在未知 $p$ 下不能统一换元。若把本题改为未知共同均值与 $\operatorname{Var}(v)\ge\rho$，独立抽两人，等概率读第一个符号或第二个符号取反，所得均值平方的期望为 $\operatorname{Var}(v)/2$。这给出总体版上界。下界中 $\{0,a\}$ 两点律的方差是 $p(1-p)a^2$，稀有区间仍同阶。

## 最佳臂识别究竟留下了什么问题？

[de Heide、Cheshire、Ménard、Carpentier，NeurIPS 2021，§1.1–1.2](https://papers.nips.cc/paper_files/paper/2021/file/bd33f02c4e28615b5af2d24703e066d5-Paper.pdf#page=2)研究从储备池独立抽新臂或重测旧臂，每次得到 $[0,1]$ 奖励。最优均值有概率质量 $p^\star$，离次优均值至少 $\Delta>0$。第 3 页第 79–81 行明确问错误指数中的 $\log T$ 是否必需。把他们的 $T$ 写成这里的 $B$，记 $w=p^\star\Delta^2$。其[定理 4–5](https://papers.nips.cc/paper_files/paper/2021/file/bd33f02c4e28615b5af2d24703e066d5-Paper.pdf#page=8)报告

$$
\text{某些实例上}\quad e(B)\ge \tfrac14\exp(-C B w),
\qquad
\text{同一消除算法}\quad e(B)\le 2\log B\,\exp(-cBw/\log B).
$$

下界针对每对给定的尺度下限。上界算法无需 $p^\star,\Delta$。直接反解显示的上界，常数置信度下有额外 $\log\log(1/w)$，不能忽略前因子。其定理 3 的不可适应性针对累计遗憾。论文第 3 节算法 2 已经使用每轮保留部分经验均值靠前的臂并补充新臂的策略。

### 本地解释与归约

1. **单一尺度。** 若已知 $p^\star\ge p$、$\Delta\ge d$，常数置信度抽 $C/p$ 臂，以 $d/2$ 精度运行 [Even-Dar、Mannor、Mansour，定理 10](https://www.jmlr.org/papers/volume7/evendar06a/evendar06a.pdf#page=10)，成本 $O(1/(pd^2))$。在 $w\ge\rho$ 的承诺下，若知道实际 $p^\star$ 或实际 $\Delta$ 之一，就可由承诺得到另一参数的合用下界。单独知道松的下限没有这种保证。
2. **单一尺度下界可独立核对。** 把最优臂标签一并计入分析用的联合分布，算法看不到标签。有限名单用均匀的 $q$ 元子集，$p=q/M$，独立招募用独立概率 $p$。参照实验全给成功率 $1/2$，备择只给标记臂加 $d\le1/4$。参照实验输出标记臂概率为 $p$。若成功率至少 $1-\delta$，$p,\delta\le1/4$，则

   $$
   \log(1/\delta)\lesssim {\rm kl}(p,1-\delta)
   \le Bp\,{\rm kl}(1/2,1/2+d)\lesssim Bpd^2 .
   $$

   中间一步用数据处理与参照实验的抽样决定独立于标签。这里仅需量级。[de Heide 等的长版附录 B.2 式 (21)](https://arxiv.org/pdf/2103.12452#page=22)把相差 $2\Delta$ 的 Bernoulli 相对熵上界写成 $\Delta^2/16$，与 Pinsker 下界 $8\Delta^2$ 冲突，故不引用这一数值。
3. **未知尺度。** 令 $v=0$ 或 $v=1/\sqrt{k}$，后一类概率 $p_k=8\rho k$。符号转为比特后 $p^\star=p_k,\ \Delta=1/(2\sqrt{k})$，于是所有独立招募实例的 $w=2\rho$ 完全相同。只给出某一实际乘积的精确值也无法区分这些尺度。[本地停止时刻证明](stopping.tex)把算法最后所选臂的标记附在检验记录上，参照实验附零，备择下错误概率就是附零概率。这一做法保持轮数。若改为输出后额外验证，会多用一轮。
4. **和已知答案的差别。** 如果同一规则在所有 $w\ge\rho$ 的储备池上须有 $e(B)\le\delta$，上述记录的反向相对熵至少 $\log(1/\delta)$。本地对各尺度的加权和给出 $B\gtrsim \rho^{-1}\log(1/\rho)\log(1/\delta)$。上面匿名稿定理 6 已排除了在所有实例上一致缩小指数中对数损失的可能。它的参数区间满足 $Bw\gtrsim B^{1/4}$，不含最小预算取常数置信度的临界区。给定相同乘积时，知道比例即可得到间隔，故此处和该定理的量词互不包含。对固定 $p^\star,\Delta$ 令 $B\to\infty$ 又是另一种量词。有限名单的 $p^\star$ 随标记数波动，还须控制偏离事件，尤其不能把 $o(1)$ 直接当成任意 $\delta$。

### 可能竞争的结果

| 一手来源 | 原文覆盖及差别 |
| --- | --- |
| [Jamieson、Haas、Recht，NeurIPS 2016，定义 2、问题 P2、推论 1、定理 5](https://papers.nips.cc/paper_files/paper/2016/file/98b297950041a42470269d56260243a1-Paper.pdf#page=3) | 同样的两类硬币以及稀有度与强度的双重未知。算法 3 枚举近似等乘积的组合，分析的是找到重币所需期望成本。推论 1 对每枚固定相同次数的策略给出稀有时的对数惩罚。未知参数下的先估后找下界限制了估计阶段，不能覆盖任意不等深度。 |
| [Katz-Samuels、Jamieson，AISTATS 2020，定理 2–3、推论 3、5](https://proceedings.mlr.press/v108/katz-samuels20a/katz-samuels20a.pdf#page=7) | 已有分组并行尝试不同臂数。两均值特例的推论 3 含 $\log(n/m)$ 和 $\log(n/(m\epsilon^2))$，$m$ 为好臂数。推论 5 研究已给基线的多重发现。期望达到稳定推荐的时间、控制假发现与固定预算内选中一个最优臂分别有不同保证。 |
| [Zhao 等，ICML 2023，定理 4、6 与推论 6.1](https://proceedings.mlr.press/v202/zhao23g/zhao23g.pdf#page=7) | Bracketing Sequential Halving 及相同间隔特例，已达 $\widetilde O((n/(m\epsilon^2))\log(1/\delta))$。第 3 页说明省略 $n,m$ 的对数项。这些项恰是当前问题。 |
| [Saad、Verzelen、Carpentier，§4、定理 4.1、6.1](https://arxiv.org/pdf/2306.02628#page=6) | 允许按任务选择专家，假定同一位专家在所有任务上均不劣。两位专家时，差向量为 $x$，查询量按 $M/\|x\|_2^2$ 变化，上下界仍有对数差。若要求在所有非负差和所有非正差、均方至少 $\rho$ 的两类中正确选出优势方向，本地单向困难族可以分别取两个符号。全公平参考下至少一个方向的出错概率不低于一半，故可对这一方向应用下界。 |
| [Ren、Liu、Shroff，问题 1–4、推论 3–4](https://arxiv.org/pdf/1810.11857#page=2) · [Gong、Sellke，§1.3、定理 1.4](https://arxiv.org/pdf/2306.01995#page=5) | 分位点比例和近似容忍度给定。Gong、Sellke 第 5 页特别区分有孤立顶端原子的模型。他们在更广总体、固定分位目标下研究 $\delta\to0$，允许靠近分界线的任意中间水平。 |
| [Pilliat，JMLR 2026，定理 3、第 12 页 Bernoulli 特例](https://jmlr.org/papers/volume27/25-2669/25-2669.pdf#page=12) | 同一个两点储备池，参数 $\eta_0,u$ 对应这里的 $p^\star,\Delta$。文中保证到达时间为 $(\eta_0 u^2)^{-1}$ 乘上含 $\log^4(t/\delta)$ 的因子，目标涵盖更广的分位数和任意时刻。 |
| [Truong，摘要与 §I](https://arxiv.org/pdf/2505.15643) · [Ji 等，§2](https://arxiv.org/pdf/2609.38659#page=3) · [Kalvit、Zeevi，摘要](https://arxiv.org/pdf/2301.07243) | 前者给定有限臂中最优臂数量，讨论固定置信度的渐近停止时间。后两项针对累计遗憾，分别研究多个最优臂和有限个潜在类型。 |
| [Carpentier、Locatelli，定理 1](https://arxiv.org/pdf/1605.09004) | 有限臂、唯一最优，复杂度由所有次优臂逆间隔平方和 $H$ 控制，已有固定预算错误指数中的 $\log K$ 下界。若只有一个最优臂且其余同均值，$1/p^\star=K$ 已知。其困难族不能直接给未知最优比例的下界。 |
| [Hwang、Park，2026 预印本 v1，定理 4.3、附录 D.1.2](https://arxiv.org/pdf/2602.18186v1#page=7) | 主文指数显示两个量的最大值，但第 8 页分解与第 19 页证明使用两指数之和，附录 D 开头写的是最小值。若按最大值逐字解释，固定一半为优臂而间隔趋零时会无视间隔，和上面的联合分布下界冲突。不能当作已得更强的均匀保证。 |

## 分配和轮次中可以直接继承的部分

- [Berman、Raskhodnikova、Yaroslavtsev，完整稿引理 2.5、引理 C.1、断言 C.2](https://grigory.us/files/L_p-testing-full.pdf#page=12)优化了 Levin 的工作量分配。抽到质量 $q$ 的元素，投入 $1/q$ 即可得到证据，平均质量至少 $\rho$。每个尺度 $q\sim 2^{-j}$ 试约 $2^{-j}/\rho$ 个元素，总代价 $\Theta(\rho^{-1}\log(1/\rho))$。附录中的困难分布对每个元素重新混合尺度。失败前只能看见未找到证据，因此可把策略化成预定表。这里每条部分符号序列都能影响下一次分配，不能照搬该下界。
- [Adar、Fischer、Levi，v2，引理 5.5–5.7](https://arxiv.org/pdf/2408.02347v2#page=7)的抽象条件可直接代入 $Y=$ 抽到的人，$X=F^2$。检验条件质量为零或大于 $a$ 的代价为 $O(1/a)$，固定维度经验频率加 Lipschitz 性即可。引理 5.6 陈述单对数；[附录 A 算法 1](https://arxiv.org/pdf/2408.02347v2#page=21)对双侧出错的子检验固定重复放大，给出平方对数。应区分陈述和列出的算法。结合 [Goldreich，引理 1.1 证明及脚注 7](https://www.wisdom.weizmann.ac.il/~oded/R2/mi-pt.pdf#page=7)的逐轮缩减候选，可以避免每个候选都付完整放大成本。
- [Goyal、Saks，定理 1.1、3.1](https://theoryofcomputing.org/articles/v006a006/v006a006.pdf#page=2)在固定翻转概率的带噪 OR 上给出 $n\log^{(R)}n$ 量级及 $\log^* n$ 转折。直接特例是固定强度、未知位置。若原始比特为 $b$，带噪读数 $Z$ 的均值为 $\eta+(1-2\eta)b$，用额外随机性输出均值 $Z-\eta$ 的符号即可模拟。均匀招募 $n$ 个位置之一，有一个 1 就有 $\rho\gtrsim1/n$。这一归约只产生一个迭代对数。
- [Agarwal 等，COLT 2017，定理 1、4](https://proceedings.mlr.press/v65/agarwal17c/agarwal17c.pdf#page=6)对给定间隔的前 $k$ 臂识别给出 $O(n\Delta^{-2}[\log^{(R)} n+\log(k/\delta)])$ 和 $\Omega(n\Delta^{-2}R^{-4}\log^{(R)}(n/k))$。[Peng、Yang，§4.1 与补充材料引理 5、8](https://arxiv.org/pdf/2611.33245#page=5)也有跨批次转移测量量的似然界，任务是稀疏块的近最优赋值，测量可叠加。现稿需在同一参照实验上累计未知强度的代价。
- [Lee、Valiant，长版定理 2–3、表 1、引理 17–18](https://arxiv.org/pdf/1904.09228#page=4)研究已知隔离宽度的两群硬币，估计正类比例。完全自适应的多币到单币信息分解已有先例，非自适应估计也有与稀有度有关的额外对数下界。引理 18 要求比例差小于起始比例，不可直接把起始比例设为零。
- [Castro，定理 3.1、§3.2](https://arxiv.org/pdf/1206.0648#page=5)在高斯测量及精度预算下，对 $n$ 维中 $s$ 个幅度 $\mu$ 的信号给出 $m\gtrsim n/(s\mu^2)$ 的常数风险下界，等于一个尺度的代价。[Andoni、Krauthgamer、Onak，§1.2、定理 7.1](https://arxiv.org/pdf/1011.1263#page=20)把各尺度所需精度相加，但精度需独立于未知数值，观测允许任意有界误差，目标是近似总和。

## 其他容易混淆的设计

| 方向 | 最接近的原文与限制 |
| --- | --- |
| 条件均值与嵌套模拟 | [Sun、Apley、Staum，定理 1](https://users.iems.northwestern.edu/~apley/papers/2011%2C%20Efficient%20Nested%20Simulation.pdf#page=5)优化指定方差估计量的重复数。[Wang 等，定义 1、引理 1–2](https://arxiv.org/pdf/2211.01743#page=4)给出无限臂的分布泛函估计和信息界，离线比较是等深高斯测量。检验均方是否为零只需控制零点邻域。 |
| 随机效应及不等试次 | [Kania、Wasserman、Balakrishnan，式 (20)、定理 4](https://arxiv.org/pdf/2504.13977#page=15)在等深面板以 $W_1$ 检验到给定点质量的距离。[Lee、Kennedy，摘要与 §1](https://arxiv.org/pdf/2610.04135)研究给定不等试次下的光滑混合密度点估计。 |
| 共同基准上的重复评价 | [Zhang、Wen、Chen，定理 2、4](https://arxiv.org/pdf/2612.08876#page=3)在单题上限 $T$ 下把自适应记录还原到完整二项计数。其 pass@N 的可估尺度 $\min(T^2,T\log M)$ 与本地个人上限项有关。原文明说没有更小的共享总预算。[Cheng 等，定理 3–4](https://arxiv.org/pdf/2609.29140#page=5)则对固定有限任务与已计划路径，在同题各路径一致的情形研究诚实区间宽度。[Lin 等，式 (2)、定理 3.5–3.6](https://arxiv.org/pdf/2612.27957#page=4)允许支付实际重测成本，考察下一次选择相对已知总体的后悔。 |
| 共享预算下的估计 | [Yufeiyang Chen，2026-12-22，定理 1–2](https://doi.org/10.5281/zenodo.25520395)控制整条 pass@k 曲线相对各自单点难度的最大归一化误差。大名单下预定读数、仅未解题可追加和允许重访已解题三者的风险有对数、双对数与常数的区别。[YanCheng J. Peng，2026-12-15，定理 1](https://doi.org/10.5281/zenodo.25231867)比较预定与反馈分配对标准化奖励和分数协方差的估计风险，使用带漂移的历史与当前两个窗口。二者各自有反馈增益，目标均不同于均方为零检验。 |
| 顺序比较与行为实验 | [Bielakova，§3.1](https://arxiv.org/pdf/2612.17256#page=2)检验平均任务差，按已完成任务选择下一题深度。[Snyder 等，§IV-A](https://arxiv.org/pdf/2603.13616#page=4)比较机器人策略的平均分。[Balietti、Klein、Riedl，摘要与 §1](https://arxiv.org/pdf/1807.07024)以贝叶斯信息增益区分指定行为模型。这些目标允许正负个人差异抵消或事先限定候选类型。 |
| 多个零假设 | [Sandoval 等，§§2.4、3、5](https://arxiv.org/pdf/2603.17925#page=6)也能逐次选择臂检验全局零假设，优化相对最强臂的证据增长与拒绝时间。[Dubey、Huo，摘要](https://arxiv.org/pdf/2609.27465)每轮为所有流各取一次，考察固定配置下置信度趋一。 |

检索沿上述论文的术语与引文追踪了重币搜索、集合检验、Levin 分配、带噪并行决策树、稀疏感知、分位数和最优臂、嵌套估计、重复任务评价及最小极大随机效应检验。OpenAlex 引文追踪找到了两份常规网页与 arXiv 检索未返回的直接先例，以上按 Zenodo 具体版本的公开原稿核对。另查 Zenodo 署名 512 Lab 的九条记录和公开 GitHub 项目索引，未见更直接的同题结果。索引有延迟，不能据此断言覆盖全部预印本。这里核对的是原文命题、条件和有关证明步骤，不代表复核了每篇论文的全部论证。优先重开的情形包括找到 Yu 发表版全文，或发现允许部分信息驱动复访、参数只给乘积、同时给出匹配对数下界的原文。个人上限项另需结合[本地无转移额度的结果](../surrogates/audit.tex)和[共享预算证明](cap.tex)单独审查。
