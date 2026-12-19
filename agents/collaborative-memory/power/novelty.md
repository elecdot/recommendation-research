# 已知样本均值后，再为将来的检验留多少信息？

2026-12-19 · 独立文献尽调 · 对照[实验和保证](setting.tex)、[固定标准差下限](regular.tex)、[稀少改动](rare.tex)及[单项精确常数](sharp.tex)

**建议把一项增益、两种价格保证的分离放在最前面。** 本次核到的原文中，尚未发现给出下列两条消息数界并解释二者差别的先例。这是对检索证据的判断，无法据此断言首创。

| 同一份净胜数，编码时不知道价格 | 草稿的最小附加消息数，省略常数因子 |
| --- | --- |
| 逐价控制误购，价格由外部固定 | $\min\{\log(1/s),\log(1/\varepsilon)\}/\sqrt{\varepsilon}$ |
| 每个状态的买入概率随价格不增，或同时保护所有 $c\ge\mu$ 的价格 | $\log(1/s)/\sqrt{\varepsilon}$ |

这里 $s$ 是标准差下界，$\varepsilon$ 是相对单侧正态局部功效的**绝对概率缺口**。表中是消息个数 $M$，比特数是 $\lceil\log_2 M\rceil$。两种保证都允许保留 $n$ 和样本净胜数，都要求每个零假设下的有限样本误购概率至多为 $\alpha$，功效在 $\mu-c=h\sigma/\sqrt n$ 处考察。比较受 $C_0/(s\sqrt n)\le\varepsilon\le\varepsilon_*$ 等条件限制。固定足够小的 $\varepsilon$，取 $s=n^{-1/4}$，一方只需常数比特，另一方需要 $\log_2\log n+O(1)$ 比特。若 $s$ 固定，两种要求的主阶相同。

**固定标准差下限时，更值得强调维数从何而来。** 平方损失量化给出 $M^{-2/r}$ 很常见。草稿要解释的是为什么只要求一批二元答案的功效，就迫使任意编码器在公开计数之外分辨 $r$ 个尺度。计算维数时，应看同一总体下可同时进入检验的增益，把它们的平方加入公开行特征线性空间，再取能增加的最大维数。若所有独立方向在同一内点同时可检验，就得到整个菜单的增量维数。这里的结论限于固定实验，抽样误差以下的最优精度仍是另一个问题。

## 直接影响贡献表述的先例

### 配对检验、置信界与检验功效

1. **净胜数与分歧数的不同作用早已明确。** Tango 的式 (17)–(21) 针对预设非劣界，式 (31) 在零界给出 $(b-c)/\sqrt{b+c}$，式 (37) 转列 Morikawa 与 Yanagawa 的 Wald 型统计量，其分母是 $\sqrt{b+c-(b-c)^2/n}$。令 $S=b-c$、$H=b+c$，这正是 $\sqrt{n\hat v}$。原文的非劣界符号和这里的正价格不同，但把价格移进分子本身没有新意。值得问的是保留 $S$ 后，$H$ 的多少精度对未来检验必要。[Tango，1998，式 (17)、(21)、(31)、(37)](https://www.eiti.uottawa.ca/~nat/Courses/csi5388/Tango.paired.pdf#page=7)

2. **未知方差、有限样本有效且渐近达到正态宽度可以并存。** Austern 与 Mackey 用方差置信区间把方差已知时的分位数界变为可计算界，并给出收敛到 $\sigma\Phi^{-1}(1-\alpha)$ 的单侧版本。该结论本身不收取存储费，也不给量化后功效缺口的匹配下界。草稿的难点在于同一批行既决定均值又决定随机阈值，还要对很小的正方差统一控制误差。[Efficient Concentration with Gaussian Approximation，§5，Lemma 7 与 Theorem 7](https://arxiv.org/pdf/2208.09922#page=12)

3. **已有工作直接把总比特预算和检验功效联系起来。** Li 等先量化回归响应，再取局部平均。Theorem 3 给出零假设下渐近正态性，Theorem 5 对超过指定分离速率的 Sobolev 备择给出高功效，式 (17) 讨论何时达到原有极小极大分离速率。该结果为特定压缩检验提供充分条件。固定若干标准误处保住给定功效常数、并对任意一次性编码给出必要位数，是更具体的目标。[Li、Liu、Xu、Shang，JMLR 2024，§§2.2、3.2–3.3](https://jmlr.org/papers/volume25/20-075/20-075.pdf#page=11)

4. **检测损失中的维数指数已有先例。** Gupta 与 Hero 的式 (20) 给 $k$ 维观测的高分辨率量化推导 $N^{2/k}\Delta L_N$ 的极限。这里 $N$ 是每个向量的胞元数，$\Delta L_N$ 是两简单假设间的 KL 判别信息损失，对应 Stein 错误指数。其小胞元假设与简单假设下的逐观测量化无法直接约束这里任意、甚至跨尺度复用标签的全样本编码器。[High Rate Vector Quantization for Detection，式 (20) 与附录 A.1](https://web.eecs.umich.edu/~hero/Preprints/gupta_ittransfinal01.pdf)

### 预算到底花在什么地方

5. **最接近的全样本后压缩与基线保护。** Wu、Wang 与 Deng 允许读完高斯样本后用 $K$ 个标签提交估计，并限制实际损失高于零动作的概率。Theorem 3.1 给出风险 $\asymp_\delta\min\{1,d/n+K^{-2/d}\}$，下界允许随机编码和解码。与草稿同样区分临时内存和最终标签，同样有安全要求。该实验协方差已知，输出是估计向量，损失是平方误差，没有免费公开均值、编码后指定的检验价格或局部功效要求。引用时应指明 terminal compression 部分，别只比较标题中的流式任务。[The Cost of Working Memory in Streaming Mean Estimation，2026 预印本，§2 式 (2.2)、Theorem 3.1](https://arxiv.org/pdf/2610.39540#page=4)

6. **“一半维数乘对数”也见于近似充分统计量。** Hayashi 与 Tan 的 blind code 和此处一样能看全样本。解码器要在样本空间上还原分布，按先验平均的变差距离或相对熵计损失。在对应正则性和误差范围内，码长按 $\log n$ 归一后的最小速率是 $d/2$。这里的 $r$ 扣除了已知方向，解码器只需答指定的检验，分母换成 $\log(1/\varepsilon)$ 必须另证。恢复完整实验所需的位数下界不能直接移给较弱任务。[Minimum Rates of Approximate Sufficient Statistics，Definitions 1–2、Theorem 1，式 (18)–(21)](https://arxiv.org/pdf/1612.02542#page=3)

7. **适应未知尺度的通信代价已有严格下界。** Cai 与 Wei 让各机器分别观察高斯变量，估计未知均值，同时适应 $\sigma\ge\sigma_0$。独立协议和交互协议所需的总通信量不同。Theorem 1 后的论证也对位置积分、在多个尺度比较可分性。这里单个编码器能看完整样本，接收方甚至已有样本均值。仍须说明在给定同一公开总和后，有多少互相冲突的价格决定需要区分。[Distributed Adaptive Gaussian Mean Estimation with Unknown Variance，作者稿 Theorem 1 后、Remark 4、Theorem 3](https://hongji-wei.github.io/Paper/Distributed-Gaussian-Mean-UnknownVar.pdf#page=9)

### 证明中宜在原处引文的步骤

8. **任意阈值答复的加权错判积分控制平方误差，有近乎逐步重合的证明。** Langford 与 Zadrozny 用一族成本敏感分类器估计条件概率。式 (2) 按阈值与真概率的距离给错误加权。固定答复中正类的总量，让错误挤到真阈值一侧并紧贴它，积分就等于估计误差平方的一半。线性变换阈值区间、允许分数答复即可认出草稿的重排步骤。需另证的是局部指数倾斜与似然比损失如何给出这个积分，以及公开整数总和为何仍给不同方差留下共同的概率质量。[Estimating Class Membership Probabilities using Classifier Learners，AISTATS 2005，§4，Theorem 2 的式 (2) 及后续证明](https://www.gatsby.ucl.ac.uk/aistats/fullpapers/216.pdf#page=4)

9. **无偏随机取整消去一阶项是既有数值分析方法。** Pagès 与 Wilbertz 在式 (9) 令 $\mathbb E[\widehat X\mid X]=X$，用 Taylor 展开把光滑函数的期望误差降到二阶。它解释了为何网格步长可以取 $\sqrt{\varepsilon}$。样本驱动的拒绝域本身不光滑，草稿仍须证明把随机阈值替换为独立舍入的总体阈值时，不因网格变细放大统计误差。[Intrinsic stationarity for vector quantization，Proposition 2 后、式 (9)](https://arxiv.org/pdf/1010.4642#page=6)

10. **同时保护下的单调化是经典逻辑相容化。** Romano、Shaikh 与 Wolf 的式 (5) 对包含当前零假设的所有零假设取拒绝域之并，Theorem 2.2 说明这样可保住族错误率且只会增加拒绝。作者归功于 Sonnemann 与 Finner。对 $H_c=\{\mu\le c\}$ 直接得到“只要某个 $c'\ge c$ 买入就在 $c$ 买入”。原文陈述针对有限族，连续价格需要草稿写明的可测性和一次固定随机数。该操作依赖原规则已有同时保护，逐价保护不能据此免费升级。[Consonance and the Closure Method in Multiple Testing，2011，§2 式 (5)、Theorem 2.2](https://home.uchicago.edu/amshaikh/webfiles/consonance.pdf#page=9)

### 稀少改动与标签复用

11. **逐查询与同时保证的存储差距已有强先例。** Andoni 等研究二次型草图。对图割查询，所有割同时近似需要 $\Omega(v/\eta^2)$ 比特，而每个固定割以常数概率近似可以做到 $\widetilde O(v/\eta)$，其中 $v$ 为顶点数、$\eta$ 为相对误差。其随机性在给定图后的草图和查询算法中。草稿要控制的是未知总体下的抽样错误，并在同一标量增益的有序价格族上给出差距，不能泛称首次分离逐项与同时保证。[On Sketching Quadratic Forms，Table 1、Theorem 3.1、§4.1](https://arxiv.org/pdf/1511.06099#page=4)

12. **对数网格的长度和均匀量化的常数要分开看。** 在 $[s,1]$ 上按相对精度 $\sqrt{\varepsilon}$ 存尺度，直接数格子就有 $\asymp\log(1/s)/\sqrt{\varepsilon}$ 个。对边长 $\Delta$ 的格子，减性抖动使误差均匀，方差为 $\Delta^2/12$，这是已有技术。[Ben Basat、Mitzenmacher、Vargaftik，§5，Theorem 5 后关于 subtractive dithering 的推导](https://arxiv.org/pdf/2010.02331#page=7) [精确常数](sharp.tex)中值得核查的部分是按检验水平校准后出现的曲率因子 $h z^2\varphi(z-h)/2$，以及为何相同的乘积常数也约束任意非单调答复。该结果固定 $s$，不能直接用来推断 $s$ 趋零的常数。

13. **随机舍入再发余数的编码器有直接先例。** Mayekar、Suresh 与 Tyagi 先将 $x$ 无偏地舍入到相邻格点，只传格号模 $k$，解码端选离边信息 $y$ 最近的同余格点。Lemma 3.1 以确定性的 $|x-y|$ 上界保证能正确解开。这里价格给出的 $U=\sqrt n(\bar Y-c)$ 可以非正或接近零，没有这种确定性距离保证。草稿靠零假设下短区间的小概率和备择下尾部控制来容忍歧义。[Wyner-Ziv Estimators，AISTATS 2021，§3.1，Algorithms 2–3、Lemma 3.1](https://proceedings.mlr.press/v130/mayekar21a/mayekar21a.pdf#page=5)

14. **统计估计中用样本消除区间余数的歧义也已有先例。** Wetterwald、Shayevitz 与 Wigger 的助手知道真参数 $\theta$，报所在区间序号模 $k$。估计器另有完整样本，从同余区间中找分布最贴近经验分布的中点。其 Theorems 1–2 控制极小极大均方误差。草稿的发送方只见样本，接收方只见摘要与后到的查询，允许多个远隔尺度都吻合标签且无需恢复真尺度。关键在于证明这种不确定性对两类决策的代价不同。[Estimation with Quantized Parameter Side-Information，2026 预印本，§§II–III，式 (7)–(15)](https://arxiv.org/pdf/2610.11960#page=2)

## 审稿时可能改变判断的三个问题

- **有没有把现成步骤包装成定理？** [固定下界证明](regular.tex)最容易遭遇“先估计方差，再做标准量化”的质疑。关键反问是，一个从未报告方差、还可以利用全部公开计数波动的解码器，为何也得付这笔钱？应展示共同内点附近如何固定所有公开均值、独立移动 $r$ 个方差，以及格点局部极限定理如何留下足够多的共同观测。单引量化率或充分统计量维数都答不了。
- **分离是否只靠极不实用的答复？** [稀少改动证明](rare.tex)中最有辨识力的一步是，尺度 $a<b$ 相距较远时，任意答复的冲突下界可衰减到 $a/b$ 量级，单调答复的冲突仍有常数下界。应将这个差别和允许复用标签的构造放在一起。仅在指定局部备择保功效，容许降价反而不买。若加强远处功效，宜明确新保证是统一的最低功效，还是跟踪每个信号强度对应的正态功效曲线，两者有区别。
- **公开信息和误购保护的范围是否被读者高估？** 这里计费的是旧档案之外的固定长度，适用于独立评估行上事先可计算的配对增益。单一增益的所有价格同时安全，仍不能推出看完档案后任挑增益的安全性。推荐场景可以说明为什么已经有均值、为什么未来会问价格。理论尚不能据此判定训练日志该删哪些，或线上追加模型是否值得购买。

检索覆盖公开网页和 arXiv 全文索引，沿近似充分统计量、固定长度检验压缩、未知方差通信、局部功效、配对比例差、逻辑相容检验、逐查询与同时草图、无偏量化和有边信息模编码追到正文。以上定位以链接版本为准。若找到仅凭公开样本和与附加消息就能对未来阈值保持局部功效、并允许任意解码规则的匹配下界，或同一有序假设族上已证明上述随尺度范围变化的分离，应重新评估主张。
