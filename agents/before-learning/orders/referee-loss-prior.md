# 训练目标本身能保留哪些区别？

2026-12-25（UTC+8） · 委托内独立先例审阅 · [分组决策](precision.tex) · [遗漏一项的精确界](../loss/omission.tex)

**裁决。** 单独把线性平方损失写成矩、或用解析函数的导数识别矩，已有直接先例，作为主创新偏弱。我会把贡献落在更强的反向问题上。允许看遍所有参数的完整拟合目标，精度和去掉对角线这两个训练约定各自还会给**另一项决策的价值和行动**留下多大歧义？如果在意的是这项决策，改一项询问能否消掉歧义？其中即使把目标函数算得完全精确，排除待预测物品也能造成严格正的最小最坏遗憾，是最能说明问题的一步。

## 与原始文献的距离

1. [Steck 的 EASE，式 (2)–(3) 和 §3.3](https://arxiv.org/pdf/1905.03375#page=3)明确用零对角平方目标，训练只需物品 Gram。作者还已指出另选损失可能改变排序表现。[Christakopoulou 与 Karypis 的 HOSLIM](https://doi.org/10.1007/978-3-319-06605-9_4)将物品集与单件的关系放进拟合。[Steck 与 Liang，RecSys 2021，§§3.1–3.2 及式 (3)](https://dawenl.github.io/publications/SteckL21-higher.pdf#page=2)把一对物品同时为正编码为一列，并强制含目标物品的输入权重为零。[实验采用的物品对](https://dawenl.github.io/publications/SteckL21-higher.pdf#page=6)由二阶共同次数筛选。固定这些物品对及正则化，二至四阶交集足以使训练目标逐参数相同，这是从公式直接推出的。反方向“可取回全部四阶”要有足够的可用特征和独立参数，不能套到任意筛选后的小子集。实际评分还会用具体用户的输入。
2. [Ferrando 与 Sheldon，命题 3.2、3.4 和 §5 末](https://openreview.net/attachment?id=gtCfDKm9ME&name=pdf#page=7)用两维边际来求线性回归所需统计量，及 logistic 似然的二阶近似，且提到用更高阶边际。[Huggins、Adams 与 Broderick 的 PASS-GLM，§3](https://arxiv.org/pdf/1709.09216#page=5)明确将有界区间上的 logistic 拟合转为低次单项式和，[附录 B](https://arxiv.org/pdf/1709.09216#page=11)给出解析性的指数逼近依据。[Zhou 等，ICML 2024 定理 3.1–3.2](https://arxiv.org/pdf/2402.04375#page=5)从低阶边际的误差控制线性分类的经验超额风险，包括 logistic。以上足以覆盖“匹配足够多的矩会使有界分数上的整套损失很接近”的方向。其上界本身并未求从近似损失反推另一决策时的最优误差。
3. [Fox、Kim、Ryan 与 Bajari，§5 定理 11](https://fox.web.rice.edu/Files/Fox%20Kim%20Ryan%20Bajari%20Random%20Coefficients%20Logit%20Identified%20JE.pdf#page=5)用线性指标混合函数在零处的各阶偏导数识别联合矩。其逐阶非零条件在零截距的偶函数上不成立。二元预测变量提供了额外手段，将奇数个不同变量的乘积重复其中一个变量即可用偶数阶混偏导。对固定目标 $j$ 只能使用其余变量，这一点恰好留下全体物品的奇偶项。应避免把这里的可识别性归结为 logistic 函数在原点所有阶导数都非零。
4. [Zhang 等，命题 2.6–2.7](https://arxiv.org/pdf/1711.02771#page=6)已经给出用一类可测函数近似另一类时的通用误差公式，费用是逼近误差及系数一范数乘观察误差。[Tian、Kong 与 Valiant，定理 3](https://arxiv.org/pdf/1709.02707#page=6)用带噪矩控制紧区间分布的 Wasserstein 距离。[Jin 等，COLT 2023 定理 1](https://proceedings.mlr.press/v195/jin23a/jin23a.pdf#page=4)甚至对图谱证明了所有幂矩都给出时仍可需要指数精度。对数精度障碍本身有充分先例。分布在 Wasserstein 距离下可分，并不自动给出同一个绝对离差目标的差距，更不自动给出相反的具名物品决策。
5. [Dexter、Drineas 与 Khanna，引理 2.1 的证明](https://arxiv.org/pdf/2412.02639#page=11)已经使用在放大后参数处读 logistic 损失、再除以放大倍数来近似 ReLU。它需要能在放大后的点调用近似器。直接取极限无法处理固定半径、绝对有界误差的观察器。[Dedecker 与 Michel，定理 2](https://arxiv.org/pdf/1302.6103#page=3)给出超光滑卷积噪声下的 Wasserstein 反演下界。其观测是独立加噪样本，本项目的完整函数统一误差须另外证明。

## 两个观察条件

固定物品 $j$，对所有不含 $j$ 且大小在 $1,\dots,s$ 的集合 $S$ 设 $z_S=\prod_{i\in S}X_i$。只考虑明确的完整二元表，对用户均匀求平均。若参数可在内点附近独立变化，已知正则项可先减去。平方拟合目标的二次项给出 $\mathbb E z_S z_T=\mathbb E z_{S\cup T}$。物品数 $M>2s$ 时，每个不超过 $2s$ 的集合外都找得到目标，能分配给 $S,T$，单点用 $S=T$。反向展开的交叉项最多涉及 $s+1\le2s$ 个物品。若整个任务只公布一个最优点、几个损失数、一次梯度、或者把逐物品误差先等权平均并给这个平均数固定精度，不能直接沿用逐物品完整函数的精度结论。

普通 Bernoulli logistic 损失按 $w,-w$ 平均消去目标线性项，留下 $\log(2\cosh((w^\top z)/2))$ 的期望。其每个正偶次幂的系数非零，例如用 $\tanh'=1-\tanh^2$ 归纳双曲正切的奇幂交错系数。单件输入已足以读出任一真子集的联合肯定次数。若 $s\le M-2$，目标乘特征只涉及真子集，故这些边际也反过来决定所有损失。若 $s=M-1$ 且保留该特征，目标线性项可能直接给出最后一个全交集。对 $M=2$ 的单件预测也需单独处理。若要报告有界精度下随精度趋零而一致消失的误差，必须说明何处给出缺失的最高阶信息，或保留[精确遗漏项](../loss/omission.tex)的影响。用户行大小多重集已能给出奇偶均值。

## 有限温度的核查建议

以下是审阅时的独立推导，说明新颖性判断应与哪条基准比较。设对每个平分 $y$ 能读完整对比 $Z=M^{-1}\sum_j y_j X_j$ 的

$$
 F(c)=\mathbb E\phi_T(Z-c),\qquad
 \phi_T(u)=T^{-1}\log(2\cosh(Tu)),\qquad |c|\le1 .
$$

统一绝对误差至多 $\delta\in(0,1/4]$。可再允许全部一范数至多一的实权重替代 $y/M$。这个接口允许平移且包括全部物品，尚未施加排除目标的约束。对任意正 $T$，令 $H=1+\max(0,\log(1/(T\delta)))$，$s_T=1/T$ 当 $T\ge1$，否则 $s_T=\log(e/T)$。在任意有限尺寸上取最坏情形，估值和物品遗憾的自然基准均为

$$
                    \min\{1,\ \delta+s_T/H\}.
$$

**上界。** 固定 $|c|\le1/2$，置 $\rho=\tanh T,\ W=\tanh(T(Z-c))/\rho,\ r=\rho^2/32$。对 $|a|\le1$ 写 $v=\operatorname{artanh}(ar/\rho)$，则 $|v|/T<1/2$。直接用加法公式得

$$
 T[F(c-v/T)-F(c)]-\log\cosh v=\mathbb E\log(1+ar W),
 \qquad
 \mathbb E|Z-c|=F(c)-(\log2)/T+T^{-1}\mathbb E\log(1+\rho |W|).
$$

左式的前 $n$ 次 Taylor 截断余项不超过 $2r^{n+1}$。在 $n+1$ 个 Chebyshev 根处读数，离散余弦正交使插值多项式的每个 Chebyshev 系数误差不超过 $4(T\delta+r^{n+1})$。换幂基时第 $i$ 个基多项式系数绝对和至多 $3^i$。故前 $l=\lfloor n/4\rfloor$ 个 $W$ 幂矩的误差至多 $C n3^n r^{-l}(T\delta+r^{n+1})$。右式的 $\rho^{-1}\log(1+\rho |w|)$ 在 $[-1,1]$ 上一致有界，其余弦展开系数在正次数 $k$ 一致为 $O(k^{-2})$，因代入 $w=\cos\theta$ 后导数的总变差有绝对上界。截断到 $l$ 后幂基系数绝对和至多 $C 3^l$，一致误差 $O(1/l)$。取 $n=\lfloor c_0 H/\log(1/r)\rfloor$，$c_0$ 为小绝对常数。因 $3^{5/4}r^{3/4}<1/2$，两次变基及读数误差合计 $O(1/n)$。总误差为 $O(\delta+\rho/(T n))$，统一覆盖 $c,y$，可取中位数和最优划分。$n<8$ 时直接用 $|\phi_T(u)-|u||\le (\log2)/T$ 或平凡界。注意误差放大因子是 $T\delta$，若观察的是未除以 $T$ 的原始损失，转为这里的精度时应先除以 $T$。

**反向。** $\phi_T(\cos\theta-c)$ 对 $\theta$ 的 Fourier 系数，正次数 $k$ 时一致不超过 $C(1+T^{-1})k^{-2}\exp(-k\operatorname{arsinh}(1/(2T)))$。沿复方向平移上述宽度，再分部积分两次。平移后 $w=T(\cos\theta-c)$ 的虚部绝对值至多 $1/2$，$\tanh w$ 有界，$|\operatorname{sech}^2w|\lesssim\operatorname{sech}^2(\Re w)$。令 $a=\operatorname{arsinh}(1/(2T))$，二阶导数中含 $T$ 的项在平移线上以 $T(\sin^2 x+\sinh^2 a)\operatorname{sech}^2(T(\cosh a\cos x-c))$ 的常数倍控制。第一部分用 $\cos x$ 换元，第二部分直接积分，总量为 $O(1+1/T)$。于是取 $d=\lceil C_0 H/s_T\rceil$，余项不超过 $\delta/2$。若 $T\delta\ge1$，可改取 $d=\lceil C_0/\delta\rceil$。用[同值异选](decision.tex)及[同选异值](precision-lower.tex)的精确 $d$ 阶构造，所有一范数受限探针均匹配到该精度，两个风险分别有 $c/d$ 下界。上界为决策功能的保证，不提供高效搜索过程。若只能读某个训练好的参数或无截距、不可换目标的单个拟合分数，需要重新论证。

**回到留一训练。** 在每人恰好肯定 $M/2$ 件的表上，平移探针还可严格排除目标。给定 $y$ 和 $|c|\le1/2$，取 $y_j$ 与 $c$ 同号，零时任选。则

$$
      Z-c=\frac{1}{M}\sum_{i\ne j}(y_i-y_j)X_i+(y_j/2-c).
$$

预测变量系数的一范数恰为一，截距绝对值至多 $1/2$，校正所需的平移仍在单位截距内。若系数与截距共用一范数单位预算，可以把二者同时减半，相应调整温度和计分单位。上面的下界构造也全有这种行边际。对普通的二元 logistic 风险，线性目标项需要二阶计数相同，下界可取 $d\ge2$。由此，在这个固定行大小的子类，完整留一损失与平移探针可以有同一精度曲线。个体行大小不同时，不能用常数截距直接代入这个归约。

## 范围

本次核对了 HOSLIM、EASE、PASS-GLM、marginal-preserving ERM、random coefficients logit、loss coresets、discriminative IPM、noisy moments、supersmooth deconvolution 等题名和交叉词，沿原文核查了上列各结论。未找到直接给出这里的二元留一奇偶项、两项决策风险或整体精度与温度过渡的同题解答。查询未覆盖所有相关术语、专著或未公开工作，不能据此主张首发。没有进行平台试验或查阅个人资料。
