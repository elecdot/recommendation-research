# 有限正则下，EASE 的正表能否决定负边？

2026-12-12。**即使知道完整正表、逐物品度数、每个用户在各市场的互动数和各候选的分档平均负分，也可能无法判断一条负边是否存在，甚至无法确定 AbsEASE 的前百候选集合。** 下面给出五物品的反例，并把它扩展到本项目的正则强度和全局裁剪条件。若另有完整训练共访图，岭回归的正规方程可以给出负幅度的界。至于能否省去负表同时保住留出排序，仍需在具体任务上比较。

这是[信息粒度研究](../../agents/ease-market-granularity/README.md)的独立文献与代数核查。只用了公开资料、评分代码和构造的矩阵。以下把论文依据、本文推论与待检验问题分开。已有的[高正则极限](../ease-negative-weights/two-hop-prior.md)、[分组替代](related-work.md)和[查询级反馈先例](propagation-prior.md)另有专文。

## 正表相同，负边和相对次序可以不同

以下均为本文构造。对二值训练矩阵 $X$，令 $G=X^\top X$、$d_i=G_{ii}$、$A=G+\lambda I$、$K=A^{-1}$，其中 $\lambda>0$。行表示历史来源，列表示候选。EASE 的对角为零，非对角为 $B_{ij}=-K_{ij}/K_{jj}$。先用未经裁剪的 $P=[B]_+$ 和 $M=[-B]_+$，故 $B=P-M$，AbsEASE 的分数为 $h(P+M)$。[Steck，WWW 2019，式 4–8](https://arxiv.org/pdf/1905.03375#page=2) · [Spišák 等，作者实现](https://github.com/matospiso/recsys24-abs-ease/blob/041eb644707b42d48b0207e1093d12eaac804641/models.py#L10-L39)

取 $\lambda=1$。中心物品为 0，四个叶物品为 1 至 4。甲图将叶配成 $(1,2),(3,4)$，乙图配成 $(1,3),(2,4)$。每图有 15 位用户。

| 每人选择的物品 | 人数 |
| --- | ---: |
| 中心和一对匹配的叶 | 每对 1 人 |
| 中心和单个叶 | 每叶 2 人 |
| 单个叶 | 每叶 1 人 |
| 只有中心 | 1 人 |

令 $R$ 为四个叶的匹配邻接矩阵，$J$ 为四阶全一矩阵，$\mathbf1$ 为四维全一列。两图的正则化 Gram 矩阵和系数都能直接写出。

$$
A=\begin{pmatrix}
12&3\mathbf1^\top\\
3\mathbf1&5I+R
\end{pmatrix},
\qquad
B=\begin{pmatrix}
0&\mathbf1^\top/3\\
\mathbf1/2&-(J-I-R)/6
\end{pmatrix}.
$$

用 $R\mathbf1=\mathbf1$、$R^2=I$ 相乘即可验得 $A(I-B)=\operatorname{diag}(6,4,4,4,4)$。因此 $I-B$ 正是 $K$ 按列除以自身对角的结果。两图的 $P$ 是同一张星形图。每个叶只对没有和自己配对的两个叶贡献 $1/6$ 的负幅度。

| 历史仅含物品 1，屏蔽已见物品 | 中心 0 | 候选 2 | 候选 3 | 候选 4 |
| --- | ---: | ---: | ---: | ---: |
| 甲图的 AbsEASE | $1/2$ | $0$ | $1/6$ | $1/6$ |
| 乙图的 AbsEASE | $1/2$ | $1/6$ | $0$ | $1/6$ |

**交换的是候选 2 和 3 的相对次序。** 中心一直排第一。所有只读同一 $P$、同一历史和下述不变统计量的确定性方法，在两图上输出相同，必有一图无法复现这对候选的严格次序。这包括仅用正表计算的任意轮传播。真实共访图可以区分两图，因而用共访图另学一个推荐器是不同的信息条件。

### 保留全矩阵 1% 后反例依旧成立

各取 64 个互不相连的五物品副本，每条用户记录复制为 256 位独立编号的用户，$\lambda$ 同步改成 256。$A$ 每个块乘 256，$K$ 每块除以 256，$B$ 不变。每块有 8 个正系数和 8 个负系数。全目录 320 件物品，$64\times16=1\,024=0.01\times320^2$。全部非零项恰好保留。按第 1,024 大幅度取阈值，或按 NumPy 的 0.99 线性分位数取阈值，两个数值阈值可以不同，但本例中保留集一致。[本项目协议](protocol.md#conditional-reference-and-simulation) · [本地裁剪](../ease-activity-null/nulls.py#L35-L65)

把物品均设在同一市场，保持用户行顺序。逐用户的市场计数、逐物品度数和历史长度都相同。下表说明与[本仓评分器](../ease-activity-null/ranking.py#L33-L85)的对应。这里的 $E$ 与训练互动均值 $\pi M$ 有不同分母。

| 可用信息 | 两图为何相同 |
| --- | --- |
| 热度和市场 | 64 个中心的度均为 $11\times256$，256 个叶的度均为 $4\times256$，恰好落在两个不同的二倍热度档。 |
| 候选分档均值 $E$ | 以训练度数加权，在来源档内排除候选本身。叶档到每个叶的均值为 $(2/6)/255=1/765$，其余均为零。相同结论适用于单市场内按精确度数分组的来源均值。 |
| 训练互动均值 $\pi M$ | $\pi_i=d_i/\sum_k d_k$。中心列为零，叶列均为 $(4\times2/6)/(64\times27)=1/1296$。改为排除候选自身后再平均，两图仍然相同。 |
| 度数参照 $D$ 及市场参照 | 若复用同一参照表或取相同边际下的精确条件期望，参照相同。$D$ 的尺度校准只读度数、参照和排除自身的列均值，因而也相同。从不同观测图分别启动的有限随机链没有逐次相等保证。[参照生成](references.py#L43-L59) · [参照使用](tables.py#L12-L28) |

### 前百候选集合也可以不同

64 个块各自独立选择四叶的三种完美匹配，共有 $3^{64}$ 张不同的负表，且上表各项相同。任取其中两张，在匹配不同的一个块里只选入历史物品 1，再在另外 24 个块各选中心，并从另一个块选入全部四个叶。这份历史共 29 件物品。屏蔽历史后，首块的正分候选为中心和两个未与 1 配对的叶，其余已访问块分别贡献四件或一件。正分候选数恰为

$$
3+24\times4+1=100 .
$$

其余候选全为零。首块中与 1 配对的叶决定哪件物品落榜，边界没有并列。于是，要保证对所有此类查询精确复现 AbsEASE 的前百集合，除上述相同信息外，固定长度的附加状态至少要有 $\lceil\log_2(3^{64})\rceil=102$ 比特。否则至少两张表会共用同一状态，却在某个相同查询上要求不同结果。

这个计数以精确的公共输入为前提。若对相同输入统一、确定性地量化，它们仍相同。若另存连续系数、量化尺度、簇码、端点排列、浮点尾数或模型选择编号来区分各图，其可区分状态也须计入附加编码。任意精度实数没有固定比特上限，不能借此推出实数参数个数下界。若可另查训练图、共访索引或其他能区分匹配的外部信息，就已改变了前提。

这是最坏情形的可辨识性结论。102 比特就能编码这个特制族的所有匹配，相比存下整张负表仍很小。上述跨块历史用于证明存在性，不假定它在真实留出用户中常见。反例没有给出真实数据上的 NDCG 损失下界。

## 给定共访图后能精确推出什么？

### 有限正则下的逐对恒等式

令 $\operatorname{off}$ 清零对角，$U=\operatorname{diag}(d+\lambda)^{-1}\operatorname{off}(G)$。由 [Steck 的驻点方程，式 4 前](https://arxiv.org/pdf/1905.03375#page=2)，$AB-G$ 只有对角可能非零。逐行除以 $d_i+\lambda$，得到

$$
B=\operatorname{off}(U-UB),\qquad
M=F_P(M),\qquad F_Q(Z)=\operatorname{off}\big[UQ-U-UZ\big]_+ .
$$

其中 $[\,\cdot\,]_+$ 逐元素取正部。对 $i\ne j$，负号恰在 $\sum_{k\ne i}G_{ik} B_{kj}>G_{ij}$ 时出现。左侧是由其他来源预测的候选分数，在选择过 $i$ 的训练用户上求总和。它是普通的回归残差判据，并不要求用户表达厌恶。仅在 $G_{ij}=0$ 的地方补两跳，会漏掉共现非零但满足此不等式的边。

把 $B$ 代回一次可得 $B=U-\operatorname{off}(U^2)+\operatorname{off}(U\operatorname{off}(UB))$。有限 $\lambda$ 时最后一项一般存在，而且对每列 $j$，中间传播必须尊重 $B_{jj}=0$。固定目录并令 $\lambda\to\infty$ 时，可直接得到[前文的二跳极限](../ease-negative-weights/two-hop-prior.md)。等式本身不要求幂级数收敛。

### 正表与共访图一起确定一个非负回归问题

**本文推论。** 已知精确 $P$ 和 $X$ 时，$M$ 恰为下式的唯一解。

$$
\min_{Z\ge 0,\ \operatorname{diag} Z=0}
\frac12\|XZ-(XP-X)\|_F^2+\frac{\lambda}{2}\|Z\|_F^2 .
$$

在 $Z=M$ 处，非对角梯度为 $\operatorname{off}(G-GB+\lambda M)=\lambda P\ge0$。又有 $P\odot M=0$，满足非负最小二乘的互补条件。$\lambda>0$ 保证严格凸。也可把原岭回归写成 $B=Y-Z$、$Y,Z\ge0$，惩罚为 $\lambda(\|Y\|_F^2+\|Z\|_F^2)/2$，若二者同一位置都正，同时减少相同量会使损失严格下降，故最优时两者互斥。固定 $Y=P$ 即得上式。

上述等价改写没有给出训练成本优势，$G$ 本身已足够重算完整 EASE。对裁剪后或另学的正表 $Q$，直接用 $Q$ 替代 $P$ 也不能保证还原 $M$。还有一处容易忽略的差别。把 $XP-X$ 换为 $XQ-X$，再给上式增加线性项 $\langle\operatorname{diag}(d)Q,Z\rangle_F$，才恰好得到以 $Z=F_Q(Z)$ 为最优条件的问题。对每个非对角坐标，其梯度为

$$
(d_i+\lambda)\big[Z+UZ-UQ+U\big]_{ij}.
$$

逐坐标应用非负互补条件即得固定点。线性项不改变严格凸性，因此固定点唯一。若 $Q$ 的正位置强制固定为 $Z_{ij}=0$，则线性项恒为零，仅在自由位置应用更新即可。

### 可以筛掉哪些负边？

**本文推论。** $U\ge0$，所以 $F_P$ 对输入 $Z$ 反序。由 $0\le M$ 和 $F_P(M)=M$ 可得

$$
F_P(F_P(0))\ \le\ M\ \le\ F_P(0)=\operatorname{off}[UP-U]_+ .
$$

上界为零的位置必无负边。如果按阈值 $\tau>0$ 保留并列，严格小于 $\tau$ 的上界也排除了保留负边的可能。下界至少为 $\tau$ 则确认保留。这个判据需要正表的数值和共访图。省去 $-U$ 仍能给出较松的上界 $\operatorname{off}(UP)$。把 $UP$ 改作 $P^2$，或把逐对取正部移到历史汇总之后，不能直接沿用上述夹逼。

若只有全局硬裁剪的 $\widetilde P$，仍知道每个缺失正值小于 $\tau$。令 $L=\widetilde P$，$H=L+\tau\operatorname{off}(\mathbf1[L=0])$，有 $L\le P\le H$。从 $l_0=0$、$r_0=F_H(0)$ 开始，

$$
l_{t+1}=F_L(r_t),\qquad r_{t+1}=F_H(l_t).
$$

由 $F_Q$ 对 $Q$ 保序、对 $Z$ 反序，归纳可得 $l_t\le l_{t+1}\le M\le r_{t+1}\le r_t$。已保留的正位置可直接将上下界设为零。界针对**原始**负幅度，再与裁剪阈值比较。若裁剪后还有量化或重标定，需另给误差界。对大度数行，$\tau$ 乘许多共访权重可能让上界很松，应实测能确认或排除多少负边，以及构造这些界要花多少工作量。

**一个不必形成稠密上界的特例。** 记用户的历史长度为 $\ell_u$。只用两侧度数和训练邻接就能算出

$$
\rho_i=\sum_k U_{ik}=\frac{\sum_{u:X_{ui}=1}(\ell_u-1)}{d_i+\lambda}.
$$

若 $\rho_i\le1$，则该行所有保留负边必在 $U\widetilde P$ 的非零位置。证明如下。若 $(U\widetilde P)_{ij}=0$，则对所有满足 $U_{ik}>0$ 的 $k$，均有 $P_{kj}<\tau$。故 $M_{ij}\le(UP)_{ij}<\tau$，其中全零行显然也满足结论。即使 $\rho_i=1$，严格小于阈值仍由保留并列的规则保证。由此可在这些行中只枚举“共访邻居再接一条保留正边”的候选。它给出必要条件，无法保证枚举出的候选都应保留，也无法保证候选足够少。

**逐对收紧。** 令 $S_{ij}=\mathbf1[\widetilde P_{ij}>0]$。已知正值和对角位置都没有遗漏。对 $i\ne j$，能承载遗漏正项的剩余权重为 $w_{ij}=\rho_i-U_{ij}-(US)_{ij}\ge0$。直接展开 $F_H(0)$ 得

$$
M_{ij}\le r_{ij}=\big[(U\widetilde P)_{ij}-U_{ij}+\tau w_{ij}\big]_+ .
$$

当 $w_{ij}>0$ 时，遗漏项严格小于 $\tau w_{ij}$。因此即使 $r_{ij}=\tau>0$，也可排除保留负边。若 $w_{ij}=0$ 则没有这个严格性。在星形图单块中，叶的 $\rho_i=4/5$。完整正表下，配对叶与未配对叶的 $(UP)_{ij}$ 都是 $1/5$，减去 $U_{ij}$ 后上界分别为零与 $1/5$。这个区别正来自正表以外的共访信息。

**也可用反向约束。** 由 $K$ 对称有 $B_{ij}K_{jj}=B_{ji}K_{ii}$，故 $M_{ij}=(K_{ii}/K_{jj})M_{ji}$。对角元的 Schur 补给出 $K_{ii}\ge1/(\lambda+d_i)$，而 $A\succeq\lambda I$ 给出 $K_{ii}\le1/\lambda$。于是

$$
M_{ij}\le\min\{r_{ij},\,r_{ji}(\lambda+d_j)/\lambda\}.
$$

这一步用的是裁剪前的系数关系，两个方向未必一起通过阈值。有精确的 $K$ 对角时可直接代入比值。若双向正边都保留，则 $K_{ii}/K_{jj}=\widetilde P_{ij}/\widetilde P_{ji}$。沿这类边的路径连乘，可在同一连通分量内恢复对角比值。

以上判据按精确算术成立。实际求逆、裁剪、量化或长路径连乘都会引入误差，计算 $w_{ij}$ 时还可能有相近数相减。保守筛选应把误差向上计入上界，只有上界严格低于阈值的可信下限才安全删除。若没有可靠误差界，应保留阈值附近的候选，并另报相对于实际裁剪表的漏判数。任取一个浮点容差只能算数值核查。

**不能把反复乘法视作必然收敛的求解器。** 取两行训练记录 $\{1,2,3,4\}$、$\{4,5\}$，$\lambda=1$。对第 5 列，$P_{45}=4/9$，$M_{15}=M_{25}=M_{35}=1/9$。即使用完整正表，若同步更新并从零开始，前三项总相等且满足 $z_{t+1}=[2/9-z_t]_+$，因而在 $0$ 与 $2/9$ 间振荡。固定点唯一与同步迭代收敛是两件事。若 $\max_i\sum_k U_{ik}<1$，逐元素最大误差被该系数收缩，这给出一个简单的充分条件。

### 文献把新颖性限制在哪里？

| 已有结果或算法 | 对上述公式的含义 |
| --- | --- |
| [Friedman、Hastie 和 Tibshirani，式 5、9、10](https://pmc.ncbi.nlm.nih.gov/articles/PMC2929880/) | 协变量与部分残差的内积、岭分母和用 Gram 计算残差都是标准坐标更新。取纯岭、无截距、每列排除自身并按损失尺度调整正则，即得 $B$ 的单坐标驻点。 |
| [Spišák 等，RecSys 2024 原始海报中栏](https://github.com/matospiso/recsys24-abs-ease/blob/041eb644707b42d48b0207e1093d12eaac804641/poster.pdf) · [Shen 等，式 18–21](https://recmind.cn/papers/GCN_cikm21.pdf#page=6) · [Malioutov 等，§3.1](https://jmlr.org/papers/volume7/malioutov06a/malioutov06a.pdf#page=9) | 海报已在有限正则下按简单路径给出带交替符号和主子式比值的精确表达。Shen 等用 Neumann 级数把另一个不约束对角线的归一化线性自编码器解释为交替滤波。可重复访问节点的游走级数另有谱条件。上述一步驻点公式给出逐对判据，不能主张首次发现间接共现或有限正则下的符号机制。 |
| [Figueiredo 等，GPSR 式 6–8](https://nowak.ece.wisc.edu/GPSR.pdf) · [Kim 与 Park，NNLS 式 3–4](https://faculty.cc.gatech.edu/~hpark/papers/nmf_blockpivot.pdf) · [ADMM-SLIM，§5.2](https://www.cs.columbia.edu/~jebara/papers/wsdm20_ADMM.pdf#page=3) | GPSR 对稀疏回归做正负变量分裂，惩罚是 $\ell_1$。非负最小二乘的互补条件也早已明确。ADMM-SLIM 去掉 $\ell_1$ 后直接非负拟合 $X$。这里的因变量换成了 $XP-X$，所需信息和学得的系数均不同。 |
| [fastslim 实现说明，§§3–5](https://github.com/rmnigm/fastslim/blob/08584c5f7e9869231dda9d5072c2dfc0d75ff559/docs/algorithm.md) · [坐标更新](https://github.com/rmnigm/fastslim/blob/08584c5f7e9869231dda9d5072c2dfc0d75ff559/src/solver.rs#L132-L156) | 最相近的筛选技巧。非负 Gram 乘非负系数只能降低各坐标的部分残差上界，因此可先按直接共现筛选非负 SLIM 的候选。这里可由 $UP-U$ 对负幅度作同型筛选，缺少直接共现的关系也可能进入。实现文档是工程先例。 |
| [Steck，稀疏 MRF §§3.1–3.2](https://proceedings.neurips.cc/paper_files/paper/2019/file/9087b0efc7c7acd1ef7e153678809c77-Paper.pdf#page=4) · [SANSA，§3.1](https://www.itspy.cz/wp-content/uploads/2023/10/it_spy_2023_paper_24.pdf#page=3) | 前者先按协方差阈值选结构，再在局部求解。后者以稀疏因子近似整个正则化逆矩阵，残差用于近似求逆。二者都保有训练矩阵信息。 |
| [Ravikumar 等，式 36 和定理 2](https://arxiv.org/pdf/0811.3628#page=10) · [Tang 等，NeLP](https://arxiv.org/pdf/1412.2723#page=1) | 前者在样本量和总体结构等条件下用样本协方差恢复稀疏精度矩阵的边及符号。后者用正社交关系与内容互动预测负社交关系。本题考察已拟合矩阵中哪些量能唯一指定负幅度。三类问题的信息输入和目标均有区别。 |

## 不存共访物品表，直接在二部图上做两轮打分

### 先区分评分公式与执行方式

对非负对角矩阵 $D_s,D_a,D_t$，设 $C=D_sX^\top D_aXD_t$、$W=\operatorname{off}(C)$。令 $\ell_u$ 为用户度数。对任意物品行向量 $q$，

$$
qW=\big((qD_s)X^\top D_a\big)XD_t-q\odot c,\qquad
c_i=(D_s)_{ii}(D_t)_{ii}\sum_{u:X_{ui}=1}(D_a)_{uu}.
$$

每次应用 $W$ 做两次二部图乘法，$c$ 可提前算好。分别输入历史 $h$ 和首轮选出的反馈向量 $v$，共四次二部图乘法。**同一算子、相同中间集合且精确算术下，结果与物化 $W$ 后相乘完全一致。** 实际浮点累加顺序可能改变并列附近的集合。仅在最终屏蔽已见候选无法代替逐轮减去自环，首轮自环会改变中间排序，第二轮自环还会给新选中的物品自身加分。如果 $W$ 事先按行保留少数邻居，以上分解也不再直接适用。

[本仓全量图](../../agents/ease-negative-weight-ranking/graph.py#L12-L39)在暖节点上取 $D_s=\operatorname{diag}(d^{-\alpha})$、$D_a=\operatorname{diag}(\ell^{-\alpha})$、$D_t=\operatorname{diag}(d^{-\beta})$。[反馈代码](pivots.py#L12-L31)还将整表除以一个常数。若记归一化后的表为 $W'=W/s$，正缩放不改变精确的中间选择，但两轮分数分别缩放为 $1/s$ 和 $1/s^2$，混合系数也要相应换算。

| 先例 | 精确对应和限度 |
| --- | --- |
| [Christoffel 等，RecSys 2015 的 RP3β 摘要](https://recsys.acm.org/recsys15/session-4b/) · [Ferrari Dacrema 等的复核实现](https://github.com/MaurizioFD/RecSys2019_DeepLearning_Evaluation/blob/0fb6b7f5c396f8525316ed66cf9c9fdb03a5fa9b/GraphBased/RP3betaRecommender.py#L50-L155) | 复核实现将物品到用户、用户到物品的转移概率分别在非零位置取 $\alpha$ 次幂，再乘目标热度的 $-\beta$ 次幂并去对角。对二值数据，保留所有邻居并关闭额外相似度归一化时，正是上述 $W$。默认配置另有裁剪和归一化。原报告也有采样近似，精确公式的核查依据为复核代码。 |
| [Zhang 和 Zeng，PLOS ONE 2015，式 1–2](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0129459) | H-Hybrid 按两个不同参数分配两段资源。展开后来源、用户、目标的逆度数指数依次为 $\lambda_1,1-\lambda_1+\lambda_2,1-\lambda_2$。三处度数加权早有先例，其参数约束与此处不同。 |
| [Mem-GF，2026 预印本，式 9、算法 1、定理 IV.1](https://arxiv.org/pdf/2606.21540#page=5) · [作者的模型](https://github.com/jindeok/Mem-GF/blob/ef70fc4826543f84d6ca5ba2a8e8c5f0becd626e/models.py#L114-L140)和[稀疏乘法](https://github.com/jindeok/Mem-GF/blob/ef70fc4826543f84d6ca5ba2a8e8c5f0becd626e/utils.py#L38-L65) | 该方法按查询反复做 $\bar R^\top(\bar Rq)$，避免物化物品矩阵。其 Lanczos 投影在精确算术、滤波次数小于子空间阶数等条件下精确。这里的 $W$ 两侧可不对称，逐次显式去对角，且中间取前列后通常不再是固定多项式。 |

### 真实系统和检索先例把预算用在哪里？

令 $p=hW$，$v=H_T(p)$ 保留聚合后最高的至多 $T$ 个正分。中间截断是评分选择，和用怎样的索引实现两次乘法可以分别改变。除[已有的 KNNMD 和路径截断](propagation-prior.md#最直接的竞争先例)，以下先例对本题的限制更具体。

| 原始工作 | 选择或预算放在哪一步 |
| --- | --- |
| [Twitter WTF，§5.2 和图 2](https://web.stanford.edu/~rezab/papers/wtf_overview.pdf#page=6) | 在线计算类似个性化 PageRank 的信任圈，取前约 500 个账号作一侧节点，另一侧为它们关注的账号，再运行多次 SALSA。已有按查询先选中间实体再传播的部署实例。第二步的图和传播规则均有变化。 |
| [Twitter GraphJet，§§5.2–5.3](https://www.vldb.org/pvldb/vol9/p1281-sharma.pdf#page=9) · [UTEG 服务说明](https://github.com/twitter/the-algorithm/blob/c54bec0d4e029fe34926ef3258a86ccacc0d0182/src/scala/com/twitter/recos/user_tweet_entity_graph/README.md#L8-L10) | GraphJet 在用户与推文之间做双向遍历。局部 SALSA 显式构造种子子图，可对出边下采样。相似推文查询采样两层邻居估计共访余弦，目标是期望访问量成比例。UTEG 则从加权用户集合聚合推文。均不能视为完整 $W$ 的逐项精确计算。 |
| [Pinterest Pixie，式 1–3、算法 2–3](https://arxiv.org/pdf/1711.07601#page=4) | 根据查询中各起始物品的权重及度数安排游走步数，允许早停，另有多起点命中奖励。这里的 $T$ 在汇总查询后的中间物品上生效，选中后可完整展开邻接。 |
| [Iscen 等，CVPR 2017，式 5–8](https://openaccess.thecvf.com/content_cvpr_2017/papers/Iscen_Efficient_Diffusion_on_CVPR_2017_paper.pdf#page=4) · [Yang 等，AAAI 2019，式 7 及 From online to offline](https://ojs.aaai.org/index.php/AAAI/article/download/4941/4814#page=4) | 图像检索已用查询前列邻居的原相似度初始化扩散。多区域查询各自截断再求和。Yang 等将查询时的传播改为对离线扩散结果的加权组合，并对预计算结果稀疏化。这为逐来源裁剪和预存传播结果两类对照提供了先例。 |
| [Gleich 和 Kloster，Seeded PageRank，§3](https://arxiv.org/pdf/1503.00322#page=5) · [Zhu 等，A*Net，算法 1](https://papers.neurips.cc/paper_files/paper/2023/file/b9e98316cb72fee82cc1160da5810abc-Paper-Conference.pdf#page=5) | 前者对残差超过度数乘阈值的节点做局部更新，后者按查询学习优先级，先选节点再从其邻边中筛选。二者分别处理 PageRank 误差与知识图谱推理。按度数调整传播优先级及同时给节点和边设限，均已有先例。 |

### 反馈总量乘背景，究竟扣掉了什么？

令 $m=\|v\|_1$ 为保留的反馈总分，$\pi=d^\top/\sum_i d_i$ 为训练互动在物品上的分布，$\mu=\pi W$。按[校准代码](pivot_calibration.py#L31-L88)，概括的候选打分为

$$
s=p+b\,vW-c_0m\mu .
$$

$\mu_j$ 是每次训练互动带来的平均候选分数。若 $b=c_0$，反馈部分恰为 $b(v-m\pi)W$。若两者独立，则包含一个额外的 $(b-c_0)m\mu$ 偏置。即使仓内称该族为中心化，仍需报告各系数。候选全局相似度中心化已有 [Hara 等的式 3–5](https://cdn.aaai.org/ojs/9629/9629-13-13157-1-2-20201228.pdf#page=4)。若 $W$ 是以 $\pi$ 为平稳分布的随机矩阵，减去 $\mu$ 还对应[游走自协方差，式 11](https://arxiv.org/pdf/2110.12344#page=3)的行缩放。去对角和目标惩罚都可能破坏该条件。[Daniëls 等，§VII-C](https://arxiv.org/pdf/2610.34402#page=7)把流行度偏置按原历史长度调节，$m$ 则由首轮分数、筛选和保留规则共同决定。

**本文推论。** 当上述全量图取 $\alpha=1$、尚未整体缩放时，$\pi D_s$ 在暖物品上为常数。先算 $\pi C$ 再减去自环，可得

$$
\mu_j=\frac{d_j^{-\beta}}{\sum_i d_i}
\left(d_j-\sum_{u:X_{uj}=1}\frac1{\ell_u}\right).
$$

所以该特例的背景等于热度幂项减去邻居活跃度修正。若所有训练用户长度相同，修正仅改变比例。一般的 $\alpha$ 下，计算 $\pi W$ 只需把 $\pi$ 作为一次输入，仍可提前完成。比较时可分别代入 $d_j^{1-\beta}$、$\mu_j$、历史长度与反馈总量。若关闭 $vW$ 后仅扣 $m\mu$ 已追平，就不能把收益归于哪些中间物品被选中。

### 固定中间数为何不固定计算量？

**本文推论。** 若两侧均有邻接索引、消息为正，先遍历所选物品集合 $S$，合并相同用户的贡献，再逐个访问这些用户的完整邻接。第二轮访问邻接条目的次数为

$$
C(S)=\sum_{i\in S}d_i+\sum_{u\in\cup_{i\in S}N(i)}\ell_u .
$$

这只计消息边，未含选择、去对角、背景、候选排序及工作区。加一件物品时，第二项只增加此前未触达的用户。若逐物品独立展开，每次都会重复遍历共享用户。若预存物品表，则读数改成 $\sum_{i\in S}\operatorname{nnz}(W_{i,:})$。三种成本不可替用，也不能把前两项当作墙钟时间。

按全量反馈与截断反馈的差，可为同一算子提出一个可证伪的选择依据。若未保留的首轮分数没有重分配，则

$$
\|s_{\rm all}-s_S\|_\infty
\le\sum_{i\notin S} p_i\|bW_{i,:}-c_0\mu\|_\infty .
$$

这是按行展开后取三角不等式。在固定节点数下，保留右侧贡献最大的行使此上界最小。若按真实遍历预算，则应考虑共享用户导致的边际成本变化。求每行范数本身也可能需要全表遍历。该界只保护全量传播分数，若全量传播本来就排得差，缩小上界未必有益。

## 哪些研究主张仍有价值？

1. **恢复负边。** 给定裁剪正表和训练共访图，分别报告上下界能确定的边数、负幅度质量、不能判定的比例及计算成本。比较 $UP-U$ 的正部、只在零共现位置加分、$P^2$、补回完整 $M$。若只用训练图的普通共访评分已追平，重算负边的应用价值就很弱。
2. **替代排序。** 固定首轮分和候选背景，比较仅改反馈总量、仅换中间身份、全传播与逐请求截断。再独立校准完整打分器并测留出用户。星形反例排除了无条件的精确还原，却容许任务上可替代。需要预先指定允许损失和配对不确定性。
3. **轻量执行。** 先在相同算子、屏蔽和并列规则下对齐分数、入选集合和排名。再按相同资源比较预存物品表、双向二部索引、局部采样与按触达边数分配预算。报告构建、驻留、单次查询各自的成本及工作负载。训练用户图是否能随服务部署本身也是约束。[效率口径](../../docs/01_research_charter.md#bounded-efficiency-claims)

**判断边界。** 已核查的原始资料足以否定把岭回归残差、正负分裂、共访度数惩罚、按查询选中间实体、分解乘法免物化或候选中心化分别作为首创。值得报告的是固定信息条件下的不可辨识性、可验证的筛选范围，以及在同一推荐任务上究竟哪些信息可以省。所查资料中未见上述具体反例或完整比较，仍不能排除其他公开或未公开实现。RP3β 的原始会议摘要与复核实现、AbsEASE 的原始海报与作者实现承担了不同的证据角色。对原文全文未逐节核验的部分，这里仅按能直接查证的材料判断。

## 复核星图的最小命令

在仓库根目录的 uv 项目环境运行。核验时使用 Python 3.12.16、NumPy 2.5.5，二值矩阵由下列代码生成，无需外部数据或实验拆分。三次核验依次选择三种匹配，每次所有块采用相同匹配。每行先输出单件历史下中心、候选 2、候选 3 的分数，再输出 29 件历史下首块进入前百的物品编号，应依次为 $[0,3,4]$、$[0,2,4]$、$[0,2,3]$。

```bash
OPENBLAS_NUM_THREADS=1 .venv/bin/python - <<'PY'
import numpy as np

def star(pairs):
    rows = [[0, *pair] for pair in pairs] + [[0]]
    for i in range(1, 5):
        rows.extend([[0, i], [0, i], [i]])
    x = np.zeros((15, 5))
    for i, row in enumerate(rows):
        x[i, row] = 1
    np.testing.assert_array_equal(x.sum(0), [11, 4, 4, 4, 4])
    return x

def ease(g, ridge):
    identity = np.eye(len(g))
    k = np.linalg.inv(g + ridge * identity)
    return identity - k / k.diagonal()

def check(pairs):
    x = star(pairs)
    initial = ease(x.T @ x, 1)
    expected = np.zeros((5, 5))
    expected[0, 1:], expected[1:, 0] = 1/3, 1/2
    for i, j in pairs:
        for k in set(range(1, 5)) - {i, j}:
            expected[i, k] = expected[j, k] = -1/6
    np.testing.assert_allclose(initial, expected, rtol=0, atol=1e-14)

    # 每条记录复制为 256 位用户。互不相交的 64 个块只需在 Gram 上拼接。
    y = np.repeat(x, 256, axis=0)
    g = np.kron(np.eye(64), y.T @ y)
    b = ease(g, 256)
    np.testing.assert_allclose(b, np.kron(np.eye(64), initial), rtol=0, atol=1e-14)
    keep = np.abs(b) >= np.quantile(np.abs(b), .99)
    np.testing.assert_array_equal(keep, np.abs(b) >= np.sort(np.abs(b).ravel())[-1024])
    b[~keep] = 0
    assert (b < 0).sum() == (b > 0).sum() == 512
    p, m = np.maximum(b, 0), np.maximum(-b, 0)
    d = g.diagonal()
    pool = d * (d == 1024)
    e = (pool @ m) / (pool.sum() - pool)
    np.testing.assert_allclose(e, (d == 1024) / 765, rtol=0, atol=1e-14)
    np.testing.assert_allclose((d @ m) / d.sum(), (d == 1024) / 1296, rtol=0, atol=1e-14)

    history = [1, *range(5, 125, 5), *range(126, 130)]
    scores = np.abs(b[history]).sum(0)
    scores[history] = 0
    top = set(np.flatnonzero(scores > 0))
    assert len(history) == 29 and len(top) == 100
    print(np.abs(b[1, [0, 2, 3]]).round(6), sorted(top & {0, 2, 3, 4}))
    return x.sum(1), d, p, e, top

a = check([(1, 2), (3, 4)])
b = check([(1, 3), (2, 4)])
c = check([(1, 4), (2, 3)])
for other in (b, c):
    for x, y in zip(a[:-1], other[:-1]):
        np.testing.assert_allclose(x, y, atol=1e-14, rtol=0)
assert a[-1] ^ b[-1] == {2, 3}
assert a[-1] ^ c[-1] == {2, 4}
PY
```
