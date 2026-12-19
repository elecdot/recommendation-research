# 从两两档案给遗忘定价的第二次数学审阅

2026-12-19 · 独立 AI 研究审阅 · [研究问题](README.md) · [论文入口](paper.tex)

我先按原稿的观测与损失重推结论，再核对先例和修订。没有用第一份数学审稿或其程序作为验算依据。本文包含我向负责人提出的加强推导，其中部分已写入修订稿。**这些新增推导仍需另一位审阅者独立核验。** 本次没有评估真实零售数据上的发生概率，也没有人类同行评审。

## 结论

在固定 $k\ge5$、$0<a<1$、样本量外生、市场独立同分布的条件下，主要界及所报常数经受住了我做的反例检查。初稿临界定理漏写 $n\to\infty$，有实际反例，修订稿已补。最值得保留的结果有两个。

- 偶数 $n$ 下，保存两两表和一个多数决比特就能无偏估计整条规则的跨市场收益。没有行动损失时，估计的最优均方误差首项为 $n^\rho/(4JB)$，其中 $\rho=\lceil k/2\rceil-2$，$J$ 是最小分割数。这里要求 $n\to\infty$ 且 $B/n^\rho\to\infty$。
- 在每个市场可获得至多 $L$ 个关联批次的模型中，**任一给定受限预算的总价值、任一给定槽位的边际价值**在全体先验上可识别的条件与全联合律相同。无限制总价值只需每市场一表。这个判据允许附加任意固定条数的独立完整记录。

这两种困难的量级不可互换。标量问题的核心是有限档案的统计精度。多上下文问题把每一种批量设计的观测分布都告诉分析者。后一个实验即便无法精确认价，同档案下的平均收益差仍至多为 $Ca/((1+p)L)$。单个边际槽位的全尺度本来就只有 $a/2^p$，相对这个尺度，最坏歧义仍可不消失。没有得到常数可观的零售影响，也没有得到在给定样本成本下稳定恢复的门槛。

## 先限定哪些问题得到了答案

| 需要排除的解读 | 理由或反例 |
| --- | --- |
| 系统能报告当前某一位用户会损失多少 | $V$ 对市场和新用户取期望，$V_n$ 还对训练样本和随机化取期望。当前表版本 $W_\nu(Y)$ 是取得理想方向的条件价值。给定一次决策的反事实结果缺少观测。 |
| 一个比特的方差代价适用于任意存储组织 | 它依赖每个市场各自编码、各自解码及无后续标签。若采集时已知目标，可保留每市场的方向，再用共享的 $\lceil\log_2(B+1)\rceil$ 位计数器累计随机审计符号，达到 $B^{-1/2}$ 绝对误差。 |
| 任意大的 $B$ 也无法校准可实施方向 | 固定 $n$ 的标量下限针对理想方向的 $V$。偶数 $n$ 时 $V_n$ 是至多 $n$ 次的矩泛函，精确表律已识别。奇数 $n$ 时即使全部原始记录的精确分布也少一阶。 |
| 知道所有表长的边缘分布等于有很多次同市场测量 | 不同批量设计重新抽市场。只有共享同一潜变量的联合测量才累加为 $L$。若观察行数由市场或样本内选择决定，生成函数反演一般要重做。 |
| 预算阈值给出了最低内存位数 | 一个槽位只能把指定地址的负乘积规则改为正乘积规则。任意可编程摘要、按请求按需购买，以及允许任意调用免费规则的对手均超出此模型。 |

## 逐项反证和复核

### [标量与临界实验](critical.tex)

原定理只写 $Bn^{-j\rho}\to\lambda\in(0,\infty)$。取常序列 $n=1,B=B_0$，所有对称混合的一行表完全同律，故跨价格后悔为 $e_0/2$。选固定大整数 $B_0$ 满足 $B_0 I_2\ge32\pi/a^4$，所称二阶临界通道的后悔却为 $e_2/2$。修订后明确固定偶数 $j$ 且 $n\to\infty$，排除了该反例。

我对[全尺寸界](scalar.tex)的三处检查如下。

1. 把二值单列和成对乘积写入一行特征，零向量、单列基向量、两个单列基向量与对应的成对基向量之和，生成全整数格。符号坐标需用对应的仿射格。在其对偶基本域中，远离零的特征函数模有一致间隙。$k\ge5$ 保证均值及协方差不随参数变化。最低次的参数项必须覆盖每列奇数次，最小覆盖没有重复，给出 $A(t)$。故首次不匹配的第 $j$ 阶矩出现在 $mj$ 次 Hermite 项，系数是 $A^j/j!$，平方范数是 $I_j$。只用一组互斥配对会遗漏常数。
2. 中心球取半径 $C\sqrt{\log n}$ 后，先按需要选 $C$ 控制尾概率，再选傅里叶展开阶数大于 $C^2+j\rho+2$，才可除以正态密度。尾部的全样本得分上界是 $n/(1-a)$，对数似然比上界是 $n\log((1+a)/(1-a))$。这支持固定阶得分和似然展开。增长阶下界另用卷积恒等式。把 $n$ 行分成 $j$ 块，块导数卷积的倍数确为 $\binom nj/\prod s_i$。加总表的似然比是独立块似然比的条件期望，足以给出二次范数收缩。两套论证无须假设任意增长阶的局部展开。
3. 固定同低阶矩的一小组先验能给临界风险下界。上界要处理低阶矩只近似已知。高阶统计量减去插入的低阶项时，每项均方根误差为 $O(n^{-1/2}/\sqrt B)$，除以 $d_{jj}$ 后仍趋零。紧可行集、连续混合和一致有界矩使文中的有限覆盖论证成立。这只验证指定两类有界损失的极小极大风险收敛。它没有证明整个实验在任意损失下等价于无噪声读出连续低阶矩。修订稿增长阶首项证明中，$J\to\infty$ 且 $J=o(n)$ 时，改用 $\log(n/J)$ 带来的指数余项为 $O(J)$，可由 $\epsilon\log(n/J)\to\infty$ 吸收。上下界各自的取整方向有利。

### [定价平台](plateau.tex)

设 $z,v$ 是同低阶矩两先验的 $M_j,V$ 半差。半差集紧、凸、中心对称，原来的可行集无须中心对称。固定最高次系数 $\beta$ 的最佳一致误差为 $\max(v-\beta z)$，于是

$$
\omega(d)=\min_{\beta}\{E(\beta)+d|\beta|\},\qquad
\omega'(0+)=|\beta_j|.
$$

中点价格可行，给出 $\omega(d)\Phi(-d/\sigma)$ 下界。上界中 $\omega$ 即使有折角，最优点的支撑斜率仍可由 $F(q)=\min_{|\beta|\le q}E(\beta)$ 的凸对偶实现。$d_*>0$ 时实现者须满足 $|\beta|=q$，否则代回上式得到严格矛盾。$d_*=0$ 时补噪声的标准差目标是 $2e_j\phi(0)$。由右导数和对数凹性，定价后悔达到 $e_j/2$ 的充要条件确为 $\sigma|\beta_j|\le2e_j\phi(0)$。

二阶时固定 $M_2=u$ 的可行区间是 $[u/(2a),\sqrt u/2]$。在 $u=a^2/4$ 两端的误差和强迫任何趋优序列到 $[a/8,a/4]$ 的平均距离趋零。任意固定正噪声下，$u=0$ 的正态律与前者互相绝对连续，且报告可截断。因此在 $u=0$ 的绝对风险下极限至少为 $a/8>e_2$。这里比较的是各自的极限平台。定价达到平台不代表后悔已经为零，也不代表每个给定价格的风险都相同。

### [当前表可见](online.tex)

对称先验及中心化给出

$$
\mathbb E|W_\nu(Y)-V(\nu)|+
\mathbb E|\mathbb E(\theta\mid Y)|
\le C n^{-\rho/2}M_2(\nu).
$$

这足以传递固定阶极限。若要到 $1/n$ 的下限，$\rho=1$ 时只用这一式会留下过大的误差。修订前原稿已有两处必要补救，我分别复核过。

- **上界。** 买入的未归一化收益一阶项因对称抵消。免费方向保留 $\pm M_2p'_0/2$，其余在 $\ell_1$ 下为 $O(n^{-\rho})$。以 $p_0$ 作分母并截断后，换回真实表律至多再付 $O(n^{-\rho})$。$J_*\ge4\rho$ 时 $n^{\rho/2}/\sqrt B\le J_*^{\rho/2}e^{-J_*/2}$，小 $J_*$ 用有界性即可。
- **下界。** Fejér 核 $F_s$ 的频带到 $s-1$。乘 $\cos(2sx)$ 后最低非零频率为 $s+1$，推到 $\theta=a\sin x$ 后前 $s$ 阶矩相同。价值差的绝对值为 $a|\int |\sin x|F_s(x)\cos(2sx)\,dx/(2\pi)|$。取频移 $-2r$，$0\le r\le\lfloor s/4\rfloor$，三角权重至少 $1/2$，每项的非零 Fourier 系数绝对值至少 $1/(2\pi s^2)$，其余项同号。加入共同均匀分量后仍至少为 $a/(32\pi s)$，二阶矩为 $O_a(1/s)$。故条件值修正为 $o(1/s)$。检验时必须计入新表，原稿用 $B+1$ 正确。对有界 $n$，全正行事件的条件价值分子 $t(1-t)^n$ 含非零一次项，分母仅含可识别的偶次项，足以给出固定 $n$ 的正下界。

### [保全多数决的一比特](bit.tex)与[尖锐均方风险](efficient.tex)

取 $\theta=\pm b$ 等概率，$b>0$。在原始样本上，两个符号的对数似然比等于 $\sum_i R_i\log((1+b)/(1-b))$。零容忍度时，保真条件平均后已达到这个先验下的最优分类性能。每份样本概率为正，故除平局外必须几乎处处与多数决相同。不能把同一位自由改用作幅度报告。

1. 给定行积 $R$，分割统计量的条件均值为 $A_n$。偶数 $n$ 非平局时删一行不会改变多数，平局时删去哪一行都猜反。故 $S_nT_\pi/2$ 会多估平局概率的一半，$-S_nU/2$ 恰好扣除。我的建议是让 $U=\prod_i X_{i1}$，可从第一列计数读出。它在给定 $R$ 后仍公平。$UT_\pi$ 的非零条件项要求每行恰被分配 $\{1\}$ 或其补集，$n>2$ 时不可能。$n=2$ 时至多给出 $(R_1+R_2)/2$，平局仍为零。该变体达到同一保真和同一首项，并不保证复现另一枚外置硬币在某次平局的取值。
2. 分割交叉二阶矩可按二部图的连通分量数 $\ell$ 计数。各行奇次集合仅可能为空或全体。全空时 $n^\ell$ 种。出现全体时正好两行，选这两行后每个连通分量有两种着色。归一化后得到 $n^{\ell-2}+2^{\ell-1}(1-1/n)\theta^2$。只有相同分割达到 $\ell=m$，从而所有分割平均的领先系数为 $1/J$。
3. 下界给审计者全部种子和真符号。中心球中正负号表律之比落在 $[1/2,2]$，常值解码器的条件错误率至少 $1/3$。零容忍度下，常值解码器及逆解码例外的合计概率可压到任意逆多项式。条件位得分上界 $2n/(1-a)$，故条件信息至多为常数乘 $n^2$ 及例外概率。先对符号和种子平均，再对市场求和即可。此处控制的是每市场 Fisher 信息的相对余项，允许 $B$ 超多项式。在 $(0,a)$ 的闭子区间上 $v_n'(b)\to1/2$ 一致，van Trees 分母主项为 $BJn^{-\rho}$。这支持均方风险首项，不给出绝对误差的尖锐常数。
4. 正容忍度时，常值解码器不可被当作可逆。稿中用 $p+q\le3q+2(\sqrt p-\sqrt q)^2$ 补上这部分。在共享种子下先条件化再张量化，最终只需平均错误率。得到的 $\delta+n^{-\rho}$ 确为有效阶。旗标方案定价的仍是 $V_n$。若目标改成实际采用规则的期望收益，旗标方案的值为 $(1-\delta)V_n$。在固定两幅度 $b_1>b_0$ 的对称先验上，任何方案的收益介于 $v_n(b)-\delta$ 与 $v_n(b)$，因此 $\delta<(b_1-b_0)b_1/4$ 时同一两点下界仍有效。$\delta\ge a/2$ 时可总是公平行动，使自身价值恒为零。不能把原定理无条件转述为对自身收益的下界。

奇数 $n=2s+1$ 时，最高系数为 $(-1)^s\binom{2s}s/(2\cdot4^s)$。乘上区间 $[-a,a]$ 的 $n+1$ 次首一 Chebyshev 多项式最小范数 $a^{n+1}2^{-n}$，即原始样本精确律的识别半径。这里缺一阶来自训练规则和新响应的相乘。

### [关联快照](snapshots.tex)与[可达精度](scope.tex)

**识别的量词。** 全尺寸联合概率生成函数反演得到同一市场的至多 $L$ 个线性投影的全部联合矩。逆向也成立。若投影方向锥不落在任何齐次代数超曲面中，每阶矩多项式均被确定。若有消失多项式 $R$，用 $R^{r+1}(D)$ 作用于内点光滑函数，乘任意次数不超过 $r$ 的多项式权重再分部积分后，仍有一个 $R$ 因子。故额外 $r$ 条独立原始行的联合概率也不能区分。这里 $r$ 固定。允许采集者先看全部样本再挑选刻意编码结果的记录，会改变实验。

**为什么一个指定价值已足够。** 令 $M\ge2$ 且 $D_{\mathbf 1}=\sum_i\partial_i$。所有坐标的混合偏导先消去低阶子集，再把满阶项变成沿正对角射线的测度。沿 $\mathbf1$ 的导数恰给原点单位质量，没有额外的 $\sqrt M$。$M g_h$ 的系数为 $(-1)^{M-h}\binom{M-2}{h-1}$，$M(g_h-g_{h-1})$ 的系数为 $(-1)^{M-h}\binom{M-1}{h-1}$。前者在 $h=M$ 消失，后者包括最后一槽都非零。若 $R^{r+1}(D)$ 在原点邻域消去了某个非零系数目标，交换常系数算子将消去相应的点质量导数，矛盾。有限个目标可避开有限个真子空间而同时改变。结论是全体先验上的可识别性等价。给定一对不同先验，它们仍可能恰好同值。

**秩与样本量。** 方向锥的对角作用有简单谱，按位取反在地址上传递，故环境空间表示不可约。仿射锥由不可约参数空间的多项式像取闭包得到。可以使用下文列出的通用秩定理。单表参数数目上界和只用上下文的秩下界已足够给出固定 $k$ 的首阶渐近。$p\ge4k$ 时的 Walsh 见证中，各四元组及其距离一邻居互异，双组并集大小为八，和权重至多二的基也无冲突。允许负生成参数只用于证明多项式子式非零。给定固定 $p$，当前市场表渐近无信息的论证成立。$p$ 随 $n$ 增大时，原稿没有一致局部极限定理。

**近似识别。** 初稿中，对 $j\le c_0p$ 的随机地址组，行秩或张成空间条件失败的概率至多 $2^{j-\lfloor p/2\rfloor}+2^j(3/4)^{p-\lfloor p/2\rfloor}$。理由是固定两个非零系数后，其四种符号和至少给出三个不同结果。条件好的地址组上，计数指数确定增广 Gram 矩阵。正权分解的向量必须在同一张成空间内，线性无关再确定重数。这一步可先识别联合律再取阈值事件，允许原子。

我据此给出了修订稿中 $O(a/((1+p)L))$ 的加强。其关键是按一项需要的表数截断复指数级数。对 $x=F_\vartheta(u)$，把 $x^j$ 中好组的贡献记作 $P_j$。前 $q=\lfloor c_0p\rfloor$ 阶的好组总和仅用一表，坏组余项按 $j$ 表收费。高于 $q$ 的项也按 $j$ 表收费。$|t|\le c_2p$ 时，所有多表项的范数乘 $2^j$ 后求和为 $\eta\le e^{-c_3p}$，单表项范数至多 $1+\eta$。取 $\ell=\lfloor L/2\rfloor$ 次幂，总表数超过 $L$ 的项至少有一个多表因子，故余项至多

$$
2^{-L}\ell\eta(2+3\eta)^{\ell-1}=O((pL)^{-1}).
$$

乘积的可识别性来自不同批次的联合系数。截到 $O(pL)$ 阶的余弦级数即可逼近 $\min(x,h/M)$，因系数一致为 $O((1+r^2)^{-1})$。这给出绝对差上界，未证明在全部预算比例上等阶可达。

**单槽尺度。** 另一个加强是固定 $k,L,r$ 后，取 $N=2^q>L[1+q+k+\binom{q+k}{2}]$。把小模型同档案先验放在大模型的一个 $q$ 维子立方体，其余地址按需高于或低于这个盒。小模型方向仅被乘 $N/M$，额外 $r$ 条记录的概率仍是至多 $r$ 次多项式。给定第 $h$ 个槽，填入 $h-j$ 个高地址，可把它对齐到小模型第 $j$ 个槽。最坏差因此为 $\Theta_{k,L,r}(a/M)$。若还要光滑正密度，小模型先用支撑在小盒内部、在扰动支撑上严格正的光滑共同底密度，放大到全空间后再混入全盒均匀律。直接将小盒均匀底密度在外部补零会留下跳跃。这个下界允许常数很小，也允许针对不同 $h$ 选不同的外部地址。

## 附录一　每个偶数阶的定价平台起点都有严格分离

这是本次审阅的加强推导。正文二阶结论在所有有限正 $\lambda$ 上成立。此处对更高阶仅给出平台起点和邻近区间，不断言任意更大的有限 $\lambda$ 都严格分离。

令 $j=2s\ge2$，$t=\theta^2$。对称先验与 $[0,a^2]$ 上任意概率律对应。设 $p_s(t)$ 是 $f(t)=\sqrt t/2$ 的最佳 $s$ 次一致逼近，误差记为 $e=e_j$，最高系数 $\beta=\beta_j$。由交错定理，至少有 $s+2$ 个交错接触点。由于 $f^{(s+1)}$ 在开区间恒不为零，$(f-p_s)'$ 至多有 $s$ 个内零点。因此接触点恰有 $s+2$ 个，包含两端。若 $\beta=0$，则 $(f-p_s)^{(s)}=f^{(s)}$ 恒不为零，$(f-p_s)'$ 至多有 $s-1$ 个内零点，矛盾。

令接触点为 $t_0<\cdots<t_{s+1}$，取带符号权重 $w_i=1/\prod_{r\ne i}(t_i-t_r)$。由拉格朗日插值的最高系数，$\sum_i w_i t_i^l=0$ 对 $0\le l\le s$ 成立。定向并把正负部各归一化，得到两概率律，在同一低阶矩、同一 $z_0=M_j$ 处给出 $v_0\pm e$。两组权重均严格为正。

在每一组内，允许各原子的质量变化，并允许内部原子位置变化，端点位置固定。每组共有 $s+1$ 个自由量，所映射的是包含总质量的 $0,\ldots,s$ 阶 $t$ 矩。若该映射的 Jacobian 有非零左零向量，对应的至多 $s$ 次多项式须在每个原子为零，且在每个内部原子导数也为零，总重数至少 $s+1$，矛盾。逆函数定理给出两条局部曲线，只变最后的 $z=M_j$，其他矩固定。内部接触点处逼近误差的导数为零，且权重和不变。因此两条曲线上的可行价值满足

$$
V_\pm(z)=v_0\pm e+\beta(z-z_0)+O((z-z_0)^2).
$$

假设该低阶矩纤维上绝对损失的极小极大风险为 $e$。可以取到一个达到该界的确定性估计 $T$。具体地，先对随机化取条件均值并截断到 $[0,a/2]$，再在 $L^\infty(N(z_0,\sigma^2))$ 的弱星紧闭球上最小化。每个状态的风险是所有 $|b|\le1$ 的 $\mathbb E_z[b(Y)(T(Y)-V)]$ 的上确界，因正态密度比可积而弱星下半连续。

在 $z_0$，两端绝对误差之和迫使 $T\in[v_0-e,v_0+e]$ 几乎处处。写 $m(z)=\mathbb E_z T$。由两条曲线和 Jensen 不等式，$V_+(z)-e\le m(z)\le V_-(z)+e$，从而 $m'(z_0)=\beta$。高斯得分给出

$$
|\beta|
=\left|\mathbb E_{z_0}\frac{(T-v_0)(Y-z_0)}{\sigma^2}\right|
\le \frac{2e\phi(0)}{\sigma}.
$$

在定价平台起点 $\sigma_* = 2e\phi(0)/|\beta|$，等号强迫 $T=v_0+e\,\mathrm{sign}(\beta(Y-z_0))$ 几乎处处。取足够近且不同的 $z$，两曲线之间的混合可实现 $V=v_0-(e/2)\,\mathrm{sign}(\beta(z-z_0))$。该规则此时的绝对误差期望为

$$
e+\frac e2\left(2\Phi(|z-z_0|/\sigma_*)-1\right)>e,
$$

矛盾。故在 $\sigma=\sigma_*$ 估值仍严格高于 $e$。$\sigma>\sigma_*$ 已直接违背导数界。因截断损失有界，任意两个正噪声水平的风险差由相应正态律的总变差一致控制，这对极小极大风险也成立。于是对于 $\lambda_*=1/(I_j\sigma_*^2)$，存在 $\epsilon_j>0$，使 $[\lambda_*,\lambda_*+\epsilon_j]$ 上定价风险已为 $e_j/2$，估值风险仍严格高于 $e_j$。

## 先例对原创性主张的限制

- [Kohavi 1995 年博士论文，印刷页 48，式 (3.8)](https://ai.stanford.edu/~ronnyk/teza.pdf#page=69)已给出偶数多数决的留一法在非平局取多数比例、平局准确率为零的分解，文中计算的是公平标签模型。[Barnes、Han 与 Özgür，第 5 页引理 1](https://jmlr.org/papers/volume21/19-737/19-737.pdf#page=5)已把量化信息写成条件得分二次矩。可区分的部分是同一位必须履行行动职责，和保留表一起实现校准，并能对所有合格编码器求出首项。
- [Yata，定理 1](https://arxiv.org/pdf/2111.04926#page=21)已有高斯后悔的模、阈值及补噪声规则。稿件把任意价格下的风险统一到半差集，再处理绝对估值何时严格未达平台。不能单独认领一般的高斯随机化原理。
- [Lin，第 2.3 节](https://arxiv.org/pdf/1507.00678#page=9)已有交换序列逐尺寸部分和同律的不同先验。[Cuesta-Albertos、Fraiman 与 Ransford，定理 3.1、3.5](https://personales.unican.es/cuestaj/CramerWold.pdf#page=3)和 [Lim 与 Zhang，定理 2.2](https://arxiv.org/pdf/2611.41688#page=5)分别覆盖投影判据及光滑反例。[Blomenhofer 与 Casarotti，定理 1.1](https://arxiv.org/pdf/2312.12335#page=2)提供此处的通用秩区间。以上都不可算作新的抽象定理。
- [Dukhovny 与 Marichal，式 (19)](https://arxiv.org/pdf/0809.1332#page=11)已写出 $M$ 个部件中至少 $h$ 个正常的可靠性函数的 Möbius 系数，含这里边际槽的满阶系数。[Falk 与 Stupfler，引理 1.1](https://arxiv.org/pdf/1603.02575#page=2)从所有正权重下的期望最大值恢复非负向量分布。本稿更可辨识的主张是指定一个定额价值，对给定关联表实验，缺失方向就能改动它，且可同时保护有限条原始行的似然。

检索覆盖公开文献及 arXiv 全文线索，重点核对直接相邻的证明步骤。未见上述组合结论已原样得到。这个判断不构成首创证明。

## 附录二　独立有限核验

审阅开始时仓库基线为 `e1f4e35`。当时未提交的 `scalar / critical / plateau / online / bit / efficient / snapshots / scope` 八份 TeX 的 SHA-256 前 12 位依次为 `5237890bc23e / b01c4548e7e7 / 7579e1b432e0 / f79343d17c17 / daeba3c1337d / 79601e9241d1 / ceea7c795a3e / 6931e20aca1e`。随后回读了临界条件、增长阶首项、平局、联合精度及子立方体下界的修订。下列程序完全枚举离散样本空间，无真实数据、训练或留出划分。参数点随机数只用来寻找非零整数子式，固定种子。

- 对 $k=5$，$p=1,\ldots,9$，一表在下列测试点达到的秩为 $2,4,8,16,32,64,79,92,106$。取 $D=1+p+k+\binom{p+k}2$，$L=\lceil2^p/D\rceil$，全部达到满行秩。模素数 $65521$ 的满秩证书证明对应整数子式非零。省略公因子和用对数导数只作非零缩放。结合参数计数下界，**这九个 $L_*$ 依次为 $1,1,1,1,1,1,2,3,5$**。不推断所有规模都恰好取整。
- 对 $k=5$，$n=2,4$，分别枚举 528、52,360 个行多重集，按排列数加权覆盖 1,024、1,048,576 个有序样本。给定 $z=\sum_iR_i$，各有序样本等权。所有 15 个分割对表内平局符号的校准都通过，所有 225 个有序分割对满足 $\mathbb E[n^2 T_\pi T_{\pi'}\mid z]=n^\ell+2^{\ell-1}(z^2-n)$。另对 $2\le M\le32$ 的每个槽位验证两条交错和系数。

在仓库根目录将下方 Python 代码块原样保存到 `/tmp/valuation_review_2.py` 后运行。实测 Python 3.12.16，NumPy 2.5.5，`uv.lock` 哈希前缀 `fbc425c3b208`。脚本 SHA-256 为 `9f0318dfd4f4127b1405f3aeb1ae547f2e7171b8e6342c1c72071f0a55cae438`。末行输出 `all checks passed`。

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 UV_CACHE_DIR=/tmp/uv-par2 uv run --locked --offline python /tmp/valuation_review_2.py
```

```python
from itertools import combinations, combinations_with_replacement as multisets, product
from collections import Counter
from math import factorial as fact, comb, prod, isqrt
from random import Random
import numpy as np

def rank(M):
    n,m=M.shape
    row=0
    for j in range(m):
        candidates=np.flatnonzero(M[row:,j])
        if not len(candidates):
            continue
        z=row+candidates[0]
        M[[row,z]]=M[[z,row]]
        M[row,j:]=M[row,j:]*pow(int(M[row,j]),-1,P)%P
        M[row+1:,j:]=(M[row+1:,j:]-M[row+1:,j,None]*M[row,j:])%P
        row+=1
        if row==n: break
    return row

P=65521
assert all(P % i for i in range(2,isqrt(P)+1))
k=5
for p in range(1,10):
    M=2**p
    d=p+k
    D=1+d+comb(d,2)
    L=(M+D-1)//D
    x=np.array(list(product((0,1),repeat=d)),dtype=np.int64)
    e=np.column_stack([np.ones(len(x),dtype=np.int64),x]+[x[:,i]*x[:,j] for i,j in combinations(range(d),2)])
    rng=Random(20261219+p)
    blocks=[]
    for _ in range(L):
        a=np.prod(2*x[:,p:]-1,axis=1)
        for col in e[:,1:].T:
            a=a*np.where(col,rng.randrange(1,P),1)%P
        J=(a[:,None]*e).reshape(M,2**k,D).sum(1)%P
        blocks.append(J)
    r1=rank(blocks[0].copy())
    rL=rank(np.column_stack(blocks))
    print('k, p, D, L, r1, rL:',k,p,D,L,r1,rL)
    assert rL==M

def partitions(indices):
    if not indices:
        yield ()
        return
    a,*remaining=indices
    if len(indices)%2:
        for r in partitions(remaining):
            yield ((a,),)+r
    for b in remaining:
        for r in partitions([i for i in remaining if i!=b]):
            yield ((a,b),)+r

def components(left,right):
    groups=[{i} for i in range(k)]
    for edge in left+right:
        merged=set().union(*(groups[i] for i in edge))
        for i in merged:
            groups[i]=merged
    return len({frozenset(g) for g in groups})

parts=list(partitions(list(range(k))))
assert len(parts)==15
X=np.array(list(product((-1,1),repeat=k)),dtype=np.int64)
R=np.prod(X,axis=1)
F=np.array([[np.prod(X[:,b],axis=1) for b in pi] for pi in parts]).transpose(2,0,1)
nc=np.array([[components(pi,pj) for pi in parts] for pj in parts])
for n in (2,4):
    seq=np.array(list(multisets(range(2**k),n)))
    weight=np.array([fact(n)//prod(fact(m) for m in Counter(ids).values()) for ids in seq])
    assert weight.sum()==(2**k)**n
    total=R[seq].sum(1)
    U=X[seq,0].prod(1)
    S=np.where(total,np.sign(total),U)
    T=F[seq].sum(1).prod(2)
    for z in range(-n,n+1,2):
        w=weight*(total==z)
        audit=(w*S)@(T-n*U[:,None])
        assert np.all(audit==w.sum()*(abs(z)-n*(z==0)))
        cross=T.T@(T*w[:,None])
        assert np.array_equal(cross,w.sum()*(n**nc+2**(nc-1)*(z*z-n)))
    print('n, multisets, sequences:',n,len(seq),weight.sum())

for M in range(2,33):
    for h in range(1,M+1):
        coeff=[(-1)**(M-j)*comb(M,j) for j in range(M+1)]
        assert sum(c*min(h,j) for j,c in enumerate(coeff))==(-1)**(M-h)*comb(M-2,h-1)
        assert sum(coeff[h:])==(-1)**(M-h)*comb(M-1,h-1)
print('all checks passed')
```
