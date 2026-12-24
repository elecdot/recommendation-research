# 一个 Pauli 符号的检验成本，第二次独立复核

2026-12-25 · [原笔记](pauli.md) · [首轮复核，式 (1)–(18)](referee-pauli.md) · [主稿](paper.tex)

## 判断

我按每份独立副本只报告一个已选效应对的二值结果、每批看到任何结果前定好全批测量、每条路径有硬预算、两类错误分别受限来复核。随机选择对检验者可见，待测态在随机选择前固定。用 $D_{\rm tr}=\|\tau-\omega\|_1/2$。以下是我对本地推导的判断。

- **原 Pauli 字典。** 式 (1)–(7) 足以支持任意 $0<\delta\le1/4$ 的量级。取 $M=d^2-1$，$H=\log(1/\delta)$，$u=\max(1,M/H)$，$J_R(u)=\Lambda_1(u)\Lambda_R(u)$。预算为 $\Theta(MH J_R(u)/\epsilon^2)$。原笔记的 $H\le M^{1/25}$ 是旧证明的适用范围。
- **固定补充集合。** 式 (8)–(18) 的常数错误率上下界通过复核。$L$ 限制事先备好的补充选项数，测量表仍可随机。若每次运行允许重新随机生成补充设置，常数个独立 Haar 设置就能达到一批 $O(M/\epsilon^2)$，见下文。这个量词不能省。
- **需要改写的先例判断。** 单个隐藏方向的 $\Omega(M/\epsilon^2)$ 下界对任意反馈仍成立。但在这族备择上，允许反馈本身确实节省一个对数，下面给出反例计算。Yu 期刊版的精确下界仍未核实。
- **另列的证明修补。** 检查 (8) 对增长的 $H$ 是否失效时，我得到一个覆盖同一测量模型全部置信度的论证。关键是让 (16) 的代价依赖 $\log u$，同时约束物理扰动的均值和方差。该段是本轮新推导，尚未经过第二人复核。前两项判断不依赖该段。

原笔记和首轮复核取 $n\ge1$，$d=2^n$，$0<\epsilon\le1/64$。三种最坏情形包括检验最大混合态、给定任意已知态且对参考态取最坏情形、检验两个未知态且两侧副本相加。下界固定一侧为 $I/d$，不据此对每个给定参考态作同一断言。复核时两份笔记的 SHA-256 前 16 位分别为 ae7d7456c9d6832c 和 77b21a662647c0f8，以下式号均按后者。没有使用应用数据。

## 从经典主稿到式 (7)

### 上界、轮数和停止时刻

[筛选](screens.tex)和[高置信度](confidence.tex)可直接用于均值 $\operatorname{Tr}(P_i(\tau-\omega))/2$ 的独立符号。若 $\omega$ 已知，可在经典端模拟那一侧。Pauli 正交性给出 $\sum_i v_i^2\ge\epsilon^2$。在上界取 $\rho=\epsilon^2/M$，每次抽取哪一侧也可在批前决定。

我特别检查了 $H$ 接近 $M$ 的情形。设 $h=\min(M,\lceil H\rceil)$。当 $h<M$，并行重复的筛选只需覆盖平方偏差到 $w=M\rho/h$。若 $F^2\le w$ 的部分对平均值贡献不足 $\rho/2$，则最大的 $h$ 项之和至少 $M\rho/2$。确实，超过 $w$ 的项数若多于 $h$，前 $h$ 项之和已超过 $hw$，若不多于 $h$，这些项全在前 $h$ 中。若 $h=M$ 则直接用全名单。全名单额外试验每个坐标 $O(H\log(eM/h)/(M\rho))$ 次，所有 $h$ 元子集的平方误差上界同时成立，所需并界损失至多 $h\log(eM/h)$。三角不等式下，备择的经验平方和至少 $M\rho(\sqrt{1/2}-\sqrt{1/32})^2>M\rho/8$。全部额外测量可并入第一批。筛选超预算即拒绝，只需控制零假设下的超支概率。

[停时引理](stopping.tex)的漂移使用 $\eta=1/8<1/2$，大 $z=S_t^2/t$ 时的负项可同时支付 $\exp(\eta z)$ 和非负终值。条件化其它流及随机带后，每一流的批前深度和最终深度都是该流的停止时刻。计算带符号的似然时，对 $L^+$、$L^-$ 分别应用同一个 $S_t^2$ 界即可。这里允许累计计数依赖已见数据，无需把随机深度当成固定样本量。

在式 (1) 的大轮数情形，全整数尺度的调和权重和为 $\asymp\log u$。在[有限轮数证明](rounds.tex)中，到达末阈值必有首次越过某个批次阈值的时刻。批前已知本批是否越界，故可用批前的 $G$ 给事件计费。只要求事件包含在这类越界的并集中，因 $G$ 非负，多算越界不损害上界。二进制尺度数为 $\asymp\log u$。两套计算都在同一零假设下对所有尺度求和，选出的尺度与具体记录无关。

式 (2) 的似然触发项由停止二阶矩给出 $Ce^{Ca}\rho B/b$。可先选 $\alpha$ 使 $e^{Ca}/b=O(u^{-1/32})$，再定切换到停时证明的常数阈值。式 (3) 的终值方差由沿实际读取顺序的可预测增量计算。$p^2 b^2 B/k=O(HJ_R(u)p b^2)=o(H)$，$Mp^2 b^2/H\le u^{-5/24}$。两项都对 $\epsilon$ 极小和 $H$ 变化一致。

### 似然与物理态

1. **式 (4)–(5)。** 每次坐标和增量幅度在读数前确定，扣除的高斯方差也在读数前确定。令 $z$ 为该步幅度，方差 $\pi z^2/2$ 的高斯变量给定符号后的均值为 $\pm z$。把它与扣款后剩余的独立高斯量相加，对凸函数作条件 Jensen，即得原文超鞅，终值再作一次 Jensen。该论证允许不同坐标的终值依赖。收缩时取使 $U_+,U_-$ 达到上确界的两个索引并交换顺序，用 $|\tanh x-\tanh y|\le |x-y|$ 得到和的比较。再用最大值的比较即得指数矩的比较。网点的方差为 $d-1$，因为 $\sum_i(v^*P_i v)^2=d\operatorname{Tr}((vv^*)^2)-1$。网的对数大小为 $O(d)$，故算子范数的界是 $O(d)$。半径并界后系数比为 $O(\sqrt p\, b\sqrt{1+\log u})=o(1)$。
2. **式 (6)。** 固定记录以后，限制 $F$ 上的原始系数都为零，给出的确是先验混合的一部分。对数的一阶项恰为 $p\sum_i(G_i-1)-A$，二阶和的绝对值至多 $CMp^2b^2$。这里没有以调度结果为条件重新生成先验。
3. **式 (7)。** 对 $i\notin F$，$k>1$ 保证三种结果均有正概率。优化边缘相对熵时，取非零概率 $q_i/2$、符号等分是严格可行点。固定非零概率再倾斜两个符号，得到原文的分段式。若 $s\le1$，则 $\theta_i t\ge0$ 且 $-\log(1-q_i+q_i s)\le-\log(1-q_i\theta_i t)$。若 $s\ge1$ 且 $\theta_i t<0$，则 $\log s\ge t^2/2-\theta_i t-(\theta_i t)^2/2\ge-\theta_i t$。其余情形直接成立。因此两处对偶都可用更精确的 $\phi_i\le q_i\theta_i t+C(q_i\theta_i)^2$。补回 $F$ 的代价至多 $A$。
4. **合法备择。** 写 $r_i=Q(U_i\ne0)$。$\sum(q_i-r_i)\le\sqrt{2\sum q_i\,\mathrm{KL}(Q\|\Pi)}=o(Mp)$，因为 $Mp/H\ge u^{1/5}$。中心化以后才应用 [Brailovskaya 与 van Handel，式 (2.2)–(2.6)、推论 2.17](https://web.math.princeton.edu/~rvan/tuniv240625.pdf#page=15)。以 $\sqrt{Mp}$ 归一化，四个余项分别至多常数倍的 $(db/M)^{1/4}\log^{3/4}d$、$(db/M)^{1/2}\sqrt{\log d}$、$(Mp)^{-1/6}\log^{2/3}d$ 和 $(Mp)^{-1/2}\log d$。它们一致趋零。固定事件 $E$ 上的迹距离至少 $\sqrt{128}\epsilon/8$。用 $\mathrm{KL}(Q\|\Pi)$ 向 $\Pi(E)$ 传递时，熵余项 $h_2(Q(E))=o(1)$，即使 $H$ 有界也可忽略。最后积分的是原先验在 $E$ 上的未归一化质量。$0.7\exp(-(0.04+o(1))H)>e^{-H}$ 对 $H\ge\log4$ 成立。

旧笔记另走 [Chen 等，式 (2) 与定理 III.1](https://arxiv.org/pdf/2302.03394v1#page=5)。当 $m\le2M^{1/3}$，从有放回模型改为无重复且不含恒等的模型，坏事件概率至多除以 $1-O(M^{-1/3})$。较高置信度那一段直接用独立增量，最慢余项是 $M^{-1/30+2/75}=M^{-1/150}$。只用 $1-o(1)$ 的合法性不能直接支付 $H$ 的信息代价，式 (6)–(7) 解决的正是这一点。

给定 $\lambda_{\min}(\omega)\ge34\epsilon/d$ 时，筛掉 $|\mu_i|>2/3$ 后至少保留 $M/4$ 个方向，按 $1/3$ 混合的扰动范数上界 $3\sqrt{128}\epsilon/d$ 足够。一般正交效应对的对偶基 $B_i=A_i/c_i$ 满足 $\operatorname{Tr}(A_iB_j)=d\mathbf1_{i=j}$，网点方差至多 $(d-1)/\gamma$，指定的 $\epsilon\le\gamma^2/64$ 也足够。稀疏补充情形的模拟只需要 $K^2<J_R(u)$ 时的尺度检查，最小 $k\gtrsim u^{1/5}/\log^2 u$ 仍发散。纯稳定子态的单批检验与 [Pallister、Linden、Montanaro，附录 D](https://arxiv.org/pdf/1709.03353#page=17) 的验证设计一致，纯态对的张量积迹距离给出的反向界为 $B\ge\log(1/[4\delta(1-\delta)])/[-\log(1-\epsilon^2)]\gtrsim H/\epsilon^2$。

## 复核式 (8)–(18)

### 固定集合的上界

对随机平衡投影差 $A$，设 $F=\operatorname{Tr}(AX)$、$\|X\|_{\rm HS}=1$、$\operatorname{Tr}X=0$。由共轭不变性和对角化，方差是无迹子空间上的标量，取迹得 $d/M$。沿全部归一化 Pauli 的共轭曲线求二阶导，得到
$$
  2d\,\varphi'(\lambda)
  =\lambda\,\mathbb E e^{\lambda F}\|i[A,X]\|_{\rm HS}^2
  \le 4\lambda\,\varphi(\lambda),\qquad\lambda>0 .
$$
归一化随机行的指数矩因而至多 $e^{\lambda^2 M/d^2}$。这既给所有固定单位向量统一的四阶矩，也给平方读数统一的指数矩。单一方向上命中常数信号的概率有正的绝对下界。若每次运行可重新抽 Haar 设置，重复常数个设置、每个测 $O(M/\epsilon^2)$ 份即可。式 (8) 的下界须排除此种随机生成补充集合的权限。允许检验者从事先固定的集合中随机抽表则没有问题。

写 $D=\log(eM/L)$，$s=\lfloor c_0L/D\rfloor$。当 $s\ge1$ 时
$$
 c_0L/2\le s\log(eM/s)\le
 c_0L\left(1+\frac{\log(D/c_0)}{D}\right).
$$
上端系数可任意小，足以同时支付稀疏球面的网和支持集的并界。下端为固定正常数倍的 $L$，足以对所有尾块用 $k\log(eM/k)\gtrsim L$。两处常数用途不同。若 $s=0$，$M<Q\log(eQ)/c_0$，故连一批的 $\Lambda_1(M)^2$ 也至多是 $Q$ 的常数倍。

头部二范数至少 $1/2$ 时，若补充设置未命中足够比例，尾部须在至少常数比例的行上抵消头部的常数量级读数。头部二范数较小时，尾部本身的二范数有常数下界。两种情形都推出 (9)。按从大到小的绝对值排序，$\sum_k(k/M)^{1/4}=O(1)$ 给出某个尺度至少 $k$ 个坐标超过原阈值。这里 $k$ 从 $s$ 倍增，未要求 $s$ 为二的幂。每一尺度的误报并界开销为 $O(\gamma(k/M)^2)$，预算开销正比于 $\sqrt{k/M}\log^2(eM/k)$，两个序列的和均一致有界。全部分配可以一批决定。这里证明了存在一个可行集合，未给定有效求出或认证该集合的算法。

### 固定集合的下界

**零假设和投影。** 单次任意二值效应下，$y_i=x+2\epsilon b_i$ 给出 $y_i(1-y_i)\ge(1-2\epsilon)^2 x(1-x)$。故反向相对熵求和最多 $4\epsilon^2/(1-2\epsilon)^2$，链式法则仍对任意反馈成立。这给出 $MH/\epsilon^2$ 的基准。式 (10) 去掉期望深度大的坐标后，$P$ 是保留坐标空间中的实正交投影，$\sum_j P_{ji}^2=h_i$，所以 $\sum_jw_j=2\sum_i h_i T_i$。式 (11) 在所有补充效应上的信号确实为零。截断只是虚拟实验的定义，补充效应和未保留的原坐标始终按零假设模拟。

写 $C=I-P$，$B_j=\sum_i C_{ij}P_i$。有 $\sum_j B_j^2\preceq NI$，$\max_j\|B_j\|_{\rm op}\le\sqrt d$，且向量化后的 Gram 矩阵是 $dC$。因此推论 2.17 的增量上界与标准差标度之比至多 $\sqrt{d/(Np)}=O(M^{-1/8})$。二次型的对角方差至多 $Np$，非对角至多 $2p^2\|C\|_{\rm HS}^2$。还可用更直接的免截断检查。以 $1-o(1)$ 的概率 $\|U\|_2^2\le2Np$，于是 $\|CU\|_\infty/\sqrt k\le\sqrt{2Np/k}=16\epsilon\le1/4$。

**式 (12)–(14)。** 对每个 $j$ 都有独立定义的全局停止时刻。记 $T_{i|j}$ 为截至 $j$ 停止时看过的第 $i$ 个流读数数目，故 $T_{j|j}=T_j^*$。一般不能把 $T_{i|j}$ 写成 $T_i^*$。我建议明写这个双下标。以下四处均核对过。

1. 大轮数时，$\sqrt{t}$ 或 $|S_{jt}|$ 首次达到 $\sqrt k$ 使终端 $G_j\le e^2$。逐路径求和后由 Doob 得 $\mathbb E_0\max_{t\le T_j}S_{jt}^2\le4\mathbb E_0 T_j$。另一个触发和 $V_0$ 每尺度共付 $O(\rho B/Q)$。
2. 有限轮数时，设 $I_{jr}$ 表示本批任何新停止判断以前仍在继续。逐路径
   $$
   \mathbf1_{\text{权重触发}}+w_j^*/k
       \le2\sum_r I_{jr}\min(1,\Delta w_{jr}/k).
   $$
   即使批中触发似然停止，当批实际支付的权重也不超过计划支付的权重。右侧乘以终端 $G_j$ 后再条件化，$I_{jr}\Delta w_{jr}$ 在批前已知，故可换为批前的似然。这给出 (13)。
3. 对 (13) 的中心化部分，使用同一条未改动的零假设路径，对二进制尺度先求和，再在流和批次上用 Cauchy–Schwarz。两因子平方分别至多 $CRB$ 和 $4B/Q$。$D_0=\log M$ 时，$e^{Ca_{R-1}}\sqrt{R\Lambda_R(M)/D_0}$ 有界，因 $a_{R-1}=\alpha\log D_0$ 且 $R,\Lambda_R(M)=O(\log D_0)$。$R=1$ 没有该项。
4. 用 $L_j^\pm$ 换测度，只有流 $j$ 在停止前多出漂移。$Z_j^*$ 的漂移为 $\pm h_j T_j^*/k$，平方至多 $w_j^*/k$，中心鞅的可预测二次变差至多 $\sum_i P_{ji}^2T_{i|j}/k\le w_j^*/k$。故 $\mathbb E_0 W_0=p\sum_j\mathbb E_0[G_j h_jT_j^*/k]$，同时 $\mathbb E_0 V_1\le 4\mathbb E_0 V_0$。

**式 (15)–(18)。** 式 (15) 的展开还有 $|F|p^2$。在 $G_j<1/2$ 上由 $4p^2(G_j-1)^2$ 支付，在其余坐标由 $2pG_j$ 支付。这一步最好显式补入。$D_0'$ 与 $(B_0')^2$ 的期望来自逐步正交的鞅增量，量级是 $p^2b^2 B/k$，若换成 $Np^2b^2$ 则证明失败。式 (16) 使用 $\ell_1$ 对偶和 $\operatorname{Var}((Pg)_i)\le1$，$\kappa=Cpb\log M$ 在常数置信度下足够。标量二阶余项必须用 $(q_j\theta_j)^2$，上文已验证。

在 (17) 内，$|v|\le1/4$ 时余项用 $u^2|v|\le(u^4+v^2)/2$。其余情形左侧至少 $\log(2/5)$，右侧至多 $5|v|/4-Cv^2$，可取 $C$ 足够大。式 (18) 的负交叉项中，$h_i\operatorname{Var}_\nu U_i$ 非负，仅需支付 $|m_i(Pm)_i|$。对线性项，设 $\eta_j$ 为非零时的符号均值，$r_j$ 为 $\nu$ 的非零概率，则
$$
 |r_j\eta_j-q_j\theta_j|^2
 \le2(q_j-r_j)^2+2r_j^2|\eta_j-\theta_j|^2
 \le4q_j\,\mathrm{KL}(\nu_j\|\Pi_j).
$$
最后一步用 $r_j\le q_j$、二元熵二阶界和条件符号的 Pinsker。$F$ 上 $m_j=0$，其它坐标才可用完整记录代替停止得分。补回 $F$ 最多支付 $\sqrt{A V_1}$。在坏记录上，用 $W_0^2\le2Npb\,V_1$ 和 $-\log\mathcal L\le 2Np$ 后才能对有符号的 $W_0$ 取期望。由此得到 (8) 所需的矛盾。

## 同一补充集合证明在高置信度下的压力测试与修补

**本次推导，待独立复核。** 上述复核留下一个具体问题。若直接把 (8) 的硬预算乘以 $H$，原先验的物理失败概率未必小于 $\delta$，而 (16) 的 $\log M$ 也可能比 $\log u$ 大任意多。下面给出对这两处的修补。我得到的联合表达式是
$$
 \Theta\!\left(\frac{MH}{\epsilon^2}\,
      \min\!\left\{J_R(u),\,M/L\right\}\right)
 \qquad(1\le L\le M).
 \tag{A}
$$
上界分别用式 (1) 前的原字典上界和并行重复 $O(H)$ 次的一批补充检验，所有重复共用同一个预先固定的集合。下界中 $u$ 有界或 $Q=M/L<16$ 时任意二结果的基准已经足够。

### 改变尺度，保留原停时

设 $u=M/H\to\infty$，$Q\ge16$，$J=\min\{J_R(u),Q\}$。沿用 (10)–(18) 的 $N\in[M/2,M]$、$P$、$h_j$、$C=I-P$、$B_j=\sum_i C_{ij}P_i$ 和 $\rho=16\epsilon^2/N$。以下用 $C_*$ 等表示与投影 $C$ 无关的绝对常数。反设 $\rho B\le cHJ$。改用
$$
 u^{-1/4}\le p=8\rho k\le u^{-1/8},\qquad b=u^{1/64},
 \qquad k\ \text{为二的整数次幂}.
$$
尺度数 $\asymp\log u$，$k\gtrsim M^{3/4}$，$Np\gtrsim M^{3/4}$，$Np/H\ge u^{3/4}/2$。沿用 (12)–(14) 的停止规则，所有批次阈值中的 $M$ 改为 $u$，得某个事先固定的尺度满足
$$
 \mathbb E_0(A+V_0+V_1)\le C_*cH+o(H),\qquad
 \mathbb E_0 W_0\le\mathbb E_0V_0,\qquad
 \mathbb E_0(D_0'+(B_0')^2)=o(H).
 \tag{B}
$$
具体地，越界成本对尺度取平均为 $O(\rho B/J_R(u))$，权重本身为 $O(\rho B/Q)$，似然阈值为 $O(e^{C_*\alpha\log u}\rho B/b)=o(H)$。当 $R\ge2$ 且 $\Lambda_R(u)$ 超过切换常数时，式 (13) 的中心化余项以 $D_0=\log u$ 作同一算术几何均值估计。最后一项由 $p^2b^2B/k=O(HJ p b^2)=o(H)$ 得到。停止之前每个坐标的 $G_j-1,D_j$ 都只在自身流更新，二者的逐坐标可预测平方和各至多 $V=C_*b^2\log u$。

### 改写 (16)，让两种均值同时受控

固定记录，用 $F$ 上归零的未投影后验 $\Pi$。设 $a_j(W)=\operatorname{Tr}(WB_j)$，$t_0=\sqrt{Np}/2$，$\kappa=K p b\log u$，其中 $K$ 为足够大的绝对常数。定义非负量
$$
 \mathcal D=\sup_{w\in\mathbb R^N,\, W=W^*}
 \left\{p\sum_jD_j\tanh\big((Pw)_j+a_j(W)\big)
           -\kappa\|w\|_1-t_0\|W\|_1\right\}.
$$
向量的一范数和矩阵的迹范数分别与最大坐标和算子范数对偶。按式 (7)、(16) 推导，同时加入两项约束。存在乘积边缘 $\nu$，写 $m_j=\mathbb E_\nu U_j$、$r_j=\nu_j(U_j\ne0)$，满足
$$
 \begin{split}
   &r_j\le q_j,\qquad \|Pm\|_\infty\le\kappa,\qquad
               \left\|\sum_jm_jB_j\right\|_{\rm op}\le t_0,\\
   &\mathrm{KL}(\nu\|\Pi)\le A+C_*D_0'+\mathcal D .
 \end{split}
 \tag{C}
$$
两项约束对称零均值时同时严格成立。标量对偶的输入现在是 $(Pw)_j+a_j(W)$，其余误差仍是 $C_*D_0'$ 和补回 $F$ 的 $A$。以下只需 $\mathbb E_0\mathcal D=o(H)$，无需对其作 $M^{-5}$ 的尾界。

**控制对偶余项。** 由 $|D_j|\le2b$，上确界可先限制在 $\|w\|_1\le N$、$\|W\|_1\le 4b\sqrt{Np}$。任一限制以外的惩罚已超过 $2pbN$。在这个固定范围内，上确界对 $D$ 是凸函数，故可用 (5) 换为 $\sigma_g g$，其中 $\sigma_g=\sqrt{\pi V/2}$，$g$ 为标准实高斯向量。后续仍用受限的高斯上确界。

把 $w$ 中绝对值大于 $u^4$ 的坐标单独取出，至多 $s=\lfloor N/u^4\rfloor$ 个，向零截到网距 $u^{-2}$ 的倍数，记网点为 $z$。非零整数倍数的绝对值之和至多 $Nu^2$，网的大小满足
$$
 |\mathcal Z|\le 1+\sum_{r=1}^s{N\choose r}2^r{\lfloor Nu^2\rfloor\choose r},
 \qquad \log|\mathcal Z|\le C_*N u^{-4}\log u .
$$
当 $s=0$ 只有零网点。否则用 $r\log(eN/r)$ 在 $r\le N$ 单调、$s\le N/u^4$。由 $P$ 的收缩性和 $\tanh$ 的 Lipschitz 性，舍入导致期望增加至多 $p\sigma_g\sqrt N u^{-2}\mathbb E\|g\|_2=o(H)$。丢掉大坐标的惩罚，把其余部分放宽到整个 $\|v\|_\infty\le u^4$。每个 $z$ 只需控制
$$
 f_z(g)=
 \sup_{\|v\|_\infty\le u^4,\,\|W\|_1\le4b\sqrt{Np}}
 \left\{p\sigma_g\sum_j g_j
     \tanh\big((Pz)_j+(Pv)_j+a_j(W)\big)
         -\kappa\|v\|_1-t_0\|W\|_1\right\}.
$$

每个 $f_z$ 关于 $g$ 的 Lipschitz 常数至多 $p\sigma_g\sqrt N$，这里必须在收缩 $\tanh$ **之前**使用有界性。高斯最大值的不等式给出
$$
 \mathbb E\max_z f_z(g)
 \le\max_z\mathbb E f_z(g)+C_*p\sigma_g\sqrt{N\log|\mathcal Z|}
 \le\max_z\mathbb E f_z(g)+o(H).
$$
可直接证明所用不等式。对 Lipschitz 常数为 $a$ 的光滑函数 $f$，用独立 $g'$ 和 $g_\theta=g\sin\theta+g'\cos\theta$，$0\le\theta\le\pi/2$。先用 Jensen 将 $f(g)-\mathbb Ef(g)$ 的指数矩上界为 $f(g)-f(g')$ 的指数矩，再对沿曲线的导数积分使用 Jensen。每个 $\theta$ 的导向量独立于 $g_\theta$ 且为标准高斯，故指数矩至多 $\exp(\pi^2\lambda^2a^2/8)$。光滑逼近保持 Lipschitz 常数，求和并优化 $\lambda$ 即可。

对固定 $z$，先从每个坐标减去常数 $\tanh((Pz)_j)$，期望不变。剩余的逐坐标函数过原点且为 1-Lipschitz。用 (5) 后的两符号收缩论证，惩罚包含在其 $c_W$ 中，得到
$$
 \begin{split}
 \mathbb E f_z(g)\le {}&
  u^4\sum_i\mathbb E(p\sigma_g|(Pg)_i|-\kappa)_+\\
   &+4b\sqrt{Np}\,\mathbb E
     \left(p\sigma_g\left\|\sum_jg_jB_j\right\|_{\rm op}-t_0\right)_+ .
 \end{split}
$$
第一项至多 $C_*u^4 Np\sigma_g\exp(-c_*\kappa^2/(p\sigma_g)^2)=o(H)$，因为 $\operatorname{Var}((Pg)_i)\le1$ 且 $K$ 可先取大。第二项中，网点处的方差至多 $d-1$，因为 $C$ 收缩。故算子范数超过 $C_* d$ 的概率至多 $e^{-d}$。$p\sigma_g d/t_0\lesssim\sqrt p\, b\sqrt{\log u}=o(1)$，而算子范数二阶矩至多 $dN$，由 Cauchy–Schwarz 得第二项也为 $o(H)$。这证明
$$
                    \mathbb E_0\mathcal D=o(H).
 \tag{D}
$$

### 投影后方差也须检查

仅用 $q_j\le4pb$ 会把 $\sigma^2$ 估成 $O(Npb)$，无法保证正半定性。需要
$$
 \left\|\sum_j (G_j-1)B_j^2\right\|_{\rm op}=o_{P_0}(N).
 \tag{E}
$$
式 (5) 同样适用于 $G-1$。取凸函数为上式的算子范数，期望至多
$$
 \sigma_g\,\mathbb E\left\|\sum_j g_j B_j^2\right\|_{\rm op}
 \le C_*\sigma_g\sqrt{dN\log(2d)}=o(N).
$$
第二步可从高斯分部积分直接核对。写 $T=\sum_jg_jB_j^2$、$\psi(\lambda)=\mathbb E\operatorname{Tr}e^{\lambda T}$。对 $\lambda>0$，
$$
 \psi'(\lambda)=
 \lambda\sum_j\mathbb E\int_0^1
 \operatorname{Tr}(B_j^2 e^{t\lambda T}B_j^2 e^{(1-t)\lambda T})\,dt
 \le \lambda dN\,\psi(\lambda).
$$
在 $T$ 的特征基上对标量指数用凸性，每项积分至多 $\operatorname{Tr}(B_j^4 e^{\lambda T})$，且 $\sum B_j^4\preceq d\sum B_j^2\preceq dNI$。对 $T$ 和 $-T$ 同时用指数矩即得结论。

取好记录集 $\mathcal G$，要求 (E) 左端至多 $\eta_M N$，其中 $\eta_M\to0$ 取上面期望界除以 $N$ 后的平方根，另要求
$$
 A+D_0'+B_0'+\mathcal D\le H u^{1/4}.
$$
由 (B)、(D)、(E)，$P_0(\mathcal G)=1-o(1)$。在好记录上，$\sum_jq_j=(1+o(1))Np$，因为一阶误差至多 $B_0'+A$，分母误差至多 $C_*Np^2b^2=o(Np)$。由 (C) 及 $H u^{1/4}=o(Np)$，
$$
 \sum(q_j-r_j)=o(Np),\qquad
 \sum m_j^2\le(\max q_j)\sum q_j=o(Np).
$$
又 $\operatorname{Tr}(B_j^2)=d(1-h_j)$，故 (E) 和 $q_j\le pG_j/(1-p)$ 给出
$$
 \begin{split}
 \sum_j (1-h_j)r_j &\ge (N-\operatorname{rank}P)p-o(Np),\\
 \left\|\sum_j\operatorname{Var}_\nu(U_j)B_j^2\right\|_{\rm op}
 &\le(1+o(1))Np .
 \end{split}
$$
第一行下界可直接把 $pG_j$ 换为 $q_j$ 再换为 $r_j$，两次替换的绝对误差和至多 $A+C_*Np^2b^2+\sum(q_j-r_j)$。

重用同一个与记录无关的事件
$$
 \mathcal E=\{\|CU\|_2^2\ge3Np/4,\quad
      \|\sum_j U_j B_j\|_{\rm op}\le3\sqrt{Np},\quad
      \|U\|_2^2\le2Np\}.
$$
它保证式 (11) 合法、迹距离大于 $\epsilon$ 且无需截断。对每条好记录，$\nu(\mathcal E^c)\le C_* /(Np)$。理由如下。

- $\mathbb E_\nu\|CU\|_2^2=\|Cm\|_2^2+\sum_j(1-h_j)(r_j-m_j^2)\ge(7/8-o(1))Np$。把 $U=m+Y$ 代入，中心二次型的对角方差至多 $4\sum r_j$，非对角至多 $2\sum_{i,j} C_{ij}^2 r_i r_j\le2\sum r_j$，线性项的方差至多 $4\|m\|_2^2$。故总方差为 $O(Np)$。$\|U\|_2^2$ 是独立指示量之和，均值 $(1+o(1))Np$，方差至多均值。用 Chebyshev。
- 中心矩阵和的 $\sigma^2$ 已在上面控制，协方差范数至多 $4dpb$，增量算子范数至多 $2\sqrt d$。用推论 2.17 和 $3\log d$ 得算子范数至多 $(2+o(1))\sqrt{Np}$，失败概率至多 $4/d^2$。式 (C) 的均值项再加 $\sqrt{Np}/2$ 即可。

### 条件化以后重查式 (18)

在好记录上，将原混合似然限制到 $\mathcal E$，记为 $\mathcal L_{\mathcal E}$，不归一化。令 $\nu'=\nu(\cdot\mid\mathcal E)$，$\zeta=\nu(\mathcal E^c)$。由熵的链式法则，
$$
 \mathrm{KL}(\nu'\|\Pi)\le
       \frac{\mathrm{KL}(\nu\|\Pi)+h_2(\zeta)}{1-\zeta}.
$$
式 (18) 的 Jensen 步骤可对 $\mathbb E_\Pi[\mathbf1_{\mathcal E}R(U)]$ 使用 $\nu'$。$\nu'$ 通常不再是乘积概率，线性项和交叉项需要分开处理。

1. 先按原文用乘积概率 $\nu$，以 $W_0$ 加 $O(A+D_0'+\mathcal D+V_1)$ 控制线性项。$\sum_j U_j Z_j^*$ 在 $\nu$ 下的方差至多 $2V_1$，所以改成 $\nu'$ 后期望绝对变化至多 $\sqrt{2\zeta V_1}/(1-\zeta)$。$F$ 上仍为零。
2. 写 $S=\sum_i T_i\mathbb E_\nu v_i^2$，这里 $v_i=(PU)_i/\sqrt k$、$u_i=U_i/\sqrt k$。由 (C)，$S\le 2V_0+B\kappa^2/k=2V_0+o(H)$，因为 $Jpb^2\log^2u=o(1)$。条件化后至多乘 $1/(1-\zeta)$。
3. 原乘积概率下 $-\sum_iT_i\mathbb E_\nu u_i v_i\le 4Bpb\kappa/k=o(H)$。去除 $\mathcal E^c$ 的分子误差至多 $\sqrt{S B\zeta/k}$，由 Cauchy–Schwarz 与 $u_i^2\le1/k$。$B\zeta/k=O(HJ/(Np^2))=o(H)$，$B/k^2$ 也满足同一上界。故改用 $\nu'$ 后这两项的总上界为 $O(V_0)+o(H)$。

最后不能随意删掉坏记录上的 $W_0$。定义
$$
 \mathcal L^\dagger=
     \mathbf1_{\mathcal G}\mathcal L_{\mathcal E}
      +\mathbf1_{\mathcal G^c}\mathcal L .
$$
其关于 $P_0$ 的总质量至多为一。在好记录上用上述条件化界，在其余记录上直接用 (C) 和原来的乘积概率 $\nu$。于是所有记录上同时有
$$
 -\log\mathcal L^\dagger\le W_0+
 C_*(A+D_0'+B_0'+\mathcal D+V_0+V_1)+o(H).
$$
由 (B)、(D)，期望至多 $C_*cH+o(H)$。反过来，令 $\mathcal A$ 为接受且记录属于 $\mathcal G$ 的事件。$P_0(\mathcal A)=a\ge 1-\delta-o(1)$，而 $\mathcal L^\dagger$ 在 $\mathcal A$ 上的质量至多 $\delta$，因为这里仅积分事先固定的合法备择。对 $\mathcal A$ 及其补集分别用 Jensen 得
$$
 \mathbb E_0[-\log\mathcal L^\dagger]\ge a H-h_2(a)
 \ge (1/4-o(1))H ,
$$
最后一步利用 $H\ge\log4$。取 $c$ 足够小矛盾。这样既无需合法性失败概率小于 $\delta$，也无需用 $\log M$ 支付所有投影坐标的最大值。

## 先例核对与需要收窄的解读

**Yu 的二结果模型。** [2020 年预印本第 2–4 页](https://arxiv.org/pdf/2009.11518v1#page=2)已给出同一按下标查询两组二元分布的归约，公开稿使用完整迹范数。其第 3 页按代价求和得到四次对数，脚注还指出可改为任意 $3+\mu$ 次。第 4–5 页将单个方向隐藏在最大混合态附近。[2023 年期刊版](https://doi.org/10.1109/TIT.2023.3271206)的[作者摘要记录](https://www.researchgate.net/publication/370350999_Almost_Tight_Sample_Complexity_Analysis_of_Quantum_Identity_Testing_by_Pauli_Measurements)明确是每份一个比特，列出 $O(4^n\min\{n^4,n^3+\log^3(1/\epsilon)\}/\epsilon^2)$ 并说明 $O(4^n/\epsilon^2)$ 不够。[UTS 存档](https://opus.lib.uts.edu.au/handle/10453/175891)标注关闭访问。我没有读到发表版正文，无法核实其下界的对数次数、是否容许反馈或是否处理随维度改变的错误概率。不能用早期 arXiv 稿代替发表版。

**一个可直接排除的解读。** [早期稿第 5 页首句](https://arxiv.org/pdf/2009.11518v1#page=5)若只表示任意自适应程序也服从前一页的 $\Omega(M/\epsilon^2)$ 下界，基准散度计算足够。若解释成单个隐藏方向族的最优样本量不随反馈改变，则有以下反例。以下计算是本次复核所作。

令唯一备择方向 $i$ 未知，$\tau_i=(I+2\epsilon P_i)/d$。在一批下，固定随机种子后测量次数 $T_i$ 固定。设 $t=\log M/(8\epsilon^2)$，$B\le cM\log M/\epsilon^2$，则 $T_i>t$ 的比例至多 $8c$。对其余方向，备择似然比 $L_i$ 在零假设下相互独立且 $\mathbb E_0 L_i^2=(1+4\epsilon^2)^{T_i}\le\sqrt M$。因此均匀混合与零假设在给定种子下的总变差至多
$$
 \frac1{2M}\sum_{T_i>t}\mathbb E_0|L_i-1|
 +\frac12\sqrt{\operatorname{Var}_0
        \left(M^{-1}\sum_{T_i\le t}(L_i-1)\right)}
 \le 8c+\tfrac12 M^{-1/4}.
$$
对种子积分仍成立。取小 $c$ 即与两类错误各至多 $1/4$ 矛盾。每个方向读 $O(\log M/\epsilon^2)$ 次的最大值检验给匹配上界。允许逐次反馈时，直接对全部 $M$ 个方向运行[已知单尺度的筛选](screens.tex)，取 $a=4\epsilon^2$、筛选中的小参数为 $a/M$。零假设下的总期望为 $O(M/\epsilon^2)$，超过其足够大常数倍即拒绝，使预算逐路径成立。单次散度求和又给出同阶下界。因此这一族本身已有反馈收益，完整问题的额外困难是未知信号如何分布在多个方向上。

**最接近的其他模型。**

- [Liu、Acharya，§1.1–1.3，定理 1.1–1.3](https://arxiv.org/pdf/2408.17439#page=5)明确区分固定测量表、随机表与有反馈的选择。一般二结果随机非自适应检验为 $\Theta(d^2/\epsilon^2)$，固定表为 $\Theta(d^3/\epsilon^2)$。其 §1.2 将 Yu 的工作归为随机非自适应，仅能旁证该分类。这里一批允许随机表，式 (8) 中固定的是可供抽取的设置。
- [Acharya、Dharmavarapu、Liu、Yu，v4，定理 1.1–1.3 与推论 1.4](https://arxiv.org/pdf/2608.18839v4#page=3)给出整组 Pauli 基的上界、允许跨副本反馈的逐比特测量下界和一般 $k$ 结果的下界。其 [§2.1](https://arxiv.org/pdf/2608.18839v4#page=5)明确区分一份副本获知一个系数与获知同一基中多个相容系数。$k=2$ 的一般下界只覆盖这里的基准量级。
- [Xu Chen、Xue Ma，补充材料 §XV–XVI，式 (S52)–(S56)](https://arxiv.org/pdf/2611.33864#page=23)与本地证明有三处直接关联。式 (S52) 后有均方信号的分尺度重复检验。式 (S55) 用任意二值效应的归一化 Pauli 系数平方和至多一，再对统一零假设下的反向散度求和。尤其要补引[式 (S56) 后的有限编码器组下界](https://arxiv.org/pdf/2611.33864#page=25)，按预定 $k$ 个编码器的最大对角投影权重求和，得到 $\Omega(\max\{D^2,D^3/k\}/\epsilon^2)$。其任务是检验未知噪声信道，允许选择输入，编码器决定可选读出代数。这里保留全部原 Pauli，另加 $L$ 个固定二值设置，需控制投影后仍可从原坐标看到的信号。不能把有限设置、投影权重或反向散度求和单独作为优先权主张。
- [Gupta、He、O’Donnell，§1](https://arxiv.org/pdf/2506.11355#page=1)使用已知纯态目标和单比特局部测量，允许在同一副本内继续测量。[Fawzi、Oufkir、Salzmann](https://arxiv.org/pdf/2409.04189#page=1)的 Pauli 字符串二值读出与这里接近，目标是估计保真度。不能从那两个目标直接推出这里针对未知混合态的迹距离检验界。

## 仍待核实

最重要的文献缺口是 Yu 期刊版下界的原命题。式 (A) 的补充推导应另作独立审阅，尤其是带固定偏移的收缩、投影后的方差和条件化后的线性项。一般给定参考态的实例依赖复杂度、按稀疏度限制补充测量时的匹配设计、如何有效构造并验证固定集合均未由本次复核解决。所有预算只按副本数计，不支持有关线路深度、跨比特纠缠操作成本或实验运行时间的结论。
