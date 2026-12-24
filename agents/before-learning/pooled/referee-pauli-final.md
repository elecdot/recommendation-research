# 固定补充测量的高置信度下界复审

2026-12-25 · [原笔记](pauli.md) · [式 (1)–(18)](referee-pauli.md) · [式 (A)–(E)](review-pauli2.md)

## 结论和量词

**式 (A) 通过本次独立复核。** 我未找到推翻该式的错误。下文给出我复算时用的界，包括大坐标的网、两个同时施加的均值约束、条件化损失和有符号项。复算后另列两个推广和一个反例，均为本次推导。

设 $d=2^n$，$n\ge1$，$M=d^2-1$，$0<\epsilon\le1/64$，$0<\delta\le1/4$，$H=\log(1/\delta)$，$u=\max(1,M/H)$，$J_R(u)=\Lambda_1(u)\Lambda_R(u)$，迭代每次取自然对数后与 1 取大，$\Lambda_\infty=1$。以下每次仅返回一份独立副本的一个二值结果，迹距离用迹范数的一半。两类错误分别控制，预算逐路径控制，每一批的全部测量在看到该批任何结果前选好。允许检验者知道实际抽中的测量。

在全部原 Pauli 设置外，设计者预先固定至多 $L$ 个补充二值设置，再优化从中随机抽取或按批分配的策略。检验最大混合态、最坏已知参考态及两个未知态的最坏预算均为

$$
 \Theta\!\left(\frac{MH}{\epsilon^2}
       \min\{J_R(u),M/L\}\right),\qquad 0\le L\le M,
$$

其中 $M/0=+\infty$。常数与 $R,H,L,d,\epsilon$ 无关。上界是存在某个好集合。下界对每个预定集合成立。两未知态的成本相加，下界固定一侧为 $I/d$。若每次运行都能重新抽取一组全新的 Haar 测量，常数错误率下常数个设置就够用，以上下界的量词已改变。整组局部读数、联合测量、构造集合的计算量和物理实施成本均不在结论中。

复核时仓库基线为 c4f5082，三份笔记的 SHA-256 前 16 位依次为 ae7d7456c9d6832c、77b21a662647c0f8、f8335b78af8d504c。[停时](stopping.tex)、[轮次](rounds.tex)、[名单](confidence.tex)、[筛选](screens.tex)分别为 5bc2b81920041ddf、d329ec5b9b0162ff、75c2d34c8f1098cd、1b679c49ac6e6708。以下为推导核对，无应用数据和数值外推。

## 上界与旧推导的取舍

1. 随机读第一侧或读第二侧取反，均值 $v_i=\operatorname{Tr}(P_i(\tau-\omega))/2$。正交展开给 $\sum v_i^2\ge\epsilon^2$。名单上界取 $\rho=\epsilon^2/M$。$h=\min(M,\lceil H\rceil)$，若 $h<M$，低于 $M\rho/h$ 的部分均方贡献小于 $\rho/2$，前 $h$ 个平方和就至少为 $M\rho/2$。把所有 $h$ 元子集的平方误差同时控制住的试验可并入第一批。若 $h=M$，仅需全名单试验。这个步骤使对数在 $M/H$ 处截断。直接平行重复原字典常数错误率检验会丢掉这一改进。
2. 对 $L\ge1$ 的补充菜单，沿归一化 Pauli 基的酉共轭方向作二次微分，得到 $2d\,\varphi'(\lambda)=\lambda\mathbb E[e^{\lambda F}\|i[A,X]\|_{\rm HS}^2]$，$\lambda>0$ 时右端至多 $4\lambda\varphi(\lambda)$。这验证了归一化 Haar 行的统一尾界。取 $s=\lfloor c_0L/\log(eM/L)\rfloor\ge1$ 时，$s\log(eM/s)$ 既大于固定正数倍的 $L$，又可由选择 $c_0$ 使它小于任意预定小数倍的 $L$。前者用于尾块，后者用于稀疏球面并界。式 (9) 的尾块取 $k=s,2s,\ldots<M$，相应归一化预算 $\sum_k\sqrt{k/M}\log^2(eM/k)$ 一致有界。$s=0$ 时原字典一批的对数平方已是 $O(M/L)$。因此同一个预先选好的集合可用于全部 $O(H)$ 次平行重复，达到一批 $O(M^2H/(L\epsilon^2))$。
3. [Chen 等，定理 III.1](https://arxiv.org/pdf/2302.03394v1#page=5)可以支撑原常数错误率推导。抽取无重复且不含恒等的条件化修正仅对那里较稀疏的尺度适用。旧的 $H\le M^{1/25}$ 可作为短证明的充分条件保留。全范围结论可直接用式 (A)，无需把 $1/25$ 当作相变。原字典还可单独用式 (1)–(7)。[首轮复核](referee-pauli.md)中已知参考态的充分条件、纯稳定子态、一般正交基和稀疏测量模拟各自按原限定成立。下文反例说明把不同推论中的前提合并时可能失效。

## 下界的复算

沿用式 (10)–(18)、(A)–(E) 的记号。$Q=M/L$，$J=\min(J_R(u),Q)$。任意二值效应 $E$ 满足 $x=\operatorname{Tr}(E)/d$，$b_i=\operatorname{Tr}(E P_i)/d$，$\sum b_i^2\le x(1-x)$ 和 $|b_i|\le\min(x,1-x)$。对 $(I+2\epsilon P_i)/d$ 逐步求反向相对熵再对 $i$ 求和，每步至多 $4\epsilon^2/(1-2\epsilon)^2$。在零假设下取期望允许任意反馈。每个方向需要 $\Omega(H)$，已覆盖 $Q<16$ 或 $u$ 有界。下文取 $u\to\infty$、$Q\ge16$，反设 $\rho B\le cHJ$。

### 1. 选尺度及停止

保留零假设下期望读数不超过 $2B/M$ 的 $N\ge M/2$ 个原坐标。$P$ 投影到各固定补充效应在这些坐标上的系数张成的子空间，$C=I-P$，$h_j=P_{jj}$，$B_j=\sum_i C_{ij}P_i$。由 $\sum_jP_{ji}^2=h_i$，$\mathbb E_0\sum_j w_j=2\sum_i h_i\mathbb E_0T_i\le4B/Q$。这个界对期望成立，后续的 Cauchy–Schwarz 应在零假设下连同记录一起取。

取 $\rho=16\epsilon^2/N$，$u^{-1/4}\le p=8\rho k\le u^{-1/8}$ 的二进制尺度，$b=u^{1/64}$。有 $k\ge32Np$，$Np\gtrsim M^{3/4}$，$Np/H\ge u^{3/4}/2$。我复算的停时费用如下。

- 大轮数时，自身读数或部分和触发的全部尺度费用逐路径至多 $C_1\rho\sum_j(T_j+\max_{t\le T_j}S_{jt}^2)$。由停止鞅的二阶不等式，期望为 $O(\rho B)$。权重触发与 $V_0$ 每尺度期望为 $O(\rho B/Q)$。
- 有限轮数时用 $a_r=\alpha\Lambda_{R-r+1}(u)$。在同一零假设路径上对所有二进制尺度先求和，[轮次证明](rounds.tex)的越界项为 $O(\rho B/\Lambda_R(u))$。按式 (13) 对 $G_{jt}-1$ 的部分求和后，除以尺度数的费用为
  $$
  O\!\left(\rho B\frac{e^{C_1 a_{R-1}}\sqrt{R/Q}}{\log u}\right)
     =O\!\left(\rho B\left[\frac1Q+\frac1{J_R(u)}\right]\right).
  $$
  $R=1$ 时该项为零。$R\ge2$ 时用到 $a_{R-1}=\alpha\log\log u$、$R,\Lambda_R(u)=O(\log\log u)$ 和充分小的 $\alpha$。似然触发的费用按停止二阶矩至多 $C_1\rho B e^{C_1\alpha\log u}/b=o(H)$。先选 $\alpha$ 再定切换到大轮数证明的常数。
- 记 $T_{i\mid j}$ 为坐标 $j$ 停止时全局已经读取坐标 $i$ 的次数。以 $L_j^\pm$ 换测度时，停止得分 $Z_j^*$ 的漂移为 $\pm h_jT_{j\mid j}/k$，中心鞅的可预测二次变差至多 $\sum_iP_{ji}^2T_{i\mid j}/k$。漂移平方和该变差各至多 $w_j^*/k$，得 $\mathbb E_0V_1\le4\mathbb E_0V_0$ 和 $\mathbb E_0W_0\le\mathbb E_0V_0$。此处通常 $T_{i\mid j}\ne T_{i\mid i}$。

因此选到的 $k$ 在看到具体记录前已定。停前 $G_j-1,D_j$ 的逐步增量分别为 $D_{jt}X/\sqrt k,G_{jt}X/\sqrt k$，每步只更新一个坐标，其他读数只影响是否继续。每坐标可预测幅度平方和至多 $V=C_1 b^2\log u$。逐步正交性给
$$
 \mathbb E_0[D_0'+(B_0')^2]\lesssim p^2b^2 B/k
       \lesssim HJ p b^2=o(H).
$$
这验证了 (B)。在式 (15) 对 $F$ 上的 $\log(1-p)$ 展开时还需计 $|F|p^2$，可以逐项用 $p^2\le4p^2(G_j-1)^2+2pG_j$ 支付。

### 2. 两个均值约束和大坐标的网

固定记录，原乘积先验在 $F$ 上归零后的未投影后验为 $\Pi$。限制边缘非零概率 $r_j\le q_j$ 后，优化边缘相对熵之和是有限维凸问题。$F$ 外取 $r_j=q_j/2$ 且符号平分，两个均值约束都严格可行。两个对偶变量 $w,W$ 的标量输入为 $z=(Pw)_j+\operatorname{Tr}(WB_j)$。若 $t=\tanh z$，$s=\cosh z-\theta_j\sinh z$，则式 (7) 的标量代价满足
$$
 \phi_j(z)\le q_j\theta_jt+C_1(q_j\theta_j)^2 .
$$
当 $s\le1$ 用 $s\ge1-\theta_jt$ 展开上界。当 $s\ge1$ 且 $\theta_jt<0$，用 $\log \cosh z\ge t^2/2$，$\log(1-\theta_jt)\ge-\theta_jt-(\theta_jt)^2/2$。其余情形代价非正且线性项非负。$F$ 外 $|q_j\theta_j-pD_j|\le2p^2|D_j(G_j-1)|$，$F$ 上补回 $\tanh$ 的成本至多 $A$。由此成立 (C)。把二阶余项一律放宽到 $q_j^2$ 会失去 (B) 的控制。

核查 (D) 时，先在原上确界中用 $|D_j|\le2b$ 固定 $\|w\|_1\le N$ 和 $\|W\|_1\le4b\sqrt{Np}$。此时对 $D$ 取上确界仍为凸函数。式 (5) 的方差扣除是每步可预测的，高斯给定符号后的条件均值正好等于相应公平增量，故终值即使相关也可作凸比较。记 $\sigma_g=\sqrt{\pi V/2}$。

对绝对值超过 $u^4$ 的坐标向零按 $u^{-2}$ 舍入。含 $r$ 个非零坐标的可能网点数至多 $\binom Nr2^r\binom{\lfloor Nu^2\rfloor}{r}$。其对数至多 $r\log(2e^2N^2u^2/r^2)$，在 $r\le N/u^4$ 递增。含零点在内的总对数至多 $C_1Nu^{-4}\log u$，当 $N<u^4$ 时只有零点。这样即使 $H$ 大得使 $\log M/\log u$ 无界，也没有 $\log M$ 成本。

先对仍含 $\tanh$ 的 $f_z$ 用高斯最大值界，因其 Lipschitz 常数至多 $p\sigma_g\sqrt N$。把舍入和对网取最大值两项误差各除以 $H$，分别至多
$$
 C_1\, p\sigma_g/u,\qquad C_1\,p\sigma_g\sqrt{\log u}/u .
$$
两者都趋零。对固定网点再作收缩。具体地，固定其余符号和当前高斯绝对值，令 $c_\ell$ 含其余读数及全部惩罚，$y_\ell$ 为当前坐标未平移的输入，$\phi(y)=\tanh(x+y)-\tanh x$。对 $a\ge0$ 有
$$
 \sum_{\pm}\sup_\ell(c_\ell\pm a\phi(y_\ell))
 =\sup_{\ell,m}\{c_\ell+c_m+a|\phi(y_\ell)-\phi(y_m)|\}
 \le\sum_{\pm}\sup_\ell(c_\ell\pm a y_\ell).
$$
平移减去的随机常数在固定 $z$ 时均值为零。此式无需最大化索引独立于符号。收缩后 $v$ 与 $W$ 的上确界分开，向量部分除以 $H$ 至多 $C_1u^5p\sigma_g\exp(-c_1K^2\log u)=o(1)$，选择足够大的固定 $K$ 即可。矩阵部分用 $\sum_j(x^*B_jx)^2\le d-1$ 的球面网得 $\Pr(\|\sum_jg_j B_j\|_{\rm op}>C_1d)\le e^{-d}$。又 $p\sigma_g d/\sqrt{Np}=O(\sqrt p\,b\sqrt{\log u})=o(1)$，二阶矩至多 $dN$。因此 (D) 成立。

### 3. 投影后的方差与物理可行性

Gram 矩阵为 $(\operatorname{Tr} B_i B_j)_{ij}=dC$，$\max_j\|B_j\|_{\rm op}\le\sqrt d$，$\sum B_j^2\preceq NI$。最后一式是对向量组 $(P_i x)_i$ 用投影收缩。由此 $\sum B_j^4\preceq dNI$。在式 (E) 的高斯分部积分中，对指数的两个特征值用凸性，积分后每项至多 $\operatorname{Tr}(B_j^4 e^{\lambda T})$，故 $\mathbb E\operatorname{Tr}e^{\pm\lambda T}\le d e^{\lambda^2 dN/2}$。应用式 (5) 于 $G-1$ 得 (E) 左侧的期望除以 $N$ 至多 $C_1 b\sqrt{\log u}\sqrt{d\log(2d)/N}=o(1)$。

在原文好记录上 $A+D_0'+B_0'+\mathcal D\le Hu^{1/4}=o(Np)$。用 $\sum|q_j-pG_j|\le A+C_1Np^2b^2$、$\sum(q_j-r_j)\le\sqrt{2\mathrm{KL}(\nu\|\Pi)\sum q_j}$，得到 $\sum r_j=(1+o(1))Np$ 和 $\sum m_j^2=o(Np)$。把 (E) 取迹并除以 $d$ 即控制 $\sum_j(G_j-1)(1-h_j)$。故中心二次型的均值至少 $(7/8-o(1))Np$。中心化后对角项、非对角项和线性项的方差各为 $O(Np)$，三项间的相关性用平方和上界即可。Chebyshev 给平方范数两项的总失败概率 $O(1/(Np))$。

对矩阵和，$r_j\le q_j\le pG_j/(1-p)$ 连同 (E) 给 $\sigma^2\le(1+o(1))Np$。仅使用最大 $q_j$ 在此处不够。向量化的 Gram 矩阵给 $v^2\le4dpb$，增量上界为 $2\sqrt d$。我核对了 [Brailovskaya 与 van Handel，式 (2.2)–(2.6)、备注 2.4、推论 2.17](https://web.math.princeton.edu/~rvan/tuniv240625.pdf#page=15)。对每条好记录下的乘积分布 $\nu$，取 $t=3\log d$，四个余项之和除以 $\sqrt{Np}$ 后至多为
$$
 C_1\!\left[(db/N)^{1/4}\log^{3/4}d+
          (db/N)^{1/2}\log^{1/2}d+
          (d/(Np))^{1/6}\log^{2/3}d+
          (d/(Np))^{1/2}\log d\right]=o(1).
$$
失败概率至多 $4/d^2\le4/(Np)$。加上 (C) 的均值，算子范数小于 $3\sqrt{Np}$。故固定事件 $\mathcal E$ 在 $\nu$ 下的失败概率 $\zeta\lesssim1/(Np)$。事件上投影后最大符号均值至多 $\|U\|_2/\sqrt k\le16\epsilon\le1/4$，扰动算子范数至多 $3\sqrt{128}\epsilon<1$，迹距离至少 $\sqrt{128}\epsilon/8>\epsilon$。

### 4. 条件化与反证

$\mathcal E$ 只依赖事前选好的尺度、投影和参数 $U$。记录决定的是用来下界混合似然的辅助概率 $\nu$。对好记录取 $\nu'=\nu(\cdot\mid\mathcal E)$，先验中只计 $F$ 上归零的部分，故 $\mathcal L_{\mathcal E}\ge Z_0\mathbb E_\Pi[\mathbf1_{\mathcal E}R(U)]$。熵链式法则给 $\mathrm{KL}(\nu'\|\Pi)\le(\mathrm{KL}(\nu\|\Pi)+h_2(\zeta))/(1-\zeta)$。以下三处分别复算，未对 $\nu'$ 假定独立性。

- 线性项在 $\nu$ 下的方差至多 $2V_1$，因 $r_j\le q_j\le2pG_j$。改变期望的代价至多 $\sqrt{2\zeta V_1}/(1-\zeta)$。原期望与 $W_0$ 的差由式 (18) 后的加权 Cauchy–Schwarz 控制，补回 $F$ 需 $\sqrt{A V_1}$。
- 平方项 $S=\sum T_i\mathbb E_\nu v_i^2\le2V_0+B\kappa^2/k$，其中 $B\kappa^2/k\lesssim HJpb^2\log^2u=o(H)$。非负性使条件化至多乘 $1/(1-\zeta)$。
- 原交叉项满足 $k\mathbb E_\nu u_iv_i=h_i\operatorname{Var}_\nu U_i+m_i(Pm)_i$，出现在负号下，只需计 $4Bpb\kappa/k=o(H)$。去掉 $\mathcal E^c$ 的分子误差至多 $\sqrt{S B\zeta/k}$。这里有更强的 $B\zeta/k+B/k^2\lesssim HJ/(Np^2)\lesssim J/\sqrt u=o(1)$。

在其余记录用未条件化的虚拟截断模型和 (C)。完整截断似然 $\mathcal L$ 在零假设下总质量为一，逐点 $0\le\mathcal L_{\mathcal E}\le\mathcal L$，故拼接出的 $\mathcal L^\dagger$ 总质量至多一。这样保留所有记录上的 $W_0$，才可用 (B) 的有符号期望界。得到
$$
 \mathbb E_0[-\log\mathcal L^\dagger]\le C_1 cH+o(H).
$$
记 $\mathcal A$ 为接受且记录好的事件。合法备择在此事件上的未归一化混合质量至多 $\delta$，因为积分集合 $\mathcal E$ 固定。$a=P_0(\mathcal A)\ge1-\delta-o(1)$。在事件及补集分别用 Jensen 给出下界 $aH-h_2(a)\ge(1/4-o(1))H$。取 $c$ 充分小矛盾。此步不要求先验物理失败概率小于 $\delta$。

## 可进一步保留的量词

**固定子空间。** 若补充设置的所有无迹部分都属于事先固定的至多 $L$ 维实子空间，允许其中任意多个二值效应，式 (A) 在优化该子空间后仍成立。下界只用了投影的秩。补充效应即使按历史选取，在所有构造参数上都可按零假设模拟。上界中的 $L$ 个设置自动张成这样的子空间。

对某个已给定的子空间，式 (A) 仍是下界，匹配上界可能失效。例如取前 $\lfloor M/4\rfloor$ 个 Pauli 张成的子空间，允许其中全部补充效应。将式 (1)–(7) 的先验仅支撑在其余坐标上，所有补充设置都可按零假设模拟。余下坐标数与 $M$ 同阶，网点处的方差只会减小，矩阵集中和迹距离不等式照旧。故原字典的 $\Omega(MHJ_R(u)/\epsilon^2)$ 仍成立，尽管优化子空间的预算仅为 $\Theta(MH/\epsilon^2)$。

**给定参考态且 $1\le L\le M/16$。** 若 $\lambda_{\min}(\omega)\ge34\epsilon/d$，则式 (A) 也适用于这个给定参考态。上界通用。为验证下界，注意 $d\ge8$。先保留满足 $|\mu_i|=|\operatorname{Tr}(\omega P_i)|\le1/2$ 且 $\mathbb E_0 T_i\le20B/M$ 的原坐标。由 $\sum\mu_i^2\le d-1$，有
$$
 N\ge M-4(d-1)-M/20\ge M/2 .
$$
投影和权重照旧，期望权重和至多 $40B/Q$。每次保留坐标的查询预留一个虚拟符号，以一半概率使用它，另一半概率丢弃并独立输出均值 $2\mu_i$ 的符号。零假设下虚拟符号公平。其余设置按参考态模拟。将 (B)–(E) 里的 $\rho$ 改为 $64\epsilon^2/N$，故 $k\ge8Np$，所有渐近估计不变。事件 $\mathcal E$ 上虚拟均值至多 $\sqrt{2Np/k}=32\epsilon\le1/2$，无需截断，实际备择为
$$
 \omega+\frac{1}{2d\sqrt k}\sum_j U_j B_j .
$$
因为 $Np/(4k)=128\epsilon^2$，其迹距离仍超出 $\epsilon$，扰动算子范数小于 $34\epsilon/d$。这证明 $u$ 充分大时的下界。

还要单独处理有界 $u$。原来的任意效应求和使用了最大混合态概率，不能原封不动移用。令 $\mathcal V$ 为保留坐标中与全部补充效应正交的无迹自伴子空间，维度 $m\ge N-L\ge7M/16$。取其算子范数单位球的极点 $X$。若有 $r$ 个特征值在 $(-1,1)$ 中，则 $r^2\le d^2-m$。否则支撑在这 $r$ 个特征向量上的自伴矩阵空间与 $\mathcal V$ 有非零交，沿交中的方向正负微扰仍在单位球，与 $X$ 是极点矛盾。因此
$$
 \|X\|_1\ge d-r\ge d-\sqrt{d^2-m}>d/5 .
$$
比较 $\omega+10\epsilon X/d$。它合法且迹距离大于 $\epsilon$，只有保留坐标的均值改变，改变量平方和至多 $100\epsilon^2$。这些坐标的两组概率都远离零和一。用期望读数上限对反向相对熵逐项求和得 $O(B\epsilon^2/M)$，故需要 $\Omega(MH/\epsilon^2)$。这补全有界 $u$ 情形。

## 同一个参考态条件不能直接放宽到 $L=M$

以下是对潜在过度推广的反例，另给出这一例子的匹配下界。取 $d=2^n\ge8$，$0<\epsilon\le1/(16d\log^2(ed))$，给定参考态
$$
 \omega=(1-34\epsilon)|0\rangle\langle0|+34\epsilon I/d ,
$$
其中 $|0\rangle$ 是全零计算基态。仍有 $\lambda_{\min}(\omega)=34\epsilon/d$。在 $L=M$ 时，对这个参考态的最小预算为 $\Theta(dH/\epsilon^2)$，一批可达，下界允许任意反馈及任意二值效应。相比式 (A) 在 $L=M$ 时的最坏参考态，减少了一个维度因子 $d$。该例允许参考态随精度变化。

**下界。** 记 $D=d-1$，$\mu=34\epsilon/d$，$a_0=1-D\mu\ge1/2$。对 $j=1,\ldots,D$ 取
$$
 \tau_j=\omega+\epsilon(|0\rangle\langle j|+|j\rangle\langle0|).
$$
因为 $\epsilon/\sqrt{a_0\mu}\le1/2$，有 $\tau_j\succeq\omega/2$，迹距离恰为 $\epsilon$。对任意正号效应 $E$，令 $x=\operatorname{Tr}(E\omega)$，$y_j=\operatorname{Tr}(E\tau_j)$。有 $y_j(1-y_j)\ge x(1-x)/4$，且
$$
 \sum_j(y_j-x)^2\le4\epsilon^2\sum_{j>0}|E_{0j}|^2
 \le4\epsilon^2 E_{00}(1-E_{00})
 \le4\epsilon^2 x(1-x)/a_0^2 .
$$
第二步用 $E^2\preceq E$。退化效应无贡献。对各备择求和的每步反向相对熵至多 $16\epsilon^2/a_0^2$。与上文同一链式法则给下界。

**上界分解。** 令 $Q_0=I-|0\rangle\langle0|$，把 $\tau$ 写成首项 $1-r$、非对角列 $z\in\mathbb C^D$ 和子块 $T=Q_0\tau Q_0$，$r=\operatorname{Tr}T$，$r_0=D\mu$，$S=T-r I_D/D$。由三角不等式，
$$
 2D_{\rm tr}(\tau,\omega)\le 2|r-r_0|+\|S\|_1+2\|z\|_2 .
$$
并行检验这三项，任一拒绝即拒绝。以下先将各自的误报和指定范围内的漏报控制到 $1/16$，再平行重复 $O(H)$ 次合并判断。

**子块及其质量。** 用正号效应 $Q_0$ 测 $O(1/\epsilon)$ 次，检验 $r=r_0$ 对 $|r-r_0|\ge\epsilon/8$，阈值取 $\epsilon/16$。由伯努利 Bernstein 界和单侧误差对真实概率的单调性，只需控制零假设及两个边界，三者正号概率都至多 $35\epsilon$。后续证明只需考虑 $|r-r_0|<\epsilon/8$，故 $r\le35\epsilon$。

在 $Q_0$ 内取 $D^2-1$ 个无迹自伴收缩矩阵 $F_i$，满足 $\operatorname{Tr}(F_iF_j)=(D/2)\mathbf1_{i=j}$。具体地，$D$ 为奇数，将子块内的基重编号为 $(e_j)_{j\in\mathbb Z/D\mathbb Z}$，令 $Ue_j=e_{j+1}$，$Ve_j=e^{2\pi i j/D}e_j$。矩阵 $U^aV^b$ 在 Hilbert–Schmidt 内积下两两正交，因为两项的伴随乘积是下标相减后的矩阵乘相位，非恒等项的迹均为零。除去 $(0,0)$，每对相反下标选一个 $W=U^aV^b$，取 $(W+W^*)/2$ 和 $(W-W^*)/(2i)$。伴随矩阵对应相反下标再乘相位，每对下标互异，从而上述范数和正交式成立。

增加正号效应 $(Q_0+F_i)/2$。对坐标 $i$，分别用两份独立副本测它和 $Q_0$，记两次正号指示为 $A_i,B_i'$。形成读数 $Y_i=(2A_i-B_i')/(35\epsilon)$，其均值 $m_i=\operatorname{Tr}(F_iS)/(35\epsilon)$ 在零假设下为零。在所需范围内 $|m_i|\le1$，两个正号概率均至多 $r$，故读数方差至多 $5r/(35\epsilon)^2=O(1/\epsilon)$，绝对值也为 $O(1/\epsilon)$。若 $\|S\|_1\ge3\epsilon/4$，则
$$
 \sum_i m_i^2=\frac{D\|S\|_{\rm HS}^2}{2(35\epsilon)^2}\gtrsim1 .
$$
用 [一批筛选](screens.tex) 的均方检验取 $\rho=c_2/D^2$。在平方阈值 $a$ 上，$O(l/(\epsilon a))$ 次独立读数由 Bernstein 给 $\exp(-c_3l)$ 的误差，可将 $c_3$ 取到任意预定常数。其余抽表和并界完全相同。子块部分共用 $D^2$ 个补充设置，成本 $O(d^2\log^2(ed)/\epsilon)$。

**非对角列。** 若前两项均未达到各自指定的备择范围，$D_{\rm tr}\ge\epsilon$ 要求 $\|z\|_2\ge\epsilon/2$。将 $\mathbb C^D$ 按实、虚部等距视作 $\mathbb R^m$，$m=2D$。对单位向量 $w$，取自伴收缩矩阵 $A(w)=|w\rangle\langle0|+|0\rangle\langle w|$，二值效应对 $(I\pm A(w))/2$ 的符号均值为 $2\operatorname{Re}(w^*z)$。当 $w$ 为实坐标基向量，即 $|j\rangle$ 或 $i|j\rangle$，它能用原 Pauli 设置模拟。事实上 $A(w)=\sum a_iP_i$，计算基下每个 Pauli 非零元素属于 $\{\pm1,\pm i\}$，故非零系数绝对值均为 $2/d$。$\sum a_i^2=\operatorname{Tr}(A(w)^2)/d=2/d$ 给 $\sum|a_i|=1$。按 $|a_i|$ 抽取并按符号翻转，恰好只需一次原读数。

再增加 $m$ 个设置，取 $w$ 为一个固定实正交矩阵 $O$ 的各行。可以选取 $O$ 使每个单位实向量 $x$ 在 $x$ 或 $Ox$ 中至少有 $\alpha m$ 个坐标绝对值达到 $1/(4\sqrt m)$，$\alpha>0$ 为绝对常数。以下是直接证明，相关方法见 [Lyubarskii 与 Vershynin，§IV.B](https://arxiv.org/pdf/math/0611343#page=8)。

令 $P_A$ 表示坐标投影。Haar 随机 $O$ 对固定单位 $x,y$ 有 $\Pr(|y^\top Ox|>1/4)\le C_4e^{-c_4m}$，由标准高斯向量除以自身长度及平方长度的下尾界得到。在每个 $\lfloor\alpha m\rfloor$ 维坐标球面取 $1/8$ 网，网点对的总数至多 $\exp(C_5\alpha m\log(e/\alpha))$。选 $\alpha$ 充分小并用并界，于是存在 $O$ 对任意 $|A|,|B|\le\alpha m$ 满足 $\|P_A O P_B\|_{\rm op}\le1/2$。从网点到单位向量的附加误差至多 $1/8+1/8$。有限小 $m$ 可减小 $\alpha$ 使 $\alpha m<1$。若两组均没有足够多的大坐标，取其大坐标集 $B,A$，则 $\|P_{B^c}x\|_2,\|P_{A^c}Ox\|_2\le1/4$，故
$$
 \sqrt{15/16}\le\|P_A Ox\|_2\le1/2+1/4 ,
$$
矛盾。从两组共 $2m$ 个方向均匀抽常数个，每方向独立重复 $O(m/\epsilon^2)$ 次，以经验均值绝对值超过 $\epsilon/(8\sqrt m)$ 拒绝。由上面的命中比例和 Hoeffding 界即得保证。

补充设置数恰为 $D^2+2D=M$，其余随机抽取只用原字典。全部预定在一批，平行重复后的总预算为
$$
 O\!\left(H\left[\frac{d^2\log^2(ed)}{\epsilon}
           +\frac d{\epsilon^2}\right]\right)
 =O(dH/\epsilon^2).
$$
这使用一般二值效应，仅针对给定参考态。它保留了式 (A) 的最坏情形结论。范围外的精度及中间菜单大小未由这个例子刻画。

## 可查原文和优先权

[Yu 的公开主页](https://sites.google.com/site/nengkunyu/)列出早期题名，[arXiv 的版本记录](https://arxiv.org/abs/2009.11518)只列 2020 年 v1。[预印本第 4–5 页](https://arxiv.org/pdf/2009.11518v1#page=4)可核对按下标查询的二值归约、单隐藏方向及其基准下界。该段关于反馈的措辞应谨慎理解。[第二次复核](review-pauli2.md)的单方向反例成立，单批把深读方向质量与其余似然方差分开，得到 $\Theta(M\log M/\epsilon^2)$，逐次反馈的已知单尺度筛选为 $\Theta(M/\epsilon^2)$。这不否定原基准下界。

[Stony Brook 校方记录](https://researchconnect.stonybrook.edu/en/publications/almost-tight-sample-complexity-analysis-of-quantum-identity-testi/)核对了 [IEEE TIT 2023，69(8)，5060–5068](https://doi.org/10.1109/TIT.2023.3271206) 的出版信息，页面缺少可读的公式。[公开摘要的副本](https://www.researchgate.net/publication/370350999_Almost_Tight_Sample_Complexity_Analysis_of_Quantum_Identity_Testing_by_Pauli_Measurements)给出 $O(4^n\min\{n^4,n^3+\log^3(1/\epsilon)\}/\epsilon^2)$，并称 $O(4^n/\epsilon^2)$ 不足。我未找到可核对的作者公开期刊全文，无法确定精确下界、反馈权限及错误概率依赖。

[Liu、Acharya，第 6–7 页](https://arxiv.org/pdf/2408.17439#page=6)把 Yu 归入随机非自适应类型，使用未指定次数的多对数表述。该文固定表的成本与事前固定菜单、运行时随机抽表对应不同约束。[Acharya 等含 Yu 的后续论文，第 5 页](https://arxiv.org/pdf/2608.18839v4#page=5)明确区分单个可观测量和整组 Pauli 基。两处均无法恢复期刊版下界原命题。建议保留技术结果，暂缓任何关于首个单批下界或首个超常数开销的表述。
