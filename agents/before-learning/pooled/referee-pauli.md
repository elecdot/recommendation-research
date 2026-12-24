# 单个 Pauli 符号检验的复核与任意置信度下界

2026-12-25 · [原推论](pauli.md) · [停时界](stopping.tex) · [轮次界](rounds.tex) · [名单上界](confidence.tex)

## 复核意见

在每份独立副本只输出所选非恒等 Pauli 可观测量的一个符号、测量者知道随机选表的结果、按每条路径计副本、批内不能重新分配的模型下，原推论的常数错误率和所列高置信度范围均成立。一个关键区别是，高置信度下，仅证明虚拟备择以 $1-o(1)$ 概率物理可行，无法推出反向相对熵须达到 $\log(1/\delta)$。原推论以矩阵尾界解决了一段范围。下面给出本次复核推导的更强结论，用零假设下记录的似然直接控制物理可行的那部分备择。

**命题。** 设 $n\ge1$，$d=2^n$，$M=d^2-1$，$0<\epsilon\le1/64$，两类错误各至多 $0<\delta\le1/4$。令 $H=\log(1/\delta)$，$u=\max(1,M/H)$，$J=\Lambda_1(u)\Lambda_R(u)$，迭代对数与主稿相同。对检验最大混合态、已知参考态取最坏情形、两个未知态取最坏情形，最少副本数均为

$$
  \Theta\!\left(\frac{M H}{\epsilon^2}J\right).
$$

常数对 $R,\delta,\epsilon,n$ 一致。两个未知态的成本相加。主命题的下界只使用固定参考态 $I/d$。下文还区分一类同阶的给定参考态与明显更容易的纯稳定子态。在 $H\gtrsim M$ 时对数因子为常数量级。

## 证明

**上界及有界 $u$。** 如[原推论](pauli.md)，每次等概率取第一份符号或取第二份符号的相反数，得到均值 $v_i=\operatorname{Tr}(P_i(\tau-\omega))/2$。已知参考态一侧可经典模拟。因

$$
  \sum_i v_i^2=\frac d4\|\tau-\omega\|_{\rm HS}^2
  \ge\frac{\|\tau-\omega\|_1^2}{4},
$$

[有限名单的高置信度上界](confidence.tex)取 $\rho=\epsilon^2/M$ 即可。其 $\rho^{-1}\ge M$，故参数正是 $u$。有关分配和重复都可批内预定。若 $u$ 有界，零假设下有一个 $P_i$ 的期望测量次数至多 $B/M$。比较 $(I+2\epsilon P_i)/d$，迹距离恰为 $\epsilon$，反向相对熵至多 $-(B/(2M))\log(1-4\epsilon^2)$。二元决策的数据处理给出 $\Omega(H)$，所以 $B\gtrsim MH/\epsilon^2$。这也处理全部有限小维度。

下文令 $u\to\infty$。所有 $o(1)$ 在其余参数上统一。假定存在预算

$$
  B\le c H J/\rho,\qquad \rho=16\epsilon^2/M
$$

的合格检验，$c>0$ 待选取。把检验的随机数放入记录。在零假设 $P_0$ 下，各 $P_i$ 有独立公平符号流。令 $T_i$ 为实际读取次数，未读为零。预留的空位可补独立读数并忽略。

### 1. 选一个尺度，控制被深入测量的下标

取 $p=8\rho k\in[u^{-4/5},u^{-2/3}]$，$k$ 为整数。以 $X_{is}$ 记第 $i$ 个流第 $s$ 次的符号，$S_{it}=\sum_{s\le t}X_{is}$。记

$$
 L_{it}^{\pm}=\prod_{s\le t}(1\pm X_{is}/\sqrt k),\qquad
 G_{it}=(L_{it}^++L_{it}^-)/2,\quad
 D_{it}=(L_{it}^+-L_{it}^-)/2.
$$

存在这样的 $k$ 及 $h=\lceil ak\rceil$，满足

$$
  p\sum_i \mathbb E_0[{\bf1}_{T_i\ge h}G_{ih}]
       \ \le\ C\rho B/J. \tag{1}
$$

这里 $a=1$ 或 $a=\alpha\log u$，$\alpha>0$ 可取任意足够小的绝对常数。这是[主稿停时证明](stopping.tex)和[轮次证明](rounds.tex)中对中间一项单独求和的结论。为明确量词，$\Lambda_R(u)$ 不超过一个充分大的绝对常数时取 $a=1$，对全部整数尺度权重 $1/k$ 求和，利用 $G_{ik}\le C\exp(S_{ik}^2/(8k))$ 和停时引理，总和至多 $C\rho B$，权重和为 $\asymp\log u$。其余情形取主稿的二进制尺度及批次阈值 $a_j=\alpha\Lambda_{R-j+1}(u)$。在首次越界批次以前的深度 $t$ 已知，鞅性把 $G_{ih}$ 换成 $G_{it}$。用主稿对 $|L_{it}-1|$ 的界，上式左边对二进制尺度求和至多

$$
 C\rho B\left(\sum_{j=1}^{R}a_j^{-1}
    +\sum_{j=2}^{R}e^{C a_{j-1}}a_j^{-1/2}\right)
  \le C'\rho B/\Lambda_R(u).
$$

两个方向共用同一个 $S_{it}^2$ 界，再除以尺度数 $\asymp\log u$。这里只需 $\rho\le1/u$ 及 $u$ 充分大。选中的尺度取决于策略和零假设的分布，选取在看到任何具体记录之前完成。

令 $\beta=1/16$，$b=u^\beta$。在每个流的实际末端、深度 $h$ 及任一 $L_{it}^{\pm}$ 首次达到 $b$ 三者中取最早时刻 $s_i$。若达到了后两者中的任何一个，记 $i\in F$，包括与末端同时到达。下标 $i$ 单独使用时 $G_i,D_i,L_i^\pm$ 指 $s_i$ 处的值，均有绝对值至多 $2b$。对触发似然阈值的流，

$$
 G_i\le\frac{C}{b}\left[(L_i^+-1)^2+(L_i^--1)^2\right].
$$

按[停时二阶矩界](stopping.tex)求和，它们的 $pG_i$ 总和的期望至多 $C e^{Ca}\rho B/b=o(H)$，最后一步取 $\alpha$ 足够小使 $e^{Ca}/b=O(u^{-\beta/2})$，且 $J=O(\log^2u)$。由 (1) 可得

$$
 \mathbb E_0 A\le C c H+o(H),\qquad A=p\sum_{i\in F}G_i. \tag{2}
$$

还需要下面两项估计。

$$
 \left|p\sum_i(G_i-1)\right|=o_{P_0}(H),\qquad
 M p^2 b^2=o(H). \tag{3}
$$

第一项绝对值内是沿实际读取顺序的终端鞅，更新量为 $pD_{i,t-1} X_{it}/\sqrt k$，停后为零。方差至多 $p^2 b^2 B/k=O(p b^2 HJ)=o(H)$，而 $H\ge1$。第二项由 $M/H=u$ 和 $u p^2 b^2\le u^{-1/3+2\beta}$ 得到。

### 2. 有界符号似然差在所有矩阵方向上的控制

以 $1-o(1)$ 的零假设概率，对所有自伴矩阵 $W$ 同时有

$$
  p\sum_i D_i\tanh(\operatorname{Tr}(WP_i))
   \ \le\ \tfrac14\sqrt{Mp}\,\|W\|_1+o(1). \tag{4}
$$

以下证明容许策略依据之前看到的符号改变后续分配。向量 $D=(D_i)$ 从零开始，每次只在一个坐标加入 $G_{i,t-1}X_{it}/\sqrt k$，停后不再更新。增量的幅度与坐标可预测，且逐坐标的幅度平方和至多 $V=(a+1)b^2$。这并不要求不同流的终端值相互独立。

先证明对凸函数 $f$ 有

$$
  \mathbb E_0 f(D)\le\mathbb E f(\sqrt{\pi V/2}\,g),
  \qquad g\sim N(0,I_M), \tag{5}
$$

只用到下文具有有限高斯期望的函数。把每个坐标的初始方差余额设为 $\pi V/2$。每次加入幅度 $z$ 的公平符号，就从该坐标扣除 $\pi z^2/2$。把 $f$ 在当前点用剩余方差的独立高斯向量平滑。此平滑值为超鞅，因为给定符号的 $N(0,\pi z^2/2)$ 变量的条件均值恰为对应的 $\pm z$，对新的符号和剩余高斯变量应用条件 Jensen 不等式即可。总步数补齐到 $B$，终端平滑值至少等于原函数值。这证明 (5)。

固定半径 $r$，取

$$
 f(x)=\exp\!\left(\lambda\sup_{\|W\|_1\le r}
            \sum_i x_i\tanh(\operatorname{Tr}(WP_i))\right),\quad\lambda>0.
$$

在 (5) 右侧，逐坐标把 $\tanh y$ 换为 $y$ 只会增大期望。确实，给定高斯绝对值及其它符号，把当前坐标的两种上确界写作 $U_\pm=\sup_W\{c_W\pm z\tanh y_W\}$，更换后为 $V_\pm$，$z\ge0$。由 $|\tanh y|\le |y|$ 及 1-Lipschitz 性有 $\max U_\pm\le\max V_\pm$ 且 $U_++U_-\le V_++V_-$。对递增凸指数函数，两值的函数和也不会减少。

更换后的上确界为 $r\sqrt{\pi V/2}\,\|\sum_i g_iP_i\|_{\rm op}$。复单位球面有大小至多 $9^{2d}$ 的 $1/4$ 网，算子范数至多网点处绝对二次型最大值的两倍。任意单位向量 $v$ 满足 $\sum_i(v^*P_iv)^2=d-1$，这是对 $vv^*$ 的 Pauli 展开。因此 (5) 的右侧至多 $2\cdot9^{2d}\exp(C\lambda^2 V r^2 d)$。优化 $\lambda$ 得到上确界超过 $C' r\sqrt V d$ 的概率至多 $e^{-d}$。

对 $[d^{-2},d^3]$ 的二进制半径取并界。由于 $p\sqrt V d/\sqrt{Mp}=O(\sqrt{p}\,b\sqrt{1+\log u})=o(1)$，这个区间内得到 (4)。更小半径使用首个球的界，代价 $O(p\sqrt V/d)=o(1)$。更大半径用左侧至多 $2p b M$ 即可。这证明了 (4)。

### 3. 用物理状态的条件概率下界控制似然

在抽取记录前，固定一个乘积先验 $\pi$，令每个 $U_i\in\{0,+1,-1\}$ 的概率依次为 $(1-p,p/2,p/2)$。先把所有系数都视为合法的经典符号流，均值为 $U_i/\sqrt{k}$。给定记录 $x$，规定 $F$ 中的系数全为零，其余按原先验与似然相乘。相对于零假设，所得未归一化似然为

$$
 Z(x)=\prod_{i\in F}(1-p)\prod_{i\notin F}(1-p+pG_i).
$$

这是原混合似然的一部分。固定记录使全部抽样决定固定，故因子能相乘。由 (3) 展开对数可得

$$
 |\log Z(x)|\le 2A+o(H). \tag{6}
$$

以下在满足 (3)、(4) 且 $A\le\eta H$ 的记录上论证，$\eta$ 为稍后选定的小常数。由 (2) 和 Markov 不等式，取 $c$ 足够小，可使这些记录的零假设概率至少 $0.95$。

归一化后得到乘积概率 $\Pi$。对 $i\notin F$，标记概率及有标记时的条件符号均值分别为

$$
 q_i=\frac{pG_i}{1-p+pG_i},\qquad
 \theta_i=\frac{D_i}{G_i}.
$$

对 $i\in F$，设 $q_i=0$。有 $\max_i q_i\le4pb$ 且 $\sum_i q_i=Mp+O(A)+o(H)=(1+o(1))Mp$，因为 $Mp\ge H u^{1/5}$。需注意，给定记录的符号均值一般偏向某个方向，直接把矩阵集中界应用于未中心化的和会忽略这一项。

下面构造一个只用于证明的乘积概率 $Q$。它在每个坐标上的非零概率至多 $q_i$，并满足

$$
 \left\|\sum_i(\mathbb E_Q U_i) P_i\right\|_{\rm op}
          \le\tfrac12\sqrt{Mp},\qquad
 \operatorname{KL}(Q\|\Pi)\le A+o(H). \tag{7}
$$

最小化满足前两个限制的边缘相对熵之和。对算子范数球的约束取拉格朗日对偶，最小值为

$$
 \sup_{W=W^*}\left\{-\tfrac12\sqrt{Mp}\,\|W\|_1+
     \sum_{i\notin F}\phi_i(\operatorname{Tr}(WP_i))\right\},\qquad
 \phi_i(z)=\inf_{Q_i:\ Q_i(U_i\ne0)\le q_i}
       \big\{\operatorname{KL}(Q_i\|\Pi_i)+z\,\mathbb E_{Q_i}U_i\big\}.
$$

这里仅优化各个边缘，最后取乘积。强对偶可直接用有限维凸凹极小极大定理，边缘可行集紧凸，另一侧是自伴矩阵的凸集，取所有 $W$ 的上确界正好强制范数限制。也可取非零概率 $q_i/2$、两种符号平分的严格可行点。

令 $t=\tanh z$，$s=\cosh z-\theta_i\sinh z$。先优化给定非零时的两种符号，再优化非零概率 $q'\in[0,q_i]$，得到

$$
 \phi_i(z)=\min_{0\le q'\le q_i}
       \{\operatorname{kl}(q',q_i)-q'\log s\}
  =
  \begin{cases}
   -\log(1-q_i+q_i s),&s\le1,\\
   -q_i\log s,&s\ge1.
  \end{cases}
$$

两种情形下都满足 $\phi_i(z)\le q_i\theta_i t+Cq_i^2$。第一种利用 $s\ge1-\theta_i t$ 及 $q_i=o(1)$。第二种若 $\theta_i t\ge0$ 则显然成立。若 $\theta_i t<0$，由 $\log\cosh z\ge t^2/2$ 和 $\log(1+y)\ge y-y^2/2$ 对 $y=-\theta_i t\ge0$ 的应用，得到 $\log s\ge-\theta_i t$。

最后把 $q_i\theta_i$ 换成 $pD_i$，与所有二次余项合计至多 $O(Mp^2b^2)=o(H)$。把 $F$ 补回总和最多损失 $p\sum_{F}|D_i|\le A$，因为 $|\tanh z|\le1$。式 (4) 抵消对偶中的范数项，得到 (7)。这里的双曲正切截断使深读的代价仍是 (2) 中的量。

### 4. 物理可行性及反证

令 $m=\sum_i{\bf1}_{U_i\ne0}$。由 (7) 及 $\sum_i q_i=(1+o(1))Mp$，有 $\mathbb E_Qm=(1+o(1))Mp$。例如，若 $r_i=Q_i(U_i\ne0)\le q_i$，则由二元相对熵的二阶导数得 $\operatorname{kl}(r_i,q_i)\ge(q_i-r_i)^2/(2q_i)$，忽略 $q_i=0$ 的项，再用 Cauchy–Schwarz 即可。再利用各坐标独立、$\operatorname{Var}_Q(m)\le\mathbb E_Q m$，得 $Q(m\ge3Mp/4)=1-o(1)$。

设 $Y_0=\sum_i(U_i-\mathbb E_Q U_i)P_i$。在 $Q$ 下各项独立，按 [Brailovskaya、van Handel，式 (2.2)–(2.6)、推论 2.17](https://web.math.princeton.edu/~rvan/tuniv240625.pdf#page=15)，有

$$
 \sigma^2=\|\mathbb E_Q Y_0^2\|\le(1+o(1))Mp,\quad
 \sigma_*^2\le v^2\le4dpb,\quad R(Y_0)\le2 .
$$

协方差界来自 $\operatorname{vec}(P_i)/\sqrt d$ 正交。取尾界参数 $3\log d$，得 $\|Y_0\|_{\rm op}\le(2+o(1))\sqrt{Mp}$，失败概率至多 $4/d^2$。各余项统一消失，因为 $u\le M$，$b\le M^{1/16}$，$Mp\ge M^{1/5}$。结合 (7)，下述固定事件在 $Q$ 下的概率为 $1-o(1)$。

$$
  E=\left\{m\ge3Mp/4,\quad
        \left\|\sum_i U_iP_i\right\|_{\rm op}\le3\sqrt{Mp}\right\}.
$$

事件 $E$ 只依赖抽出的系数，其定义不使用记录或 $Q$。令 $Y=\sum_iU_i P_i/\sqrt k$。在 $E$ 上，

$$
 \|Y\|_{\rm op}\le 3\sqrt{128}\epsilon <1,\qquad
 \frac{\|Y\|_1}{2d}\ \ge\
 \frac{\operatorname{Tr}(Y^2)}{2d\|Y\|_{\rm op}}
 \ \ge\ \frac{\sqrt{Mp/k}}8>\epsilon .
$$

因此 $(I+Y)/d$ 为有效且分离的备择，所选的 $P_i$ 恰给出均值 $U_i/\sqrt k$。对 (7) 用二元数据处理，记二元熵为 $h_2$，则

$$
  Q(E)\log(1/\Pi(E))\le \operatorname{KL}(Q\|\Pi)+h_2(Q(E))
                  \le A+o(H).
$$

结合 (6)，在上述记录上，**原先验**限制到固定事件 $E$ 后的未归一化似然至少为 $Z(x)\Pi(E)\ge\exp(-4\eta H-o(H))$。用记录来选择 $Q$ 只证明这个逐点不等式，先验以及备择集合始终事先固定。

零假设下，接受且属于上述记录的概率至少 $0.95-\delta\ge0.7$。故从原先验抽到 $E$ 内参数且检验接受的概率至少为 $0.7\exp(-4\eta H-o(H))$。取 $\eta=1/100$，再取 $c$ 足够小和 $u$ 足够大，上式对 $H\ge\log 4$ 严格大于 $\delta$。然而每个 $E$ 内的合法备择接受概率至多为 $\delta$，积分后也至多为 $\delta$。矛盾证明命题。

## 两个可分别检验的推论

**给定参考态。** 只要 $\lambda_{\min}(\omega)\ge34\epsilon/d$，上面的量级对这个指定参考态也成立。令 $\mu_i=\operatorname{Tr}(\omega P_i)$，记 $\mathcal I$ 为保留的下标集合，条件是 $|\mu_i|\le2/3$。由 $\sum_i\mu_i^2=d\operatorname{Tr}(\omega^2)-1\le d-1$，保留的数量 $M'$ 至少为 $M-9(d-1)/4\ge M/4$。取 $\rho=144\epsilon^2/M'$，在这些下标上运行上述下界证明。对保留下标，以 $1/3$ 的概率使用模拟符号流，其余概率输出均值为 $3\mu_i/2$ 的独立符号。对其余下标按参考态直接模拟。可对每个请求一律计一份并丢弃多余读数。所得符号在零假设下有正确均值 $\mu_i$，在备择下对应于

$$
 \omega+\frac{1}{3d\sqrt k}\sum_{i\in\mathcal I}U_i P_i .
$$

公式 (4) 中网点的方差只会减小，协方差估计仍成立，$d\asymp\sqrt{M'}$。由于 $M'p/(9k)=128\epsilon^2$，事件 $E$ 保证扰动的算子范数至多 $3\sqrt{128}\epsilon/d<34\epsilon/d$，同时迹距离仍大于 $\epsilon$。有界 $u$ 时，取保留下标中零假设下测量最少的一个，比较 $\omega+2\epsilon P_i/d$。该下标下的两个符号概率都远离 0 和 1，反向相对熵每次至多 $C\epsilon^2$。最后 $M'$ 与 $M$ 的常数比对全部迭代对数只造成统一常数倍变化。这里的 34 是充分条件中的数值。

并非每个参考态都这样难。对已知纯稳定子态 $|\psi\rangle$，即使只用一批也只需 $\Theta(H/\epsilon^2)$。在其 $d-1$ 个非平凡稳定子中均匀取样，读到负号就拒绝。若稳定子自带负号，则翻转所测符号。[Pallister、Linden、Montanaro，附录 D，定理 5、式 (S77)](https://arxiv.org/pdf/1709.03353#page=17)已给出保真度版本的这个设计。所有稳定子的平均为 $|\psi\rangle\langle\psi|$，故单次拒绝概率为 $d(1-\langle\psi|\tau|\psi\rangle)/(2(d-1))$。在备择下它至少为 $\epsilon^2/2$，因为对 $\tau$ 作纯态谱分解再用迹距离的凸性及平方根的凹性即得 $D_{\rm tr}(\tau,|\psi\rangle\langle\psi|)\le\sqrt{1-\langle\psi|\tau|\psi\rangle}$。反过来，取与 $|\psi\rangle$ 重叠平方为 $1-\epsilon^2$ 的另一纯态。即使允许联合测量，$B$ 份副本的输出总变差也至多是两纯张量态的迹距离 $\sqrt{1-(1-\epsilon^2)^B}$。故 $(1-\epsilon^2)^B\le4\delta(1-\delta)$，给出同阶下界。这也说明不能把最坏情形的维度代价解释成每个给定参考态的固有代价。

**其它正交的二结果测量。** 这套证明不需要乘法封闭性。设 $d\ge2$，给定全部 $M=d^2-1$ 个 Hilbert–Schmidt 正交、无迹、自伴的 $A_i$，其中 $\|A_i\|_{\rm op}\le1$，$c_i=\operatorname{Tr}(A_i^2)/d\ge\gamma>0$。每次只允许从这个字典选取一个效应对 $(I\pm A_i)/2$。则对固定 $\gamma$ 以及 $0<\epsilon\le\gamma^2/64$，开头的三种最坏情形仍有同一量级，常数可依赖 $\gamma$。当 $\gamma=1$ 时，每个效应对由两个等秩的互补投影组成。

上界用 $\sum_i(\operatorname{Tr}(A_i(\tau-\omega))/2)^2\ge\gamma\epsilon^2$。下界以 $B_i=A_i/c_i$ 代替构造中的 $P_i$，所以 $\operatorname{Tr}(A_i B_j)/d={\bf1}_{i=j}$。取 $\rho=16\epsilon^2/(\gamma^2 M)$。网点方差和至多为 $d/\gamma$，式 (4) 仍然成立。矩阵集中参数满足 $\sigma^2\le(1+o(1))Mp/\gamma^2$，$v^2\le4dpb/\gamma$，$R(Y_0)\le2/\gamma$。将 $E$ 中算子范数阈值改为 $3\sqrt{Mp}/\gamma$，用 $\operatorname{Tr}(B_i^2)\ge d$ 可得迹距离至少 $\gamma\sqrt{Mp/k}/8>\epsilon$，归一化扰动的算子范数则至多 $3\sqrt{128}\epsilon/\gamma^2<1$。有界 $u$ 时用 $(I+2\epsilon B_i)/d$，由 $\operatorname{Tr}(A_iB_i)=d$ 得 $\|B_i\|_1\ge d$。若允许从所有二结果测量中任选，字典限制失效，这个下界不再适用。

## 给 Pauli 字典增加多少个设置才有用？

**补充测量定理。** 先保留 $M=d^2-1$ 个非恒等 Pauli 可观测量，再允许设计者预先添加至多 $L$ 个二结果测量。每个设置可重复使用，每份独立副本仍只给一个符号。添加的集合在设计时固定，之后允许随机抽取和分批选择。对 $1\le L\le M$，记

$$
  Q=M/L,\qquad J_0=\Lambda_1(M)\Lambda_R(M).
$$

当两类错误各至多 $1/4$ 时，在全部补充集合和使用策略中优化的最少副本数为

$$
 \Theta\!\left(\frac{M}{\epsilon^2}\min\{J_0,Q\}\right).
 \tag{8}
$$

这里的三种最坏情形、$\epsilon$ 范围和轮次与开头相同。常数对 $L,R$ 一致。上界只需秩各为 $d/2$ 的互补投影对，且 $Q$ 这一项只用一批即可达到。下界允许添加任意效应对，包括不等秩、非投影的情形。补充集合须独立于待检验的未知态和抽表所用的随机种子。若只要求每次运行中实际选取的不同测量不超过 $L$ 个，却允许从所有效应中重新随机设计，它们所组成的事前集合可大得多。

因此增加一个设置时仍保留原来的量级，增加任意固定比例则可完全去掉对数项。固定比例的结论有一个直接的高置信度版本。独立平行重复和下面的任意二结果下界给出 $\Theta_\alpha(MH/\epsilon^2)$，其中 $L\ge\alpha M$。式 (8) 本身只针对常数错误概率。**开放问题。** 对 $L=o(M)$、$H$ 随 $M$ 增长的情形，独立重复给出上界，但匹配下界需另证。全部比较都按副本计，一般酉变换可能需要同一副本内的纠缠操作。

### 1. 任意二结果测量的基准下界

给定一份副本上的任意效应 $0\preceq E\preceq I$，令 $x=\operatorname{Tr}(E)/d$、$b_i=\operatorname{Tr}(E P_i)/d$。分别用 $E$ 及 $I-E$ 得 $|b_i|\le\min(x,1-x)$。正交性给出

$$
 \sum_i b_i^2=\operatorname{Tr}(E^2)/d-x^2\le x(1-x).
$$

与零假设比较，备择 $(I+2\epsilon P_i)/d$ 下的正号概率是 $x+2\epsilon b_i$。用卡方散度上界伯努利的反向相对熵，对全部 $i$ 求和，单次至多 $4\epsilon^2/(1-2\epsilon)^2$。若 $x=0,1$ 则没有贡献。以零假设为参照，允许每一步由历史决定效应。链式法则给出的相对熵之和仍至多 $O(B\epsilon^2)$，每个备择的二元决策则需要 $\Omega(H)$，给出 $B\gtrsim MH/\epsilon^2$。

### 2. 一批达到 $O(MQ/\epsilon^2)$

取 $A=U\,\mathrm{diag}(I_{d/2},-I_{d/2})U^*$，$U$ 为 Haar 酉。用 $P_i/\sqrt d$ 作无迹自伴矩阵的 Hilbert–Schmidt 正交标准基，将无迹自伴单位向量 $X$ 写为坐标 $x\in\mathbb R^M$，即 $\|X\|_{\rm HS}=\|x\|_2=1$。令随机行 $g$ 满足

$$
 g\cdot x=\sqrt{M/d}\operatorname{Tr}(A X).
$$

**一维投影。** 上式有均值 0、方差 1 和统一的次高斯尾。因 $A$ 与 $-A$ 同分布，均值为零。$\mathbb E[\operatorname{Tr}(A X)^2]$ 在酉共轭下不变，限制到对角矩阵后是特征值的对称二次式，在无迹子空间上是平方范数的常数倍。取正交标准基求和，用 $\operatorname{Tr}(A^2)=d$ 得该常数为 $d/M$。

为直接核对尾界，令 $F=\operatorname{Tr}(A X)$，$B$ 遍历含恒等的全部 $d^2$ 个归一化 Pauli 矩阵 $P/\sqrt d$。固定 $B$ 时 $F_B(t)=\operatorname{Tr}(e^{itB}Ae^{-itB}X)$ 与 $F$ 同分布。利用 $\sum B^2=dI$，$\sum B A B=\operatorname{Tr}(A) I$ 及正交性，

$$
 \sum_B F_B''(0)=-2dF,\qquad
 \sum_B F_B'(0)^2=\|i[A,X]\|_{\rm HS}^2\le4 .
$$

第二个求和恒等式由 $i[A,X]$ 自伴得到，Pauli 共轭恒等式可逐比特验证。对 $\mathbb E\exp(\lambda F_B(t))$ 关于 $t$ 求二阶导并求和，两次微分均可在有限维紧集上交换。由其恒为常数，$\lambda>0$ 时 $\varphi(\lambda)=\mathbb E e^{\lambda F}$ 满足 $\varphi'(\lambda)\le2\lambda\varphi(\lambda)/d$。故 $\mathbb E\exp(\lambda g\cdot x)\le e^{\lambda^2}$。这也给出统一的四阶矩上界，从而由二阶矩法，$\Pr(|g\cdot x|\ge1/2)\ge c_1>0$。

**固定补充集合。** 独立抽 $L$ 行得到 $G$，相应的 $A_j$ 就是补充设置。令 $D=\log(eM/L)$，$s=\lfloor c_0L/D\rfloor$，其中 $c_0>0$ 足够小。若 $s=0$ 则 $J_0\lesssim Q$，直接用 Pauli 检验即可。确实 $L<D/c_0$ 给出 $M<Q\log(eQ)/c_0$，故 $\Lambda_1(M)^2\lesssim Q$。其余情形有 $s\log(eM/s)\asymp L$，并且其上界常数可随 $c_0$ 减小而任意小。以下两项可同时成立。

1. 对每个 $1\le k\le M$，每个至多 $k$ 个非零坐标的 $x$，
   $\|Gx\|_2\le C[\sqrt L+\sqrt{k\log(eM/k)}]\|x\|_2$。
2. 对每个至多 $s$ 个非零坐标的单位 $x$，至少 $c_2 L$ 行满足 $|g_j\cdot x|\ge c_2$。

对第一项，固定单位向量的平方读数有统一指数矩，故 $\Pr(\|Gx\|_2\ge C\sqrt{L+t})\le e^{-2L-2t}$。取 $t=C'k\log(eM/k)$，在每个 $k$ 维坐标子空间取大小至多 $5^k$ 的 $1/2$ 网，至多有 $(eM/k)^k$ 个子空间。并界后用网点上限的两倍控制各自算子范数。取 $C'$ 大，失败概率小于 $1/4$。对第二项，固定网点至少有 $c_1 L/2$ 行超过 $1/2$ 的失败概率至多 $e^{-c_3 L}$。在所有 $s$ 维坐标子空间取足够小固定网距 $\zeta$，总网点数至多 $(3e M/(\zeta s))^s$。由第一项，移动距离 $\zeta$ 带来的读数变化的二范数至多 $C'\zeta\sqrt L$，因此超过 $1/4$ 的变化只能发生在少于 $c_1L/4$ 行。先固定 $\zeta$ 再取 $c_0$ 小，并界成功概率为正。以下固定这样的 $G$。

**从固定集合得到检验。** 令 $x$ 是 $(\tau-\omega)/\|\tau-\omega\|_{\rm HS}$ 的坐标，$x_{(k)}$ 是坐标绝对值从大到小的第 $k$ 项。取前 $s$ 项为 $y$，其余按 $k=s,2s,4s,\ldots<M$ 划块 $I_k$，第 $k$ 块是第 $k+1$ 至 $\min(2k,M)$ 项。

要么至少 $c_4 L$ 个补充设置有 $|g_j\cdot x|\ge c_4$，要么

$$
 \sum_k k\sqrt{\log(eM/k)}\,x_{(k)} \ge c_5\sqrt L .
 \tag{9}
$$

事实上，若 $\|y\|_2\ge1/2$ 且第一种情形不成立，由第二项性质和三角不等式，$\|G(x-y)\|_2\gtrsim\sqrt L$。对各块用第一项性质，因 $k\log(eM/k)\gtrsim L$ 且 $\|x_{I_k}\|_2\le\sqrt{k}\,x_{(k)}$，得到 (9)。若 $\|y\|_2<1/2$，则 $\sum_k\|x_{I_k}\|_2\ge\|x-y\|_2\ge1/2$，同样推出 (9)。

每次用两个待比较态的随机选择与符号翻转得到均值为 $\operatorname{Tr}(A(\tau-\omega))/2$ 的符号。第一种情形下，均匀抽取常数个补充设置，各重复 $C M/\epsilon^2$ 次即可，因为至少常数比例的均值绝对值达到 $c_4\epsilon/\sqrt M$。若 (9) 成立，由 $\sum_k(k/M)^{1/4}\le C$，某个 $k$ 有至少 $k$ 个原 Pauli 均值的绝对值达到

$$
 \theta_k=c_6\epsilon\,
 \frac{\sqrt L\,(k/M)^{1/4}}{k\sqrt{\log(eM/k)}} .
$$

这里用了 $\|\tau-\omega\|_{\rm HS}\ge2\epsilon/\sqrt d$。其中 $x$ 只用于证明，检验无需知道它。将补充设置与所有尺度的原设置并行安排，任一经验均值绝对值越过相应阈值即拒绝。对每个 $k$ 独立均匀有放回抽 $C M/k$ 个原设置，各重复 $C'\theta_k^{-2}\log(eM/k)$ 次，比对经验均值绝对值与 $\theta_k/2$。对补充设置也取相应阈值的一半。备择中至少一个有关设置被抽中的概率可任意接近 1，Hoeffding 界可将每个原设置的误差压到 $\gamma(k/M)^3$，对全部设置求和仍为 $O(\gamma)$。总代价至多

$$
 \frac{C M}{\epsilon^2}
 +\frac{C M^2}{L\epsilon^2}\sum_k\sqrt{k/M}\,\log^2(eM/k)
 \ \le\ \frac{C'MQ}{\epsilon^2}.
$$

所有分配都可在一批内预定。与原 Pauli 上界取较小者得到 (8) 的上界。这里固定的是备选集合，检验者实际使用的测量表依然随机。

### 3. 下界先把补充设置的信号消掉

设 $J=J_0\wedge Q$。若 $Q<16$ 或 $M$ 有界，基准下界已经足够。以下 $Q\ge16$ 且 $M\to\infty$。令两类错误各至多 $\delta_0=1/4$。

仍用最大混合态为零假设。在预算为 $B$ 的给定策略下，记 $T_i$ 为原 Pauli 测量次数。只保留零假设下 $\mathbb E_0T_i\le 2 B/M$ 的原坐标，重编号为 $1,\ldots,N$，其中 $M/2\le N\le M$。每个补充测量只取正号效应 $E$，用 $(\operatorname{Tr}(E P_i)/d)_{i=1}^N$ 作为其系数向量。这些向量张成一个至多 $L$ 维的实子空间，记其正交投影为 $P$，元素为 $P_{ji}$，$h_j=P_{jj}$。本节的 $P$ 是坐标空间中的投影，$P_i$ 仍为量子可观测量。对每个 $j$ 定义权重

$$
 w_j=\sum_i (P_{ji}^2+h_j{\bf1}_{i=j})T_i,\qquad
 \mathbb E_0\sum_j w_j=2\sum_i h_i\mathbb E_0 T_i\le 4B/Q.
 \tag{10}
$$

取 $\rho=16\epsilon^2/N$，假设 $\rho B\le cJ$，$0<c\le1$ 待定。令 $p=8\rho k$，$k$ 遍历满足

$$
 M^{-1/4}\le p\le M^{-1/8}
$$

的二的整数次幂，仍有 $\asymp\log M$ 个尺度。令 $\pi$ 为前文的独立三值先验，$U_i\in\{0,\pm1\}$，非零概率 $p$，符号对称。用

$$
 Z=\sum_i[(I-P)U]_i P_i,\qquad
 \tau=\frac{I+Z/\sqrt k}{d}.
 \tag{11}
$$

在这个先验中，全部补充测量和未保留的原测量都与零假设同分布。余下各流的目标均值是 $[(I-P)U]_i/\sqrt k$。暂将该值截到 $[-1/2,1/2]$，使所有潜在参数均给出良定义的经典实验。

对每个尺度，(11) 以 $1-o(1)$ 概率对应物理上分离的状态，且无需截断。事实上，写 $Z=\sum_j U_j B_j$，$B_j=\sum_i(I-P)_{ij}P_i$。由正交投影收缩性，对任何 $v$ 有 $\sum_j\|B_jv\|_2^2\le N\|v\|_2^2$。从而 $\sigma^2\le Np$，$v(Z)^2\le dp$，$R(Z)\le\sqrt d$。由前述 Brailovskaya–van Handel 推论 2.17 取 $3\log d$，因 $Np\gtrsim M^{3/4}$，以 $1-o(1)$ 概率有 $\|Z\|_{\rm op}\le3\sqrt{Np}$。另有

$$
 \mathbb E\|(I-P)U\|_2^2=(N-\operatorname{rank}P)p\ge7Np/8,
 \qquad \operatorname{Var}(\|(I-P)U\|_2^2)\le3Np.
$$

方差直接展开二次型，对角项至多 $Np$，其余至多 $2p^2\|I-P\|_{\rm HS}^2$。因此 $\operatorname{Tr}(Z^2)/d\ge3Np/4$ 以高概率成立。与前文相同，$\|Z/\sqrt k\|_{\rm op}\le3\sqrt{128}\epsilon<1$，迹距离大于 $\epsilon$。为确保每个均值绝对值小于 $1/2$，还可在上面的集中估计中取 $(2+o(1))\sqrt{Np}$，因为矩阵界余项趋零。此时 $(2+o(1))\sqrt{128}\epsilon<1/2$。所有估计对尺度和补充集合统一。

### 4. 同时控制直接读数与投影带来的读数

沿零假设路径，在每个保留坐标上定义一个停止规则。规则只用于分析，实际策略不作改动。每一坐标 $j$ 都有自己的停止时刻，截至这个时刻，**所有**坐标已读取的符号都计入记录。由符号触发时包括触发那一次，由分配决定提前停止时不包括即将读取的符号。记 $T_j^*$ 为在 $j$ 停止前读取 $j$ 的次数，$w_j^*$ 为相同时间内按 (10) 计的权重。$G_j,D_j,L_j^\pm$ 分别为只在第 $j$ 个流上计算、停在 $T_j^*$ 的似然平均、似然半差和两个似然。规则在实验结束前触发的坐标组成 $F$，同时触发时也计入。对 $j\notin F$，$T_j^*=T_j$ 且 $w_j^*=w_j$。

下面证明能预先选定一个尺度 $k$，使 $w_j^*\le k$，$|D_j|\le G_j\le 2b$，$b=M^{1/64}$，并有

$$
 \mathbb E_0\!\left[A+V_0\right]\le C c+o(1),\qquad
 A=p\sum_{j\in F}G_j,\qquad
 V_0=p\sum_j G_j w_j^*/k.
 \tag{12}
$$

每个流在自身读数上的最大停深还满足 $T_j^*\le C k\log M$。与式 (1) 一样，判断某一步要不要停止只用已知信息。补充测量以及未保留测量的随机性可事先给出。

**不限轮数或 $\Lambda_R(M)$ 低于充分大的绝对常数。** 令 $S_{jt}$ 为第 $j$ 个流的前 $t$ 项和。第 $j$ 个流在 $\max\{\sqrt t,|S_{jt}|\}\ge\sqrt k$ 时停止，或在下一次全局读取将使 $w_j$ 超过 $k$ 之前停止，取先发生者。此时 $G_j\le e^2$。对第一种触发，路径上把 $p$ 按所有尺度相加，至多为 $C\rho(T_j+\max_{t\le T_j}S_{jt}^2)$，取期望后由停止鞅的 Doob 二阶不等式至多为 $C'\rho\mathbb E_0 T_j$。第二种触发和 $V_0$ 在每个尺度合计至多为 $C\rho\sum_j w_j$。对尺度取平均，再用 (10)，得 (12)。

**其余轮数。** 写 $D_0=\log M$，$a_r=\alpha\Lambda_{R-r+1}(M)$，$1\le r\le R$。取 $\alpha$ 足够小，只需考虑 $a_1$ 大于固定常数。第 $r$ 批的开始，若该批结束后自己的累计次数将达到 $a_rk$，或自己的累计权重将超过 $k$，则在本批前停止。另在任一 $L_{jt}^{\pm}$ 首次达到 $b$ 时停止。仍有 $G_j\le2b$。本批前的判断符合批次限制。

由自身次数触发的 $A$ 对全部二进制尺度的期望之和，至多是式 (1) 证明中的越界批次总和 $C\rho B/\Lambda_R(M)$。这是因为之前未触发意味着前一累积深度小于 $a_{r-1}k$。似然阈值触发的 $A$ 在每个尺度的期望至多为 $C e^{C a_R}\rho B/b=o(1)$，同式 (2)。

剩下权重触发和 $V_0$。令 $\Delta w_{jr}$ 为第 $r$ 批计划给 $w_j$ 增加的权重，$t$ 为批前第 $j$ 个流的累计读数。这两类费用之和的期望至多为

$$
 C\sum_{j,r}\mathbb E_0
       p G_{jt}\,{\bf1}_{j\text{ 于批前仍在继续}}\,
            \min\{1,\Delta w_{jr}/k\}.
 \tag{13}
$$

若下一批将超过权重阈值，则之前各批已分配的权重加本批计划增量至少为 $k$，截到 1 的增量相加也至少为 1。对已付各批的权重用鞅性将最终的 $G_j$ 换成批前的 $G_{jt}$，本批可能因另一个阈值提前停止，这只会减小所需上界。具体地，最终权重触发的指示量加 $w_j^*/k$ 逐路径不超过 (13) 中该坐标所有增量截断之和的两倍。先乘最终 $pG_j$ 再将每一项条件化到批前即可。这里的指示函数在本批判断之前取值。

把 $G_{jt}$ 换成 1，每尺度合计至多 $C\rho B/Q$。对剩余部分，首批为零，其余批在该事件上 $t<a_{R-1}k$。利用[似然差界](stopping.tex)及

$$
  \sum_{k\ {\rm dyadic}}\sqrt k\,\min(1,w/k)\le C\sqrt w
$$

可知，对固定 $j,r$ 的所有尺度求和，剩余项的绝对值至多

$$
 C\rho e^{C a_{R-1}}
 \mathbb E_0\!\left[\sqrt{t\,\Delta w_{jr}}\exp(S_{jt}^2/(16t))\right].
$$

在 $t=0$ 取零。跨坐标和批次用 Cauchy–Schwarz、停时引理及 (10)，总和至多 $C\rho B e^{C a_{R-1}}\sqrt{R/Q}$。除以尺度数后，

$$
 \frac{e^{C a_{R-1}}\sqrt{R/Q}}{D_0}
 \ \lesssim\ \frac1Q+\frac{1}{D_0\Lambda_R(M)} .
$$

确实，$R\ge2$ 时 $a_{R-1}=\alpha\log D_0$，在本情形 $R,\Lambda_R(M)=O(\log D_0)$，故 $e^{C a_{R-1}}\sqrt{R\Lambda_R(M)/D_0}$ 有界，再用算术几何均值不等式。$R=1$ 无此项。全部费用对尺度平均给出 (12)。

### 5. 控制投影前后记录的似然差

固定满足 (12) 的尺度。先引入每个坐标与投影相应的停止得分

$$
 Z_j^*=\frac1{\sqrt k}\sum_{\text{在 }j\text{ 停止以前的原读数 }(i,t)}
                       P_{ji} X_{it}.
$$

求和只涉及保留坐标。记
$V_1=p\sum_jG_j (Z_j^*)^2$ 及 $W_0=p\sum_j D_j Z_j^*$。则

$$
 \mathbb E_0 V_1\le4\,\mathbb E_0 V_0,\qquad
 \mathbb E_0 W_0\le \mathbb E_0 V_0.                  \tag{14}
$$

事实上，用 $L_j^\pm$ 改变测度，仅第 $j$ 个流在停止以前改为均值 $\pm1/\sqrt{k}$。在改变后的测度下，$Z_j^*$ 为均值零鞅的终值加上漂移 $\pm h_jT_j^*/k$，该鞅的可预测二次变差至多 $w_j^*/k$。又因 $h_jT_j^*/k\le w_j^*/k\le1$，漂移平方也至多 $w_j^*/k$。对两个方向取平均和半差分别给出 (14)。

以下在零假设记录上逐点计算。先用**投影以前**的独立符号先验，并限制 $F$ 上的 $U_j=0$。其未归一化似然记为 $Z_0$，归一化后的系数分布仍记作 $\Pi$，参数 $q_j,\theta_j$ 如式 (6) 后。令

$$
  D_0'=p^2\sum_j[(G_j-1)^2+D_j^2],\qquad
  B_0'=\left|p\sum_j(G_j-1)\right|.
$$

由沿实际读取顺序的两个鞅增量及 $G_j\le2b$ 的停时限制，
$\mathbb E_0[D_0'+(B_0')^2]\le C p^2 b^2 B/k=o(1)$。不同坐标的末值不要求独立。对数展开给出

$$
    -\log Z_0\le C(D_0'+A+B_0').                     \tag{15}
$$

注意这里不能再用式 (3) 的 $Mp^2b^2$ 粗界。

**投影均值的调整。** 以至少 $1-M^{-5}$ 的零假设概率，可以取一组乘积边缘 $\nu$，令 $m_j=\mathbb E_\nu U_j$，满足

$$
 \nu(U_j\ne0)\le q_j,\quad
 \|Pm\|_\infty\le \kappa=C p b\log M,\quad
 \operatorname{KL}(\nu\|\Pi)\le A+C D_0'+o(1).         \tag{16}
$$

证明复用式 (4)–(7)。将自伴矩阵 $W$ 换为实向量 $w$，对偶中使用 $\ell_1$ 范数，将 $\operatorname{Tr}(WP_j)$ 换为 $(Pw)_j$。式 (5) 的方差上限为 $V=C b^2\log M$。高斯收缩后的上确界为 $r\sqrt{\pi V/2}\,\|Pg\|_\infty$，$Pg$ 的各分量方差至多 1。对 $\lambda>0$，其指数矩至多 $2N\exp(C\lambda^2 r^2 V)$，故每个半径下仅需 $C r b\log M$ 的界就能把失败概率压至 $M^{-7}$。对 $[M^{-2},M^2]$ 的二进制半径取并界可使失败概率低于 $M^{-5}$，得到所有 $w$ 同时满足

$$
 p\sum_j D_j\tanh((Pw)_j)\le \kappa\|w\|_1+o(1).
$$

更小半径用首个球的界，更大半径用 $2p bN$。标量对偶成本保留二次项为 $\phi_j(z)\le q_j\theta_j\tanh z+C(q_j\theta_j)^2$，这是在 $s\le1$ 的情形对 $-\log(1-q_j\theta_j\tanh z)$ 做二阶估计即可。又 $|q_j\theta_j-pD_j|\le2p^2 |D_j(G_j-1)|$ 对 $j\notin F$ 成立。补回 $F$ 仍至多花费 $A$。以上给出 (16)。

**比较实际投影似然。** 写 $\mathcal L$ 为先验 $\pi$ 下 (11) 及符号截断的真实混合似然，相对于零假设。固定系数时，原坐标的虚拟未投影均值是 $u_i=U_i/\sqrt k$，投影带来的减量是 $v_i=(P U)_i/\sqrt k$。记 $[z]$ 为截到 $[-1/2,1/2]$。对 $X=\pm1$ 及 $|u|\le1/4$ 有

$$
 \log\frac{1+X[u-v]}{1+Xu}\ge -Xv+uv-Cv^2-Cu^4 .
 \tag{17}
$$

若 $|v|\le1/4$，在 $u$ 处展开对数，线性项为 $-Xv+uv+O(u^2|v|)$。其余情形用左侧有统一下界且 $|v|\le 4v^2$。若 $R(U)$ 是固定系数下投影截断后的似然与未投影似然之比，则 $\mathcal L\ge Z_0\mathbb E_\Pi R(U)$。以 $\nu$ 换测度并用 Jensen 不等式给出 $-\log\mathbb E_\Pi R(U)\le\operatorname{KL}(\nu\|\Pi)-\mathbb E_\nu\log R(U)$，从而

$$
 -\log\mathcal L\le -\log Z_0+\operatorname{KL}(\nu\|\Pi)
        +\sum_j m_j Z_j^*
        -\sum_i T_i\mathbb E_\nu[u_i v_i]
        +C\sum_i T_i\mathbb E_\nu v_i^2+C B/k^2 .
 \tag{18}
$$

这里 $Z_j^*$ 可用停止得分，因为 $F$ 上 $m_j=0$，其余下标均看到了整条记录。$Z_0$ 只累计 $F$ 上系数为零的那部分先验，所以 (18) 的方向是上界。

利用 (16) 的均值限制、坐标独立及 $q_j\le2pG_j$，

$$
 \sum_i T_i\mathbb E_\nu v_i^2
 \le B\kappa^2/k+\frac1k\sum_{j\notin F} q_j\sum_iP_{ji}^2 T_i
 \le o(1)+2V_0 .
$$

这里 $B\kappa^2/k=O(\rho B\,p b^2\log^2 M)=o(1)$。另有
$k\mathbb E_\nu[u_i v_i]=h_i\operatorname{Var}_\nu U_i+m_i(Pm)_i$。方差项非负，均值项用 $|m_i|\le4pb$，故负号下总贡献至多 $4Bpb\kappa/k=o(1)$。最后 $B/k^2=O(\rho B/(Np^2))=o(1)$。

线性得分项与 $W_0$ 的差也受控。给定非零时符号的相对熵和非零概率的二元相对熵分解，结合 Pinsker 不等式、$\nu(U_j\ne0)\le q_j$ 以及前文二元相对熵的二阶界，给出

$$
 (m_j-q_j\theta_j)^2\le C q_j \operatorname{KL}(\nu_j\|\Pi_j).
$$

因此，在 $j\notin F$ 上将 $m_j$ 换成 $q_j\theta_j$，得分差至多 $C\sqrt{V_1\operatorname{KL}(\nu\|\Pi)}$。再换成 $pD_j$，利用 $|D_j|\le G_j$ 得

$$
 \sum_{j\notin F}\frac{(q_j\theta_j-p D_j)^2}{pG_j}
 \le C p^3 \sum_j G_j(G_j-1)^2\le C pb D_0'.
$$

补回 $F$ 只增加至多 $\sqrt{A V_1}$。这些步骤均为逐点的 Cauchy–Schwarz 不等式。合并 (15)–(18) 得

$$
 -\log\mathcal L\le W_0+C(A+V_0+V_1+D_0'+B_0')+o(1)
$$

在 (16) 的好记录上成立。取期望前还要处理其余记录。全部参数为零的先验质量至少 $(1-p)^N$，故总有 $-\log\mathcal L\le2Np$。同时
$\mathbb E_0 W_0^2\le2Npb\,\mathbb E_0 V_1$。由 Cauchy–Schwarz，删去概率至多 $M^{-5}$ 的记录对 $W_0$ 的期望影响为 $o(1)$。从而由 (12)、(14) 得到

$$
 \mathbb E_0[-\log\mathcal L]\le C c+o(1).
$$

然而 (11) 以 $1-o(1)$ 概率是有效分离态，零假设与该混合实验的接受概率至少相差 $1-2\delta_0-o(1)$。这与 Pinsker 不等式矛盾，取 $c$ 足够小即证 (8)。式 (18) 中按记录临时选择的边缘只用于估计一个固定先验的似然，没有对检验过程施加额外的独立性限制。

**方法上的先例。** [512 Lab，附录 G.3–G.4](https://zenodo.org/api/records/25391007/files/model-selection.pdf/content)已用最大部分和、停时和跨批次尺度求和，[先例笔记](prior.md)详述差别。式 (12)–(14) 还须同时控制补充测量投影引入的权重和停止得分。[Wang，定理 3.1](https://arxiv.org/pdf/1403.5969#page=9)对独立高斯元素的矩阵证明了删除一部分测量后仍有统一奇异值下界。[Aubrun、Lancien，定理 4.3](https://arxiv.org/pdf/1309.6003#page=8)用有限个秩一方向构造一个具有 $O(d^2)$ 个结果的测量，同时近似所有方向的可区分性。这里需要保留原 Pauli 字典，每次仍只报告二值投影的一个结果。上述存在性构造不主张稀疏向量上的随机矩阵界本身是新的。

### 如果只添加由少量 Pauli 项组成的可观测量

此处恢复开头的 $u=\max(1,M/H)$、$J=\Lambda_1(u)\Lambda_R(u)$，与式 (8)–(18) 中临时使用的 $J$ 区分。对任意允许的二结果测量，把其效应写成 $(I\pm A)/2$，将 $A$ 展开为 $\mu I+\sum_i a_i P_i$。如果全部可选测量都满足 $\sum_i|a_i|\le K(1-|\mu|)$，$K\ge1$，则不论可选项数目多少，三种检验都有下界

$$
  \Omega\!\left(\frac{MH}{\epsilon^2}\max\{1,J/K^2\}\right).
$$

上面的任意二结果下界处理 $K^2\ge J$ 或 $u$ 有界的情况。其余情形使用式 (1)–(7) 中的符号实验，把 $\rho$ 改成 $16K^2\epsilon^2/M$。让第 $i$ 个符号流的虚拟均值为 $U_i/\sqrt k$，量子备择则为

$$
 \frac1d\left(I+\frac1{K\sqrt k}\sum_i U_iP_i\right).
$$

模拟一次 $A$ 读数时，以概率 $|a_i|/K$ 选择下标 $i$，读取一个虚拟符号并乘以 $\operatorname{sign}(a_i)$。剩余概率 $r=1-\sum_i |a_i|/K$ 满足 $r\ge|\mu|$。这部分若出现就独立输出均值 $\mu/r$ 的符号，若 $r=0$ 则无需输出这部分。模拟结果有正确均值，批内抽取的下标可以预定，最多消耗一个虚拟读数。模拟用的辅助随机数放在零假设记录中，检验只见最终的符号。

这里 $\rho$ 可以大于 $1/u$，故须重查式 (1) 的尺度。由 $K^2\le J\le\Lambda_1(u)^2$，最小 $k$ 至少为常数倍 $u^{1/5}/\Lambda_1(u)^2$，仍趋于无穷。尺度区间两个端点的比值仍为 $u^{2/15}$，故调和权重和及二进制尺度数仍为 $\asymp\log u$。这两点是式 (1) 对该限制的全部使用。其后估计只使用 $p$ 所在区间、$p/k=8\rho$、$B\rho\le cHJ$。事件 $E$ 中的算子范数和迹距离换算依据 $Mp/(K^2k)=128\epsilon^2$，与主证明一致。这给出所示下界，常数对 $K$ 一致。

特别地，若 $A$ 无迹且展开中最多有 $s$ 个非零 Pauli 系数，则 $\sum a_i^2=\operatorname{Tr}(A^2)/d\le1$，可以取 $K=\sqrt s$。因此在保留原 Pauli 字典的前提下，即使加入任意多个固定稀疏度的无迹测量，最坏开销仍是原来的量级。由此可区分补充多少选择与每个选择能结合多少方向。这是一个必要条件，尚未给出每种稀疏度下的最优设计。

## 原推论的核算与先例边界

以下按可公开核对的版本记录。这里核对了命题、观测模型和用到的推导步骤，未试图为引文中的全部证明作保证。

- **随机矩阵界。** [Chen 等，式 (2)，第 3 页](https://arxiv.org/pdf/2302.03394v1#page=3)确实从含恒等的全集有放回抽取，[定理 III.1，第 5 页](https://arxiv.org/pdf/2302.03394v1#page=5)允许误差参数 $1/2$。在原推论的常数置信度先验中，$m\le 2M^{1/3}$ 时重复或恒等的概率至多 $O(M^{-1/3})$。条件化到无重复、无恒等时只须将坏事件概率除以保留概率，这是乘性修正。原先验以外的高置信度尺度可以大得多，不能直接沿用这个碰撞估计。[Brailovskaya、van Handel，推论 2.17](https://web.math.princeton.edu/~rvan/tuniv240625.pdf#page=15)直接适用复自伴独立增量。原推论中 $H\le M^{1/25}$、$t=3\log d+2H$ 时最慢衰减的余项 $(Mp)^{-1/6}t^{2/3}$ 为 $O(M^{-1/150})$，且 $4de^{-t}=4d^{-2}\delta^2$。因此原来这段范围的变换无误。
- **Yu 的两个版本。** [2020 年 arXiv 稿第 2–4 页](https://arxiv.org/pdf/2009.11518v1#page=2)的算法 1 已是同一查询型二元集合检验。第 4 页的 Pauli 系数归约与本地上界相符，原文距离用完整迹范数。第 4–5 页的单个隐藏方向只给出 $\Omega(4^n/\epsilon^2)$。对该单方向族写的自适应无益，不能直接用到所有物理备择。该段须排除恒等，并使备择落入所写严格大于的间隔，可把振幅加倍。上面的单次散度求和给出不依赖原文直觉的证明。[作者主页](https://sites.google.com/site/nengkunyu/)与 [arXiv 版本记录](https://arxiv.org/abs/2009.11518)只有 2020 年稿。
- **仍有的优先权风险。** [IEEE 发表版](https://ieeexplore.ieee.org/document/10109868/)的[校方记录](https://opus.lib.uts.edu.au/handle/10453/175891)标记为关闭访问。[作者摘要的公式记录](https://api.openalex.org/works/W4367277180)给出 $O(4^n\min\{n^4,n^3+\log^3(1/\epsilon)\}/\epsilon^2)$，同时说明 $O(4^n/\epsilon^2)$ 不足。公开可读信息不能确定更强下界的对数次数和反馈限制。[Liu 的 Cornell 博士论文，第 162 页](https://ecommons.cornell.edu/server/api/core/bitstreams/985ae71b-e22c-43a6-8032-786c6097bfa0/content#page=176)把 Yu 归到随机非自适应，[第 230 页、推论 9.1.4](https://ecommons.cornell.edu/server/api/core/bitstreams/985ae71b-e22c-43a6-8032-786c6097bfa0/content#page=244)还把自适应 $\Omega(d^2/\epsilon^2)$ 写作依赖猜想的潜在进展。这是有关当时理解的旁证，不能代替期刊原文。最需避免的是自称首次证明超常数开销或首次证明单批下界。
- **随机表和固定表。** [Liu、Acharya，§1.1–1.3、定理 1.1–1.3，第 5–7 页](https://arxiv.org/pdf/2408.17439v1#page=5)区分固定测量表、随机非自适应表和反馈选择。任意随机二结果测量的最坏情形是 $\Theta(d^2/\epsilon^2)$，固定表的 Pauli 或一般二结果测量是 $\Theta(d^3/\epsilon^2)$，均针对常数错误率。[第 21 页引理 7.2、式 (14)–(15)](https://arxiv.org/pdf/2408.17439v1#page=21)确认符号正面概率差的二范数是态之差 Hilbert–Schmidt 范数的 $\sqrt d/2$ 倍。该页 Fact 7.1 把 $P^2$ 误写为 $P$，原推论直接得到的 $P^2=I_d$ 正确。
- **完整局部基和自适应范围。** [Acharya、Dharmavarapu、Liu、Yu，2026 年 v4，第 2–3 页定理 1.1–1.3 和推论 1.4](https://arxiv.org/pdf/2608.18839v4#page=2)报告随机 Pauli 基上界和允许跨副本反馈的逐比特乘积测量下界，忽略 $n$ 多项式后为 $(\sqrt{10})^n/\epsilon^2$。文中误差概率因子的上界与常数风险下界应分开读。[第 5 页 §2.1](https://arxiv.org/pdf/2608.18839v4#page=5)明确单个 Pauli 读数只涉及一个系数，整基测量则可以利用同一输出字符串的多种奇偶积。其一般 $k$ 结果下界在 $k=2$ 仅给出基准阶。另一种模型见 [Zhang，2026 年 v1.1，定理 1、§2.1](https://doi.org/10.5281/zenodo.25248174)及[作者公开稿](https://yuxuanzhang1995.github.io/assets/pdf/agentic/adaptive-pauli-state-certification-v1.pdf#page=1)，每次读单个量子比特，可以继续读取同一份副本中剩余的比特。其固定维度相对近似算法不直接适用于这里只保留一个符号的模型。
- **随机扰动已有先例。** [Acharya 等，2025 年，定义 5.1、定理 5.2–5.3](https://arxiv.org/pdf/2507.22001#page=11)与[2026 年 v4，定义 5.2 和定理 5.3](https://arxiv.org/pdf/2608.18839v4#page=18)已经在正交方向上用独立随机符号和矩阵集中界分析物理可行性。其所引结果要求 $\ell\ge d^{3/2}$ 个方向，未覆盖本地常数置信度下只激活约 $M^{1/5}$ 至 $M^{1/3}$ 个随机方向的情形。另有一个具体常数问题。2025 稿定义 5.1 的正交归一化使扰动的 Hilbert–Schmidt 范数至多 $c\epsilon/\sqrt d$，所以完整迹范数至多 $c\epsilon$。定理 5.2 给出的例子 $c\le1/200$ 不能推出至少 $\epsilon$ 的分离。2026 稿第 18 页的同一小常数只涉及截断概率，仍须另证备择分离。第 19 页又在条件平均后直接去掉逐样本的截断，通常需要控制误差。对任意条件信息 $\mathcal F$，若 $\bar\Delta$ 是只在概率为 $r$ 的集合上缩小的扰动，则 $\mathbb E\|\mathbb E[\bar\Delta-\Delta\mid\mathcal F]\|_{\rm HS}^2\le r c^2\epsilon^2/d$ 可由 Jensen 直接得到。这里没有把这些细节问题推断成对其量级结论的反例。本地由独立的矩阵定理和显式距离不等式导出结论。
- **均方信号的直接算法先例。** [Xu Chen、Xue Ma，2026 年，补充材料 §XV，式 (S52) 后，第 23 页](https://arxiv.org/pdf/2611.33864#page=23)把随机设置的零均值对 $\mathbb E\mu^2\ge q_0$ 归为分尺度重复检验。令 $L_0=\lceil\log_2(2/q_0)\rceil$，$M_0$ 为抽取的总设置数，所列开销为 $O(q_0^{-1}L_0^2\log(2/\delta)\log(4M_0/\delta))$，常数错误率下为三次对数。该段明确引 Yu。§XVI 的被测对象是噪声信道，允许在输入和二值效应上选择，固定错误率的结果隐藏了对数项。
- **其他邻近问题。** [2025 年 STOC 工作，定理 1.1](https://arxiv.org/pdf/2502.18170#page=2)以及 [Goldar 等，2026 年，推论 2](https://arxiv.org/pdf/2604.26043#page=10)分别研究一般态重建和指定结构族的自适应重建。[Acharya 等，2026 年，§1.1](https://arxiv.org/pdf/2609.35547#page=2)在完整 Pauli 基下估计内积，对混合参考 $I/d$ 该内积恒为 $1/d$。[Fawzi、Oufkir、Salzmann](https://arxiv.org/pdf/2409.04189#page=1)的二值 Pauli 字符串模型直接相关，目标是已知纯态的保真度估计。[Savadatti、Zhang，§I](https://arxiv.org/pdf/2611.27724)在 Pauli 约束下用通道的正性优化保真度证书和读数分配。[Chen、Doosti、Sweke、Wadhwa](https://arxiv.org/pdf/2609.08864#page=1)分析公开或私有随机数下的分布式通信，单比特通信并未限制到 Pauli 字典。这些结论的观测或目标不同。

复核追踪了 Yu 的两个题名、作者主页、期刊 DOI 引文、arXiv 全文中的二结果与整基术语、公开稿中的近期自适应检验和有限测量集合。公开搜索仍可能遗漏尚未入库的资料。上面的任意置信度下界、参考态充分条件和补充集合属于本次复核的推导，独立原稿复查与优先权确认是两件不同的工作。
