# 每份量子态只报告一个 Pauli 符号时，反馈轮数值多少？

2026-12-25 · [经典检验的先例](prior.md) · [共享预算主稿](paper.tex) · [停时界](stopping.tex) · [轮次界](rounds.tex)

**更新。** 以下保留最初的短证明。任意置信度和附加测量的结果、审阅与限制见[新的交接](pauli-result.md)。

## 可推导的结论

以下是从本地符号检验及外部随机矩阵定理得到的推论。假定可以独立制备同一量子态的任意多份副本，每份有 $n\ge1$ 个量子比特，$d=2^n$。一次选择一个非恒等 Pauli 张量积 $P$，消耗一份副本，**只返回一个符号**，其两种结果的效应矩阵为 $(I\pm P)/2$。同一份副本不会再提供别的读数。测量序列可以随机化，随机选择对检验者可见。第 $r$ 批的全部测量在读到该批结果前确定。总成本按每条路径使用的副本数计算。

取迹距离 $D_{\rm tr}(\tau,\omega)=\frac12\|\tau-\omega\|_1$。在该接口下，以下三项的最坏情形复杂度相同。

1. 给定参考态 $I/d$，检验 $\tau=I/d$ 对 $D_{\rm tr}(\tau,I/d)\ge\epsilon$。
2. 给定任意参考态 $\omega$ 的完整经典描述，检验相等对相距至少 $\epsilon$，对所有参考态取最坏情况。
3. 两个未知态各有独立副本，每次还可指定取哪一方，检验相等对相距至少 $\epsilon$。两边的副本数相加。

令 $M=d^2-1$，$\Lambda_1(x)=\max(1,\log x)$，$\Lambda_{r+1}(x)=\Lambda_1(\Lambda_r(x))$，$\Lambda_\infty=1$。对 $0<\epsilon\le1/64$、两类错误各至多 $1/4$，本地推导给出的最小预算为

$$
\Theta\!\left(\frac{M}{\epsilon^2}\Lambda_1(M)\Lambda_R(M)\right).
$$

常数对 $R$ 一致，包括逐份反馈。对数在 $M$ 处饱和，因而一批和无限批的成本分别为 $\Theta(4^n n^2/\epsilon^2)$ 和 $\Theta(4^n n/\epsilon^2)$。第二项的下界只需第一个参考态。任意一个给定参考态是否都同样困难，未在这里证明。

## 上界和归约

[Yu，2020，第 2–4 页](https://arxiv.org/pdf/2009.11518v1#page=2)已把量子问题归约到指定下标查询两个二元分布集合的检验。[Liu、Acharya，§7.1、引理 7.2](https://arxiv.org/pdf/2408.17439#page=21)给出该二结果观测和范数关系。这里把常数和批次写清楚。

令 $P_i$ 遍历 $\{I,X,Y,Z\}^{\otimes n}\setminus\{I_d\}$。由单比特矩阵直接相乘，$P_i$ 自伴、$P_i^2=I_d$，$\operatorname{Tr}P_i=0$，$\operatorname{Tr}(P_iP_j)=d\,\mathbf1_{i=j}$。一次测量的符号均值为 $\operatorname{Tr}(P_i\tau)$。每次独立等概率测 $\tau$ 或测 $\omega$ 后取反，模拟均值

$$
v_i=\operatorname{Tr}\big(P_i(\tau-\omega)\big)/2 .
$$

已知 $\omega$ 时后者可在经典计算中模拟。利用正交展开和迹范数对 Hilbert–Schmidt 范数的不等式，

$$
\sum_i v_i^2=\frac d4\|\tau-\omega\|_{\rm HS}^2
\ \ge\ \frac14\|\tau-\omega\|_1^2\ \ge\ \epsilon^2 .
$$

相等时所有均值为零，独立制备保证同一下标的重复符号独立。把经典名单定理用于 $\rho=\epsilon^2/M$ 即得上界。批内所需的独立随机选择都可以预先产生。

## 物理可行性是下界的实质

任意符号均值向量未必对应正半定态。以下只将[主稿困难族](stopping.tex)转为有效态，并明确控制无效事件。检验以最大混合态为零假设。

取 $\rho=16\epsilon^2/M$，$u=\min(M,\rho^{-1})=M$。对主稿使用的任一尺度 $k$，令

$$
M^{-4/5}\le p=8\rho k\le M^{-2/3},\qquad
A_i\stackrel{\rm iid}{\sim}{\rm Bernoulli}(p),\qquad
\xi_i\stackrel{\rm iid}{\sim}{\rm Unif}\{-1,1\}.
$$

两组变量相互独立，$m=\sum_i A_i$。定义

$$
Y=\frac1{\sqrt k}\sum_i A_i\xi_iP_i,\qquad \tau=(I+Y)/d .
$$

迹为 1，自伴性成立，$\operatorname{Tr}(Y^2)/d=m/k$。由于 $Mp\in[M^{1/5}, M^{1/3}]$，Chernoff 界给出除去概率 $\exp(-\Omega(Mp))$ 的事件，

$$
Mp/2\le m\le2Mp,\qquad 8\epsilon\le\sqrt{m/k}\le16\epsilon .
$$

给定上述范围的 $m$，均匀打乱所选下标，得到互异、非恒等、均匀抽取的 $m$ 个 Pauli 张量积，带独立对称符号。[Chen、Dalzell、Berta、Brandão、Tropp，式 (2)、定理 III.1](https://arxiv.org/pdf/2302.03394#page=5)从包括恒等的全集独立有放回抽取，证明在 $C n^3\le m\le4^n$ 时，带符号之和除以 $\sqrt m$ 的算子范数至多 3，失败概率至多 $\exp(-cn)$。这里使用其定理的误差参数 $1/2$。独立抽取中，出现恒等或重复的概率至多

$$
\frac{m+\binom m2}{M+1}=o(1).
$$

故条件化到全部有效下标只把失败概率乘以 $1+o(1)$，所得分布正是上面的条件分布。所有尺度的 $m$ 下限对充分大的 $n$ 都超过 $Cn^3$。因而以 $1-o(1)$ 的统一概率，

$$
\|Y\|_{\rm op}\le3\sqrt{m/k}\le48\epsilon<1,
\qquad
D_{\rm tr}(\tau,I/d)
=\frac{\|Y\|_1}{2d}
\ge\frac{\operatorname{Tr}(Y^2)}{2d\|Y\|_{\rm op}}
\ge\frac{\sqrt{m/k}}6>\epsilon .
$$

在这个事件上，所有测量结果有正确的 Born 概率。先考虑不作条件化的符号实验，对每个 $i$ 把原始单侧符号都乘以同一个独立私有符号 $\xi_i$。逐次重抽方向会破坏偏置，不能这样做。原始零假设仍生成独立公平读数，备择的新均值为 $A_i\xi_i/\sqrt k=\operatorname{Tr}(P_i\tau)$。检验只见测量结果，不见私有方向。即使少数虚拟参数不对应量子态，符号实验仍有定义。于是任何量子检验都能在该经典实验运行，无效事件至多给第二类错误增加 $o(1)$。若需排除某些未定义的决策路径，可对异常路径任意补全且不超预算。最大混合态下任一有限符号序列都有正概率。

现在每个尺度的备择记录与零假设记录的总变差至少 $1/2-o(1)$。[轮次证明](rounds.tex)却说明某尺度的反向相对熵至多 $C\rho B/(\Lambda_1(M)\Lambda_R(M))+o(1)$，得到下界。小的有限个 $n$ 可用单个 $P_1$ 和 $\tau=(I+2\epsilon P_1)/d$ 补齐。每次测量提供 $O(\epsilon^2)$ 的反向相对熵，总成本至少 $\Omega(\epsilon^{-2})$。两未知态的下界令另一态固定为最大混合态即可。

## 更高置信度的一个可验证范围

若希望把失效概率控制到 $\delta$ 以下，可改用 [Brailovskaya、van Handel，式 (2.2)–(2.6)、推论 2.17](https://web.math.princeton.edu/~rvan/tuniv240625.pdf#page=15)。此处直接对各下标独立的增量应用。令 $\sigma^2=Mp/k$。由于 $\operatorname{vec}(P_i)/\sqrt d$ 正交，

$$
\|\mathbb E Y^2\|=\sigma^2,\quad
v(Y)^2=\|\operatorname{Cov}(\operatorname{vec}Y)\|=dp/k,\quad
\sigma_*(Y)\le v(Y),\quad R(Y)=1/\sqrt k .
$$

以至少 $1-4d e^{-t}$ 的概率，算子范数除以 $\sigma$ 至多

$$
2+C\left[
 (d/M)^{1/4}(\log d)^{3/4}
 + (d/M)^{1/2}\sqrt t
 + (Mp)^{-1/6}t^{2/3}
 + (Mp)^{-1/2}t
\right].
$$

取 $h=\log(1/\delta)\le M^{1/25}$，$t=3\log d+2h$。上式余项一致趋零，且 $m\in[3Mp/4,5Mp/4]$ 的失败概率为 $o(\delta)$。于是 $\|Y\|_{\rm op}\le3\sigma<1$，迹距离至少 $\sigma/8>\epsilon$。未条件化的备择错误至多 $\delta+o(\delta)$，故反向相对熵至少常数倍 $h$。独立重复常数置信度检验再表决，平行安排各次重复，轮数保持不变。这给出上述范围内 $0<\delta\le1/4$ 时，成本额外乘 $\Theta(h)$。指数 $1/25$ 只是这项证明选取的充分条件。没有证据表明它是转折点。

## 文献边界和优先权

| 资料 | 可核对之处 |
| --- | --- |
| [Yu，2020 预印本](https://arxiv.org/pdf/2009.11518v1) · [2023 年发表版](https://doi.org/10.1109/TIT.2023.3271206) | 预印本算法 1 与第 4 页将集合检验用于二结果 Pauli。发表版[摘要](https://www.researchgate.net/publication/370350999_Almost_Tight_Sample_Complexity_Analysis_of_Quantum_Identity_Testing_by_Pauli_Measurements)给出 $O(\min\{n^4,n^3+\log^3(1/\epsilon)\}\,4^n/\epsilon^2)$，且说明 $O(4^n/\epsilon^2)$ 不够。发表版全文在[校方记录](https://opus.lib.uts.edu.au/handle/10453/175891)标为关闭访问。本次无法据摘要判定其下界的精确对数或适用反馈轮数。 |
| [Liu、Acharya，§1.1–1.3，定理 1.1、1.3](https://arxiv.org/pdf/2408.17439#page=5) | 明确区分固定测量表和随机非自适应表。文中把 Yu 的先例归入随机非自适应 Pauli。其自身对固定表的 Pauli 给出 $\Theta(d^3/\epsilon^2)$，对允许任意二结果测量的随机非自适应方案给出 $\Theta(d^2/\epsilon^2)$。本地一批仍可随机，测量范围局限于给定 Pauli 字典。 |
| [Acharya、Dharmavarapu、Liu、Yu，v4，定理 1.1–1.2、推论 1.4、§2.1](https://arxiv.org/pdf/2608.18839v4#page=5) | 整组 Pauli 基测量返回 $n$ 个局部比特，可同时获知多个相容系数的信息。他们在该模型及逐比特测量模型的最大混合态检验得到忽略 $n$ 多项式的 $(\sqrt{10})^n/\epsilon^2$ 量级。其一般自适应 $k$ 结果下界在 $k=2$ 给出 $\Omega(d^2/\epsilon^2)$。 |
| [Yuxuan Zhang，2026-12-14，v1.1，§1、定理 1](https://doi.org/10.5281/zenodo.25248174) | 一次读出一个量子比特，可继续读取同一副本中的其他比特。给定固定维度和目标态，计算接近最优的预算，允许处理未测完的副本。单符号接口不提供这些信息。 |
| [Chen 等，Physical Review X，2024，DOI 10.1103/PhysRevX.14.011014](https://doi.org/10.1103/PhysRevX.14.011014) · [Brailovskaya、van Handel，Geometric and Functional Analysis，2024，DOI 10.1007/s00039-024-00692-9](https://doi.org/10.1007/s00039-024-00692-9) | 两条使稀疏随机 Pauli 扰动物理可行的现成矩阵界。前者的模型需要处理是否有放回，后者可直接在逐坐标独立的先验上使用。上文定理编号按对应开放稿。 |

检索覆盖 Pauli observable / Pauli basis、binary / two-outcome、certification / mixedness / identity、随机 Pauli 和、arXiv 全文索引、OpenAlex 对 Yu 两版本的引文记录及 Zenodo。可见材料足以区分观测模型，并支持上述数学推论。发表版未读到的细节仍是优先权风险，尤其是单轮下界。本结论不支持关于全部量子测量、实验运行时间或硬件便利性的主张。
