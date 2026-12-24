# 共享预算检验的数学审查与补充推导

2026-12-25 · [问题](README.md) · [稿件](paper.tex) · [先例核对](prior.md)

## 结论

我复核了初稿中的硬总预算、任意轮数、固定名单、独立招募、个人上限和无上限高置信度检验。对输出一人的问题只检查了下界中追加标签这一步。未审查最佳臂算法。以下将独立审查与审查期间参与提出的结果分开。后半部分的 KL 证明、高置信度个人上限和硬币上限推导还值得另请人复核。

**在文中规定的计费和独立性条件下，没有找到推翻检验量级的反例。** 这里的损失是个人偏差的平方，极少数人的大偏差和大部分人的小偏差都须检出。最有辨别力的结论是，名单长度、置信度与读数上限同时受约束时，哪些方法仍能用同一预算做到这一点。一个实际后果是，若每人至多两次，独立招募下个人硬币偏差的均方已经可以一致检验，未知个人通道的缺陷仍有常数级盲区。

我的评审意见是**有条件支持理论会议送审，尚不建议按原稿直接投顶级统计期刊**。支持理由是检验模型清楚，量级在轮数增长时仍匹配，有限名单与个人上限的交互可核对。主要风险是核心下界有很接近的先例，且未知通道上界依赖另一篇未发表的技术稿。若主打后者，应把所需的等深名单引理及其证明作为可独立审查的附录提供，并把两个模型的上限效应并列。对外应以读数复杂度作结论，不能推出平台上真实复访的组织成本或用户福利。

## 初稿的限定与更正

1. [高置信度定理](confidence.tex)须限于充分小的 $\rho$。例如目标二元时，常数译码器给出 $D\le1/2$。若 $\rho>1/4$，备择为空，最小成本为零。复核时这一限定已经补入。
2. [观测规则](paper.tex)已明确预留槽即使被忽略也全额计费。这使每一批结束时的累计已付次数在看数据之前确定，并使 $\sum_i t'_i\le B$。若容许批内自由取消且只计算实际获得的读数，这一论证需重做。
3. [停时论证](stopping.tex)已区分路径上至多 $B\wedge M$ 个被问过的人与潜在随机序列数。对名单可预置 $M$ 条序列。总体模型按首次访问编号，若允许推荐未询问者则多置一条。
4. “固定 $T$ 时随 $B$ 增大饱和到 $T^{-2}$”须限于可持续独立招募，或说明名单如何增长。固定名单应把 $b=MT$ 代回公式。例如 $M=1$ 时饱和值为 $1/T$。
5. 概率证明中的常数顺序很重要。后加的 [高置信度上限证明](highcap.tex)以 $h=\lceil C_0H\rceil$ 分组，整份名单上的最大子集检验若每人花 $CH\log(eM/h')/(M\rho)$ 次，需要先选 $C_0$，再定足够大的 $C=C(C_0)$，最后才定分离常数 $C_1$。原无上限定理直接使用 $h'\le2H$。两处的倍数不能照抄。

## 独立复核

### 为什么不能把停时当成固定深度

给定随机种子和除第 $i$ 人以外的完整潜在序列，是否申请这个人的下一次读数只依赖其已见前缀。因此最终深度 $T_i$、每批开始和结束时的累计深度均是相应过滤下的停时。需要条件化的是独立预生成的序列。只条件化其他人**最终被看到的片段**会泄漏此人的信息。

令 $z=S_t^2/t$、$\eta=1/8$、$V_t=t e^{\eta z}$。用 $\cosh y\le e^{y^2/2}$ 得

$$
\log\frac{\mathbb E_0[V_{t+1}\mid S_t]}{V_t}
\le \frac{9/8-(7/128)z}{t}.
$$

因为 $r=t/(t+1)\in[1/2,1]$，$\eta r-2\eta^2r^2\ge7/128$。当 $z\ge39$ 时漂移至多 $-(1-e^{-1})e^{\eta z}$，其余区域的漂移有绝对上界。对每个实际经过的步求和并单独处理第一步，得到原稿中的终点项与路径和。$V_\tau$ 足以覆盖最后一个 $e^{\eta S_\tau^2/\tau}$。零次读数的贡献取零。

另一个独立核对是直接计算 $L_t=\prod_{s\le t}(1+\sqrt{x}X_s)$ 的增量。写 $v_j=\mathbb E_0(L_{j\wedge\tau}-1)^2$，正交性给出

$$
v_j=x\sum_{s<j}\mathbb E_0[\mathbf1_{\tau>s}L_s^2]
 \le 2x\mathbb E_0\tau+2x\sum_{s<j}v_s
 \le 2x e^{2xj}\mathbb E_0\tau .
$$

这直接给出截断到 $\lceil ak\rceil$ 后对增长的 $a$ 仍适用的指数常数。复核中没有使用 $\mathbb E_0[L_{T_i}\mid T_i]=1$，该等式一般不成立。

### 截断、命名与跨级求和

在零假设下，未附标签的乘积似然因子是 $1-p+pL_{T_i}$。附上被选人 $J$ 的标签后，在零假设有质量的路径上，该人的备择因子精确变成 $1-p$。即便 $J$ 是看完所有数据后才定的，固定记录及随机带就固定了 $J$。这里使用从零假设到备择的 KL，反向 KL 可能无穷大。将各因子先截到 $h$，再恢复真实因子，深度已达 $h$ 的人每个至多增加 $2pL_h$，未达 $h$ 的人中仅命名者需要额外付费。对后者有

$$
\mathbb E_0[\mathbf1_{\{T_J<h\}} L_{T_J}]
 \le 1+\Big(\sum_i\mathbb E_0(L_{T_i\wedge h}^{(i)}-1)^2\Big)^{1/2}.
$$

这是逐路径用最大绝对值不超过平方和的平方根，再用 Jensen。下文有限树上，被选人的似然均值达到 $2.3268$，说明遗漏选择效应会导致实质错误。

[不限轮数](stopping.tex)时，取 $u^{-4/5}\le8\rho k\le u^{-2/3}$ 的所有整数。两端比为 $u^{2/15}$，下端至少 $u^{1/5}/8$，调和和为 $(2/15)\log u+o(1)$。按 $1/k$ 加权后，命中项的系数恒为 $16\rho$。同一零假设下所有命中项均受上述路径和控制。另两项之和为

$$
O\big(\rho B u^{-2/3}+u^{-2/3}+u^{-1/3}\sqrt{\rho B}\big).
$$

利用 $2xy\le x^2+y^2$ 后余项对 $B$ 一致，因而可用于任意小的 $\delta$。

[限制轮数](rounds.tex)时，若最后到达 $h$，取最早的 $j$ 使批后累计深度 $t'\ge a_j k$。前一批必有 $t<a_{j-1}k$，第一批另约定 $t=0$。事件 $A_{ijk}$ 在 $t$ 时已知。在 $A_{ijk}$ 上，$t\le T_i\wedge h$，故

$$
\mathbb E_0[\mathbf1_{A_{ijk}} L_{T_i\wedge h}]
=\mathbb E_0[\mathbf1_{A_{ijk}} L_t].
$$

各批事件可重叠，非负性给出所需上界。同一零假设路径上的 $t,t'$ 与所选 $k$ 无关。只对 $k$ 为二的幂的尺度求和，常数项用 $\sum_{k\le t'/a_j}k\lesssim t'/a_j$，偏差项用 $\sum_{k\le t'/a_j}\sqrt{k}\lesssim\sqrt{t'/a_j}$。Cauchy–Schwarz 的两项分别是 $\sum_i\mathbb E_0[t_i e^{\eta S_{t_i}^2/t_i}]$ 和 $\sum_i\mathbb E_0 t'_i$，均为 $O(B)$。当 $a_1$ 足够大时，递推式使 $e^{Ca_{j-1}}/\sqrt{a_j}\le\alpha^{-1/2}e^{-a_{j-1}}$，跨批之和为 $O(1/a_1)$。当 $\Lambda_R(u)$ 有界时直接回到不限轮数的证法。常数无需随 $R$ 增长。

记 $L=\log u$。最后一项若按每个二进尺度的最坏值相加，$L u^{-1/6}\sqrt{\rho B}\le \rho B/a_1+O(L^2 a_1 u^{-1/3})$，余项一致趋零。由此得到 $\min_k K_k\lesssim\rho B/[L\Lambda_R(u)]+o(1)$。从预算反解分离率时若自变量损失一个 $\log^2$，首个对数在大参数下至多损失一半。之后用 $\Lambda_1(x/2)\ge\Lambda_1(x)/2$ 对 $x\ge2$ 作归纳，较小的 $x$ 自动触底。不会每迭代一次再损失一半。

### 上界与名单效应

[筛选](screens.tex)中，若一个人的累计检查次数按逆迭代对数递增，在每个潜在前缀上控制失误后求和即可，无须声称筛选后仍有原来的条件错误率。在同一名单上跨尺度独立重抽子集并重新测量，给定名单后不同尺度的结果独立。同一尺度不放回抽样的未命中概率用基本对称多项式均值不等式控制。若名单中有人超过 $M\varepsilon$，终点全查，避免了超出网格的缺口。若下一批会超总预算则直接拒绝，零假设用 Markov 控制，备择不会因此少拒绝。

个人上限的第一阶段依赖[配套文稿定理 1、命题 7](../surrogates/audit.tex)。我核对了相同量级的两侧深度确实给出 $C/[q\min(q,\log(eN))]$ 的固定名单阈值，名单中的人可任意不同，所有读数可预分配。该步骤仍依赖配套稿的局部多项式证明。本次不作整篇配套稿的独立复审。

写 $J=\Lambda_1(V)\Lambda_R(V)$、$q=\lfloor\min(T,b/J)/4\rfloor$、$N=M\wedge\lfloor b/(4q)\rfloor$。在分离率 $r$ 足够小的区间，$N\asymp b/q$ 来自 $b/T\le M$ 和 $J\lesssim V\le M$。于是 $1/r\lesssim q\log(eN)$。第二阶段从 $z=\max(\varepsilon,C_2\log(eN)/q)$ 开始。若 $z>\varepsilon=C_1r$，则 $z/\varepsilon\lesssim C_2\log^2(eN)$，且 $z/(Nr)\lesssim C_2$。先选 $C_2$ 再选 $C_1$，即能保证同一个人在所有尺度被选时的最大费用之和不超过 $q$，同时 $z\le M\varepsilon$。若 $z>1$，截断均值已是完整均值。两种抽样下截断均值的方差均至多为 $z$ 乘总体均值除以 $N$，所以没有遗失罕见且很大的损失。

[无上限高置信度](confidence.tex)中设 $H=\log(1/\delta)$，当 $u=\max(1,\min(\rho^{-1},M/H))$ 大时，$Mp_k\ge H u^{1/5}$。因此坏名单的概率 $\le e^{-Mp_k/8}\le\delta$，可以直接对未条件化的混合物作二元数据处理。对所有 $0<\delta\le1/4$，$\mathrm{kl}(1-\delta,2\delta)\gtrsim H$，可在 $H\le4\log2$ 用 Pinsker，其余用 $(1-\delta)\log(1/(2\delta))-\log2$。小 $u$ 用全体同偏移。上界中直接扫描最大 $h$ 人能够覆盖极端集中备择，$\sum_{i\in A}E_i^2\le M\rho/32$ 时，三角不等式给出的备择估计平方和至少 $9M\rho/32$，高于所用 $M\rho/8$ 阈值。不同检查全部可以并行。

### 与最接近先例的关系

- [Yu 的 2020 预印本，第 2 至 4 页](https://arxiv.org/pdf/2009.11518v1#page=2)已经列出两组二元分布逐坐标相等的查询问题。等概率读第一组符号或取第二组符号的相反数即可得到均值 $p_i-q_i$。反向可将一组固定为公平硬币。需要区分[2023 期刊版](https://doi.org/10.1109/TIT.2023.3271206)和 2020 版本，我未核实期刊版全文。
- [How Many Rounds of Noisy Verification?，定理 6、附录 C 引理 8](https://doi.org/10.5281/zenodo.25131137)已有未知间隔、已知最优质量的对数损失。其单侧引理还可直接推出本文不限轮数的检验下界。取二进 $h$、平方符号均值 $1/(100h)$、标记概率 $800\rho h$。单人停在 $N$ 时，KL 至多为常数乘 $\rho^2 h\mathbb E_0 N+\rho\mathbb E_0(N\wedge h)^2/h$。对允许的 $h$ 求和得 $O(\rho\mathbb E_0N)$。作为检验不需要该文对被选人的 $\log(B+1)$ 项。若还要控制输出，本文在稀有备择下更精细的选人项有用。
- [Testing for Task-Level Regressions in Agent Evaluation，附录 G.4](https://doi.org/10.5281/zenodo.25391007)已有按批跨越多个门槛的求和方法。取 $k=1/(4s_j^2)$ 后，其双向偏移下的命中概率至少是本稿单向偏移命中概率的一半。该段的门槛递推可将初值取为本稿 $u$，所需的是几何级数求和。四倍尺度代替两倍仍有 $\asymp\log u$ 个尺度。结合上面的截断二阶矩递推，限制轮数的检验下界也与该工作技术上很接近。原文目标是不同的函数，本文应明确区分对应实验和分离率。
- 因而我不会把“发现需要对数”或“首次跨尺度求和”作为卖点。值得主打的是不同取样模型及置信度下的统一刻画，还有下一节中按实际总读数计费的矩匹配。已有 [Lee 与 Valiant 的多币到单币分解](https://arxiv.org/pdf/1904.09228)也应保留出处。以上比较不构成首创性保证。两份 Zenodo 原文按本地 PDF 复核，SHA-256 前 12 位分别为 `92e66de2cc28`、`d62f32b97ab7`。

## 审查期间提出的补充结果

以下是我在复核中提出或共同推导的结果。前两项已转入修订稿，与前述独立审查的证据地位不同。

### 无需对称的停时矩匹配

取 $d\ge1$，$a=c_0\sqrt{d/T}$，两先验支持在 $[-a,a]$，前 $d$ 阶矩相同，共同均值 $v_0$。原稿以公平符号为参照并要求零假设先验对称。可改用均值 $v_0$ 的参照符号。令 $Y=X/(1+v_0 X)$，则 $\mathbb E_*Y=0$，$\sigma^2=\mathbb E_*Y^2=1/(1-v_0^2)$。取 $c_0\le1/8$ 即有 $|Y|\le2$ 和 $|(v-v_0)Y|\le1/2$。

给定随机带与其他人的完整潜在序列，在一个人的停时 $\tau\le T$ 上令

$$
\prod_{i=1}^j(1+zY_i)=\sum_{s=0}^j C_s(j)z^s,\qquad
f_l=\int\prod_{i=1}^{\tau}(1+(v-v_0)Y_i)\,d\mu_l(v).
$$

约定 $C_s(j)=0$ 当 $s>j$。$f_l$ 是停时记录相对于参照的密度。由 Jensen 和 $\log(1+w)\ge w-2w^2$，两者逐路径均不小于 $e^{-C c_0^2d}$。对各阶系数，鞅增量为 $\mathbf1_{\tau\ge j}Y_j C_{s-1}(j-1)$。平方求期望时先把系数换成 $C_{s-1}((j-1)\wedge\tau)$，再去掉指示函数。由一阶的等距性和逐阶求和得到

$$
\mathbb E_* C_s(j\wedge\tau)^2
\le \sigma^{2s}\binom j{s-1}\mathbb E_*\tau,\qquad s\ge1 .
$$

匹配也适用于平移后的矩。三角不等式给出

$$
\|f_1-f_0\|_2\le
2\sqrt{\mathbb E_*\tau/T}
\sum_{s>d}\frac{(2\sigma c_0\sqrt d)^s}{\sqrt{(s-1)!}}.
$$

相邻比至多 $2\sigma c_0$，首项至多 $2\sigma c_0\sqrt d\,(2\sigma c_0\sqrt e)^d$。所以给定 $A>0$ 可取足够小的 $c_0$，使得

$$
\mathbb E_*[f_0\log(f_0/f_1)]
\le\mathbb E_*\!\left[\frac{(f_0-f_1)^2}{f_1}\right]
\le C e^{-Ad}\,\mathbb E_*[f_0\tau]/T .
$$

第一步使用 $\mathbb E_* f_0=\mathbb E_* f_1=1$。最后一步分别用 $f_1,f_0$ 的逐路径下界吸收分母和更换期望时的代价。固定记录后的总对数似然比按人相加。对每一项分别在第一种世界中积分其他人的独立预生成序列，得到 $C e^{-Ad}b/T$，只需第一种世界的预期总花费不超过 $b$。$d=T$ 时各密度完全相同。这说明极少数特别幸运而被追问到上限的人仍包含在不等式中。单靠给每条潜在序列都发满 $T$ 次，无法得到 $b/T$ 这个系数。

### 同时限制个人深度与两类错误

令

$$
H=\log(1/\delta),\quad b=B\wedge MT,\quad n=b/H,\quad
V=1\vee(n\wedge M/H),\quad J=\Lambda_1(V)\Lambda_R(V),\quad
\lambda_H=T\wedge\log(e\max(1,n/T)).
$$

通道模型的分离率为 $1\wedge r$，其中 $r=(J/n)\vee1/(T\lambda_H)$。$T$ 是每人总上限。总体取 $M=\infty$。

**下界。** 第一项由无上限高置信度结果反解，当 $n$ 有界时取足够小的常数分离。若 $n<T$，第一项已占优。否则取 $d=T\wedge\lceil\log(en/T)\rceil$，采用[通道归约](cap.tex)中的两先验。若 $d=T$ 则观察律相同，否则上节的 KL 界至多 $C H(n/T)(en/T)^{-A}$，可压到足够小的常数乘 $H$。$M\ge b/T\ge H$ 保证少于一半人具有零源偏差的备择坏名单概率至多 $2^M(.01)^{M/2}\le\delta$。故可用未条件化的备择和上述二元数据处理。每个付费分量用一个均值为 $v$ 的独立符号模拟。对目标分量以一半概率保留该符号，另一半使用均值 $-w/2$ 的独立符号。最后对源或目标统一按行动翻转。有效先验上斜率在 $[1/4,3/4]$，零源偏差处各损失至少 $w/8$，且 $w^2\asymp1/(Td)$。

**上界。** 只须处理 $r$ 足够小且 $\rho=C_1r\le1$。选 $h=\lceil C_0H\rceil$。总体用 $h$ 组互不相交的新参与者并行重复，每组成本约 $n/C_0$，最后取多数。名单若 $M\le h$，直接检验全体平方损失之和。若 $M>h$ 且 $M\rho/h\le1$，另行检验最大的 $h$ 个平方损失之和。两种情形均设 $h'=\min(h,M)$，每人用

$$
t=\left\lceil C_2 h\log(eM/h')/(M\rho)\right\rceil
$$

个读数。由固定维度的经验损失浓缩和对 $h'$ 元子集的并集界，错误可压至 $\delta/2$。此时 $M\le h/\rho\le (C_0+1)b/C_1$，故 $M\le b$，$\log(eM/h')\lesssim\Lambda_1(V)$。取 $C_1$ 足够大可令 $Mt\le b/2$，从而 $t\le T/2$。取整开销已包括在内。

对其余需检出的备择，$Z_i=\min(F_i^2,M\rho/h,1)$ 的名单均值至少为 $\rho/2$。否则截去部分的总量超过 $M\rho/2$，当超过截断点的人多于 $h$ 时最大的 $h$ 个之和更已超过 $M\rho$。把名单随机等分为 $h$ 组，每组 $q=\lfloor M/h\rfloor$ 人，余数弃用。取 $\beta=10^{-3}$。若均值达到 $\rho/8$ 的组少于 $\beta h$，存在 $\lceil(1-\beta)h\rceil$ 个低均值组。固定这样的组集合，其并集是至少 $(1-\beta)M/2$ 人的均匀不放回样本。按 $M\rho/h$ 归一后变量落在 $[0,1]$，名单均值至少 $h/(2M)$。偏低到四分之一的概率至多

$$
\exp\{-9(1-\beta)h/128\}.
$$

不放回版本只需对指数因子使用与筛选相同的基本对称均值不等式。选择组集合的对数代价至多 $h[-\beta\log\beta-(1-\beta)\log(1-\beta)]<0.008h$，小于前述指数中的 $0.070h$。这一步解决了相同名单上的重复测试可能冲破个人上限的问题。

将每组的总预算与个人上限均分为固定数量的独立测量块，并行取多数，可先把组内错误降到任意固定的小常数。这里通道分离率足够小，保证可用的预算与上限都足够大。每组独立用固定错误率 $\beta/10$ 的常数置信度测试，预算 $\lfloor b/(8h)\rfloor$，上限 $\lfloor T/2\rfloor$ 与组预算取小。组的有效预算是 $\Theta(n)$，因为 $q\ge M/(2h)$ 且 $MT\ge b$。若组预算更小导致个体上限被削到组预算，新的个体项为 $O(1/n)$。否则对数只损失常数因子。组的分离门槛为 $O(r)$。固定 $C_0,C_2$ 后最后选 $C_1$ 即可使 $\rho/8$ 超过此门槛。已有 $\beta h/2$ 组拒绝即拒绝，或由最大子集检验拒绝。给定分组后组间独立，由二项尾界控制误差，所有测量在原 $R$ 轮之内并行。

总体的共同配额同样可分成 $h$ 个独立组。下界中若只能接触 $N$ 人，在总体中插入比例 $p=\min(1,H/N)/10$ 的固定强度违例，则 $(1-p)^N>\delta/(1-\delta)$，漏检无法避免。若共同配额为 $l$，这一项为 $1\wedge(l/n)$。在 $1\le l\le n$ 上，$l\min(l,\log(en/l))$ 递增。与个人上限下界合并，取 $l$ 约为 $\sqrt{n/\log(en)}$ 并截到 $[1,T]$，得到

$$
1\wedge\left((n\log(e\max(1,n)))^{-1/2}\vee\frac1{T\lambda_H}\right).
$$

这里 $n=B/H$，$n<1$ 时取常数级。若 $T>n$，仍要保留 $\lambda_H$ 定义中对数的下限。

### 只用 Lipschitz 性证明等深名单上界

为避免将较强的非对称预算结果作为投稿所必需的前提，可以在正文或附录中独立给出下述较短的平衡预算证明。这里的局部化、切比雪夫系数和独立验证取自[配套稿的构造](../surrogates/audit.tex)。简化之处是两侧预算同阶时直接对**整个损失平方**进行正核平滑。无需把损失写成仿射片段的最大值。

设个人参数 $x$ 落在 $[0,1]^p$ 的已知紧子集 $\mathcal X$ 中，$p$ 固定，任一坐标均可用一次新读数得到 $[0,1]$ 内的无偏观测。损失 $F\in[0,1]$ 对最大范数为 $L$-Lipschitz。通道模型可逐坐标读取相应行动下的类别指示变量。将 $F$ 延拓为

$$
\widetilde F(y)=\min\{1,\inf_{x\in\mathcal X}(F(x)+L\|x-y\|_\infty)\}.
$$

延拓在 $\mathcal X$ 上保持原值，且仍为 $L$-Lipschitz。固定 $N$ 人各有 $q$ 次读数。对任意给定固定错误率 $\alpha>0$，检验名单均方为零与至少 $C_{\alpha,p,L}/[q\min(q,\log(eN))]$，只需一批预定读数。

**定位。** 每人每坐标各取 $m=\lfloor q/(2p)\rfloor$ 次预估和 $m$ 次验证，全部来自不同新抽样。$q$ 有界时可放大常数使备择为空。令

$$
\ell=\min(q,\log(eN)),\quad
w=\min(1,A\sqrt{\log(eN)/q}),\quad
D=\max(1,\lfloor\gamma\ell\rfloor),\quad h=w/D .
$$

取足够大的 $A$，由 Hoeffding 和并集界，所有人的预估向量 $x_0$ 同时满足 $\|x_0-x\|_\infty\le w$ 的概率至少 $1-\alpha/2$。若任一 $\widetilde F(x_0)>Lw$ 则直接拒绝。在上述好事件上，零假设绝不会由此被拒绝。以下固定预估并假定其未拒绝。注意 $w^2\asymp\ell/q$，$D\asymp_\gamma\ell$，$h^2\asymp1/(q\ell)$。

**正核平滑。** 每个坐标独立取 $V_j$，其在 $[-\pi,\pi]$ 上的密度正比于

$$
\left(\frac{\sin(Dv/2)}{D\sin(v/2)}\right)^4 .
$$

这是次数 $2(D-1)$ 的偶三角多项式。括号内绝对值至多 $\min(1,\pi/(D|v|))$，在 $|v|\le1/D$ 有绝对正常数下界。因而归一化因子为 $\Theta(D)$，$\mathbb E V_j^2\lesssim D^{-2}$。写 $\xi_j=\cos\theta_j$，逐坐标取余弦，令

$$
P(\xi)=h^{-2}\mathbb E_V\widetilde F(x_0+w\cos(\theta+V))^2 .
$$

逐坐标卷积只保留频率至 $2(D-1)$ 且保留偶性，因此 $P$ 是每个坐标次数至多 $2(D-1)$ 的代数多项式。在 $\xi=(x-x_0)/w$ 处，平滑点到 $x$ 的均方距离至多 $w^2\sum_j\mathbb E V_j^2\lesssim_p h^2$。由 Lipschitz 性，

$$
 F(x)=0\implies P(\xi)\le C,\qquad
 P(\xi)\ge F(x)^2/(2h^2)-C .
$$

预估未拒绝保证整个盒上 $\widetilde F\le2Lw$，故 $\|P\|_\infty\le4L^2D^2$。张量切比雪夫展开中每个系数至多 $2^p\|P\|_\infty$，项数至多 $(2D)^p$，而 $T_j$ 的单项式系数绝对值之和至多 $3^j$。故 $P$ 的单项式系数绝对值之和至多 $\exp(CD)$。

**无偏验证。** 对某个坐标写 $Z_i=(X_i-x_0)/w$，用 $m$ 个验证样本的所有 $s$ 元子集的乘积平均 $U_s$ 估计该坐标的 $\xi^s$。取 $\gamma$ 足够小以使所需 $s\le m$。给定预估，$|\mathbb E Z_i|\le1$ 且 $\mathbb E Z_i^2\le1+w^{-2}$。若 $A,B$ 独立均匀取 $s$ 元子集，记 $(s)_k$ 为下降阶乘，则

$$
\mathbb E U_s^2
 \le\mathbb E(1+w^{-2})^{|A\cap B|}
 =\sum_{k=0}^s\binom sk\frac{(s)_k}{(m)_k}w^{-2k}
 \le (1+s/(m w^2))^s\le e^{Cs}.
$$

最后一步用 $mw^2\gtrsim_p\ell$。各坐标用独立读数，代入每个单项式，无偏估计 $P$。由 $L^2$ 三角不等式，个人估计量的二阶矩至多 $\exp(C'D)$，其中 $C'$ 对 $\gamma\le1$ 一致。取足够小的固定 $\gamma$，使其至多 $C''\sqrt N$，则名单平均估计量的方差至多 $C''/\sqrt N$。用 Chebyshev 选固定偏差容限，使超出概率至多 $\alpha/2$。以零假设期望上界加此容限为阈值，所需分离正是常数乘 $h^2$。这证明了名单引理，包含单调译码器的情形。该上界只计样本，不给快速计算任意 $F$ 的多项式系数的算法。

### 延伸到硬币的个人上限

这是从上述推导中得出的额外命题。仍设每类错误至多 $\delta\le1/4$，使用刚才的 $H,b,n,V,J$。若 $T=1$，分离为 **1**，因为独立等概率取 $v_i=\pm1$ 的混合备择对每条可见记录都与公平硬币同律。有限名单混合中的每份名单都达到均方 1。若 $T\ge2$，分离率为

$$
\boxed{\quad 1\wedge\left(\frac Jn\ \vee\ \frac1{\sqrt{nT}}\right).\quad}
$$

**下界。** 第一项同前。第二项只需证明 $n\ge T$ 的情形。每个人独立等概率取 $v=\pm\sqrt{\rho}$。相对于公平符号，奇数阶系数全消失，从上文停时系数界得

$$
\|f_1-1\|_2\le
\sqrt{\mathbb E_0\tau/T}
\sum_{s\ge2}\frac{(\rho T)^{s/2}}{\sqrt{(s-1)!}}
\le C \rho\sqrt{T\mathbb E_0\tau}
\qquad(\rho T\le c).
$$

$f_1\ge(1-\rho)^{T/2}\ge e^{-C\rho T}$，所以总 KL 至多 $C\rho^2Tb$。取 $\rho=c'/\sqrt{nT}$ 即矛盾。每份名单的均方都恰为 $\rho$，无需另行条件化。

**常数置信度上界。** 此段将固定的 $H$ 吸收入常数，取 $J=\Lambda_1(b\wedge M)\Lambda_R(b\wedge M)$，$r=(J/b)\vee(bT)^{-1/2}$，只考虑 $r$ 足够小。固定 $N$ 人每人读取 $q\ge2$ 次，以

$$
U_i=\frac{(\sum_j X_{ij})^2-q}{q(q-1)}
$$

估计 $v_i^2$。令 $Y_{ij}=X_{ij}-v_i$，展开后的一次部分和不同下标的二次部分正交，因此

$$
\operatorname{Var}(U_i)
=\frac{4v_i^2(1-v_i^2)}q+
  \frac{2(1-v_i^2)^2}{q(q-1)}.
$$

若这 $N$ 人的均方为 $\mu$，统计量均值的方差至多 $4\mu/(Nq)+2/[Nq(q-1)]$。阈值 $A/(q\sqrt N)$ 可在 $\mu\ge 2A/(q\sqrt N)$ 时控制两类错误到任意固定小常数，只需取足够大的 $A$。尤其在 $q=2$ 时无需再拆个人配额。

采用原稿的第二阶段筛选，第一阶段改用此统计量，取

$$
q=\max\{2,\lfloor\min(T,b/J)/4\rfloor\},\qquad
N=M\wedge\lfloor b/(4q)\rfloor .
$$

仍有 $N\asymp b/q$，且 $1/(q\sqrt N)\lesssim r$。当 $q\asymp b/J$ 时由 $\sqrt J\le J$ 得到，另一种情况用 $q\asymp T$。设 $\varepsilon=C_1 r$，$z=\max(\varepsilon,C_2\log(eN)/q)$。若 $z>\varepsilon$，则

$$
z/\varepsilon\lesssim C_2\sqrt N\log(eN),
\qquad z/(Nr)\lesssim C_2\log(eN)/\sqrt N .
$$

后者一致有界，故截断均值与名单端点论证照旧。前者保证 $C\log(ez/\varepsilon)/z\le q$，先定足够大的 $C_2$，再定 $C_1$。若 $z=\varepsilon$，直接用 $z\ge C_2/q$。$q=2$ 时可令 $z>1$，只用第一阶段。否则两阶段合计至多 $2q\le T$。第一阶段不超过 $b/4$，给剩余各尺度合计 $b/2$ 的硬截止仍由零假设的期望费用保证。提高阈值、压低单人筛选错误，并按需要增大分离常数，可直接达到任意固定的小错误率。

**高置信度。** 用上面的最大子集检验和随机分组。每组的个人上限取 $\max(2,\lfloor T/2\rfloor)$ 与组预算的较小值。在小分离率区间组预算足够大。若还须做最大子集检验，则 $M\rho\le h$，上述每人 $t$ 至少为 2，而 $Mt\le b/2$ 强制 $T\ge4$。故 $T=2,3$ 时不会重复占用个人配额。组预算小于 $T/2$ 时新的密集项为 $O(1/n)$，否则为 $O(1/\sqrt{nT})$。其余概率论证逐字适用。

**总体的共同配额。** 给定每人 $l\ge2$ 次，总体方差中多出 $\operatorname{Var}(v_i^2)\le\mathbb E v_i^2$。由同一统计量并行重复，在 $n=B/H$ 的记号下达到 $1\wedge(l/n\vee1/\sqrt{nl})$。具体地，每份独立组用 $N'\asymp n/l$ 人，分离取常数乘 $1/N'+1/(l\sqrt{N'})$，当 $N'$ 不足常数时上界平凡。稀有污染与上述密集先验分别给出匹配下界。令 $l$ 为 $n^{1/3}$ 取整后截到 $[2,T]$，得到 $1\wedge(n^{-2/3}\vee1/\sqrt{nT})$。这与未知通道下共同配额的 $1/\sqrt{n\log(en)}$ 主项有实质区别。

## 有限反例搜索与复现

以下全为本地合成检查，无外部数据。脚本见文末。用仓库根 uv 环境，Python 3.12.16、NumPy 2.5.5，根仓库起点 `4a31c5c`。本次复核的 `screens.tex`、`stopping.tex`、`rounds.tex`、`cap.tex`、`confidence.tex`、`highcap.tex` 的 SHA-256 前 12 位依次为 `fd6e0a4dc5f9`、`2788f9a21d69`、`0426d36a4f82`、`2cbda6edc4f4`、`75c2d34c8f10`、`a9c47914fbd4`。这些文件当时仍在修订。

**所有单流有界停时的最优值。** 设 $\tau\in[1,N]$。三列分别最大化停时引理的左端、$N\mathbb E_0(L_\tau-1)^2$（此列 $x=1/N$）以及 $\mathbb E_0\sum_{k=4}^{\tau}L^{(k)}_k$（此列 $x=1/k$）除以 $\mathbb E_0\tau$。对给定比值 $\lambda$，将停止收益减去 $\lambda$ 倍停止代价，用二叉树逆推继续或停止，再用最优策略产生的新比值更新。时间和正面次数是充分状态。有限树的递推覆盖所有停时策略，数值求解使用浮点数。

| $N$ | 停时引理 | 截断二阶矩 | 多尺度命中和 |
|---:|---:|---:|---:|
| 4 | 2.00287 | 2.56771 | 0.30000 |
| 16 | 2.25504 | 3.96896 | 1.32604 |
| 64 | 2.40478 | 4.69190 | 2.07920 |
| 256 | 2.51095 | 5.02542 | 2.66017 |
| 1,024 | 2.58936 | 5.18359 | 3.11419 |
| 2,048 | 2.62108 | 5.22911 | 3.30332 |

**交错调度和选人。** 四人、三批、至多 15 次。按均值 $1/2$ 相对公平硬币的似然排序。首批给前三人各一次，第二批给前两名 3 次和 1 次，最高似然仍至少为 1 才开第三批，给前两名 7 次和 1 次。最后选择第一名。共 27,668 个叶子，零假设的平均费用 13.75，推荐未询问者概率约 0.03214。对每个叶子枚举全部 16 种潜在标记，与停时乘积公式逐项比对，绝对容差 $10^{-11}$。取 $p=k/128$，跨越系数 $(0.3,0.6,1)$ 只用于检查批事件恒等式。

| $k$ | 未附标签 KL | 附标签 KL | 命中次数期望 | 似然加权命中 | 跨批上界 | 选中似然均值 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.00714 | 0.07369 | 1.375 | 2.19141 | 2.21094 | 2.32681 |
| 8 | 0.00794 | 0.12020 | 0.750 | 1.40709 | 1.40709 | 1.87419 |
| 16 | 0.01105 | 0.20767 | 0 | 0 | 0 | 1.57557 |
| 32 | 0.01755 | 0.38808 | 0 | 0 | 0 | 1.38322 |

同一树上取 $\mu_0$ 在 $s\pm1/4$ 各半，$\mu_1$ 在 $s$ 占 $3/4$，在 $s\pm1/2$ 各占 $1/8$，匹配三阶矩。$s=0,1/8$ 时整树 KL 分别为 0.006178、0.007394，对应逐流条件 $\chi^2$ 上界 0.011705、0.014099。另对每个系数逐阶验证参照分布下的二阶矩不等式。这里只检验代数与停时分解，所取幅度无需满足任意指定指数所需的极小支集。

**矩匹配下最会利用停时的单流策略。** 另取 $d=1,3,5,7,9$、$T=q^2d$、$q=1,2,4,8$。在 $[-1/(2q),1/(2q)]$ 的 $d+2$ 个等距点上用二项系数分奇偶归一，有限差分保证前 $d$ 阶匹配。逐项差先用整数算，再转浮点数。对 $q=1$ 全部观察律精确相同。下表取 $q=8$，后两列为停时记录的 TV 和 $\chi^2(P_0\|P_1)$ 分别乘 $T/\mathbb E_{\mu_0}\tau$ 后各自优化的结果。第一行显示简单按花费比例缩放满额 TV 会失败。

| $d$ | $T$ | 满额 TV | 单位成本 TV | 单位成本 $\chi^2$ |
|---:|---:|---:|---:|---:|
| 1 | 64 | 0.0576753 | 0.0880451 | 0.0436927 |
| 3 | 192 | 0.00541217 | 0.00581689 | 0.000488649 |
| 5 | 320 | 0.000466072 | 0.000483767 | $4.1661\cdot10^{-6}$ |
| 7 | 448 | 0.0000395120 | 0.0000405235 | $3.2295\cdot10^{-8}$ |
| 9 | 576 | 0.00000334748 | 0.00000341113 | $2.3661\cdot10^{-10}$ |

最后用有理数精确核验了硬币 $U$ 统计量的期望和方差，共 323 组参数。有限检查能查出代数错误和遗漏的选择项，不能证明渐近常数，也未优化所有多流策略。

### 复现命令

从项目根目录取出下列唯一的 Python 代码块。脚本 SHA-256 为 `788647d699f6f86eb8d8a1d2cadb5e3ad65b74db0f3155fa3f685ea4d3fb80e6`。

```bash
sed -n '/^```python$/,/^```$/p' agents/before-learning/pooled/referee-testing.md | sed '1d;$d' > /tmp/poolref-replay.py
sha256sum /tmp/poolref-replay.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 .venv/bin/python /tmp/poolref-replay.py
```

<details>
<summary>完整检验脚本</summary>

```python
import itertools as it
import math
import sys
import numpy as np

# At time t each row indexes 0,...,t heads. First reading is mandatory.
def optimum(rewards, costs, cont):
    lam = 0.0
    for _ in range(100):
        f, g = rewards[-1], costs[-1]
        for i in range(len(rewards)-2, -1, -1):
            a = cont[i] + (f[1:] + f[:-1]) / 2
            b = (g[1:] + g[:-1]) / 2
            stop = rewards[i] - lam * costs[i] >= a - lam * b
            f = np.where(stop, rewards[i], a)
            g = np.where(stop, costs[i], b)
        new = f.sum() / g.sum()
        if math.isclose(lam, new, rel_tol=1e-12):
            return new
        lam = new
    raise ArithmeticError("Bellman iteration")

def stopped(n):
    v, w, cross, lr, cost = [], [], [], [], []
    for t in range(1, n+1):
        h = np.arange(t+1, dtype=float)
        phi = np.exp((2*h-t)**2/(8*t))
        v.append(t*phi)
        w.append(phi)
        cost.append(h*0+t)
        def loglr(k):
            b = k**(-.5)
            return h*np.log1p(b)+(t-h)*np.log1p(-b)
        cross.append(np.exp(loglr(t)) if t>=4 else h*0)
        lr.append(n*np.expm1(loglr(n))**2)
    return (optimum(v,cost,w), optimum(lr,cost,[0]*n), optimum(cross,cost,cross))

def tree(streams=((),)*4, history=()):
    score = [3**s.count(1)/2**len(s) for s in streams]
    first, second = sorted(range(4), key=lambda j: -score[j])[:2]
    q = [0]*4
    if not history:
        q = [1,1,1,0]
    elif len(history)==1:
        q[first], q[second] = 3,1
    elif len(history)==2 and score[first]>=1:
        q[first], q[second] = 7,1
    else:
        yield streams, history + (history[-1],)*(3-len(history)), first
        return
    i = (0,*it.accumulate(q))
    for bits in it.product((-1,1), repeat=sum(q)):
        nxt = tuple(s+bits[i[j]:i[j+1]] for j,s in enumerate(streams))
        yield from tree(nxt, history+(tuple(map(len,nxt)),))

def interleaved():
    rows = list(tree())
    counts = np.array([h for _,h,_ in rows])
    t = counts[:,-1,:]
    n = len(rows)
    j = np.array([i for _,_,i in rows])
    ii = np.arange(n)
    X = np.array([[s+(0,)*(int(t.max())-len(s)) for s in row] for row,_,_ in rows])
    fair = np.exp2(-t.sum(axis=1))
    def E(y):
        return np.tensordot(fair, y, axes=(0,0))
    def L(b, limit=t):
        return np.prod(1+b*X*(np.arange(X.shape[2])<limit[:,:,None]),axis=2)
    def eq(a,b):
        assert np.max(np.abs(a-b))<1e-11
    eq(fair.sum(),1)
    print("tree",n,E(t.sum(axis=1)),E(t[ii,j]==0))
    for k in (4,8,16,32):
        b, p = k**(-.5), k/128
        x = L(b)
        law, named = np.zeros(n), np.zeros(n)
        for z in it.product((0,1),repeat=4):
            z = np.array(z)
            term = p**sum(z)*(1-p)**(4-sum(z))*np.prod(x**z,axis=1)
            law += term
            named += term*(1-z[j])
        eq(E(law),1)
        eq(law,np.prod(1-p+p*x,axis=1))
        eq(named,law*(1-p)/(1-p+p*x[ii,j]))
        clip = L(b,np.minimum(t,k))
        eq(E(clip),1)
        kl, joint = E(-np.log(law)), E(-np.log(named))
        short = E(-np.log(1-p+p*clip).sum(axis=1))
        var = E(((clip-1)**2).sum(axis=1))
        output = E((t[ii,j]<k)*x[ii,j])
        hit = E(((t>=k)*clip).sum(axis=1))
        assert short<=p*p*var+1e-11
        assert kl<=short+2*p*hit+1e-11
        assert joint<=short+2*p*(hit+output)+1e-11
        assert output<=1+var**.5
        prev, a, cross = np.zeros_like(t), 0, 0
        visits = np.zeros_like(t)
        for r, d in enumerate((.3,.6,1.)):
            event = (counts[:,r,:]>=d*k)&((r==0)|(prev<a*k))
            pre = L(b,prev)
            eq(E(event*(pre-clip)),0)
            visits += event
            cross += E((event*pre).sum(axis=1))
            prev, a = counts[:,r,:], d
        assert np.all((t<k)|(visits>0)) and hit<=cross+1e-11
        print("scale",k,kl,joint,E((t>=k).sum(axis=1)),hit,cross,E(x[ii,j]))
    for shift in (0.,.125):
        # Verify the stopped coefficient isometry bound under the common mean.
        dens = np.prod(L(shift),axis=1)
        D = int(t.max())
        y = X/(1+shift*X)
        coeff = np.zeros((D+1,n,4))
        coeff[0] = 1
        for j0 in range(D):
            coeff[1:j0+2] += y[:,:,j0]*coeff[:j0+1]
        mean_t = E(dens[:,None]*t)
        for r in range(1,D+1):
            second = E(dens[:,None]*coeff[r]**2)
            bound = (1-shift**2)**(-r)*math.comb(D,r-1)*mean_t
            assert np.all(second<=bound*(1+1e-11))
        f0 = (L(shift+.25)+L(shift-.25))/2
        f1 = .75*L(shift)+.125*(L(shift+.5)+L(shift-.5))
        difference = sum((.25**r-.25*.5**r)*coeff[r] for r in range(2,D+1,2))
        eq(f0-f1,difference*L(shift))
        a, b = np.prod(f0,axis=1), np.prod(f1,axis=1)
        other = a[:,None]/f0
        eq(E(a),1)
        eq(E(b),1)
        eq(E(other*(f0-f1)),0)
        tv = E((a-b).clip(0))
        ub = E((other*(f0-f1).clip(0)).sum(axis=1))
        kl = E(a*np.log(a/b))
        chi = E((other*(f0-f1)**2/f1).sum(axis=1))
        assert tv<=ub+1e-11 and kl<=chi+1e-11
        print("transfer",shift,tv,ub,kl,chi)

# Even/odd binomial weights on equally spaced signed means.
def matched(d,q):
    T = q*q*d
    D = 2*q*(d+1)
    base = [D+2*j-d-1 for j in range(d+2)]
    powers = [[x**r for r in range(T+1)] for x in base]
    coef = [math.comb(d+1,j) for j in range(d+2)]
    reward, chi, cost = [], [], []
    for t in range(1,T+1):
        den = 2**d * D**t
        u, v, g = np.zeros((3,t+1))
        for h in range(t//2+1):
            wt = [c*powers[j][h]*powers[-1-j][t-h] for j,c in enumerate(coef)]
            a, b = sum(wt[::2]), sum(wt[1::2])
            assert a==b or t>d
            u[h]=u[t-h]=T*max(a-b,0)/den
            v[h]=v[t-h]=T*((a-b)/den)**2/(b/den)
            g[h]=g[t-h]=t*a/den
        reward.append(u)
        chi.append(v)
        cost.append(g)
    fixed = sum(math.comb(T,j)*x*2.**(-T)/T for j,x in enumerate(reward[-1]))
    tv = optimum(reward,cost,[0]*T)
    assert tv>=fixed*(1-1e-10)
    return fixed, tv, optimum(chi,cost,[0]*T)

print("versions",sys.version.split()[0],np.__version__)
for n in (4,16,64,256,1024,2048):
    print("stopped",n,*stopped(n))
interleaved()
for d in (1,3,5,7,9):
    for q in (1,2,4,8):
        result = matched(d,q)
        if q==8:
            print("matched",d,d*q*q,*result)

from fractions import Fraction
for q in range(2,21):
    for j in range(-8,9):
        m = Fraction(j,8)
        p = (1+m)/2
        a = b = 0
        for h in range(q+1):
            prob = math.comb(q,h)*p**h*(1-p)**(q-h)
            z = Fraction((2*h-q)**2-q, q*(q-1))
            a += prob*z
            b += prob*z*z
        assert a==m*m and b-a*a==2*(1-m*m)**2/(q*(q-1))+4*m*m*(1-m*m)/q
print("exact rational U-stat checks",19*17)
```

</details>
