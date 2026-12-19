# 允许拒答时，记住一次线性选择需要多少位？

2026-12-19 · [第二轮审稿](second-audit.md)引出的独立推导，待另一位读者核查。以下 $p$ 表示向量所在空间的维数。这个模型允许查询方向在整个球面上变化，不能直接替换有限商品、稀疏输入和共现计数的原模型。

## 问题和发现

一个已拟合的向量 $v$ 表示两种选择的打分差。只留下它的摘要，后来才见到输入 $x$，需要判断 $\langle v,x\rangle\ge0$。如果允许少量错误，方向存得粗一些就够了。如果系统必须在可能做错时说「无法确定」，则一个摘要代表的所有方向都必须在其作答区一致。许多方向各自的小误差可以分布在不同输入上，合起来消耗大量拒答机会。

**在球面均匀输入下**，固定一个小的正预算 $\epsilon$。允许错误率 $\epsilon$ 时花 $\Theta(p)$ 位就够了。换成拒答率至多 $\epsilon$、作答无误，所需位数成为 $\tfrac{p-1}{2}\log_2 p+O_\epsilon(p)$。后者的下界甚至适用于只要求绝不漏掉正例、允许额外报出 $\epsilon$ 质量的负例。下面分别核对单侧包含、双侧认证和有限点集。最后把错误与拒答同时纳入。

**文献中有一项直接冲突。** [Dutta、Ghosh 与 Moran，ITCS 2022，定理 3 和推论 5、6](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=5)给出半空间的外包与括号数上界 $(2/\epsilon)^{O(p)}$，明确讨论固定 $\epsilon$ 而维数增长的情形。这里的反例对任意分布版本和有限均匀点集版本都成立。若下文经独立检查无误，上述三处的维数依赖需要更正。[Braverman 等，COLT 2021，定理 3 及其后的问题](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5)给出的 $(p/\epsilon)^{O(p)}$ 上界与下界相容，按比特计在最坏分布上同阶。这个反例本身不判定分布式学习或线性规划的最优通信量。

## 一、精确口径

取 $p\ge3$，令 $\sigma$ 是 $S^{p-1}\subset\mathbb R^p$ 上的均匀概率，距离为弧度。考察经过原点的闭半空间在球面上的迹

$$
H_v=\{x:\langle v,x\rangle\ge0\},\qquad v\in S^{p-1}.
$$

对一般概率 $\mu$，以下口径与 [ITCS 版第 2 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=2)和[长版第 1–2 页](https://arxiv.org/pdf/2111.10048#page=2)一致。

- 一族外包集合中，每个 $H_v$ 都能找到一个 $U$，满足 $H_v\subseteq U$ 且 $\mu(U\setminus H_v)\le\epsilon$。记最小个数为 $N_{\rm out}$。
- 一族括号端点中，每个 $H_v$ 都能找到 $L,U$，满足 $L\subseteq H_v\subseteq U$ 且 $\mu(U\setminus L)\le\epsilon$。记最少的**端点集合数**为 $N_{[\,]}$。其对数才是括号熵。若改为数成对的 $(L,U)$，以下结论按比特计仍然成立。
- 端点只要求可测，不要求是半空间。有限点集 $X$ 时把 $H_v$ 换成 $H_v\cap X$，质量为点数除以 $|X|$。全部误差都是绝对质量。仅要求 $\mu(U\triangle H_v)\le\epsilon$ 会允许正负两类错误，不能提供单侧包含。

一个确定性零错误拒答规则给出一对端点。把回答正的区域记成 $L$，把回答正或拒答的区域记成 $U$ 即可。反向也成立。下界使用的半球是全体半空间的子类，球面均匀概率也是 $\mathbb R^p$ 上的概率测度。

## 二、球面上的外包下界

记半径为 $r$ 的球冠质量为

$$
F_p(r)=\frac1{I_p}\int_0^r\sin^{p-2}t\,dt,\qquad
I_p=\int_0^\pi\sin^{p-2}t\,dt,\qquad
F_p(\pi/2+r_a)=1/2+a.
$$

$F_p$ 在 $r\ge\pi$ 时延为一。写 $A^{<s}$ 表示到 $A$ 的角距离严格小于 $s$ 的点集。球面等周不等式给出

$$
\sigma(A)=F_p(\theta)\ \Longrightarrow\
\sigma(A^{<s})\ge F_p(\theta+s)
$$

其中 $A$ 非空闭，$s>0$。闭邻域的版本对半径从下方取极限即可。[Ingber、Courtade 与 Weissman，IEEE TIT 2015，引理 2](https://people.eecs.berkeley.edu/~courtade/pdfs/IngberEtAl_TIT2015.pdf#page=7)列明角距离版本。他们已在[相似查询压缩反向证明的式 80–81](https://arxiv.org/pdf/1307.6609#page=20)中用球冠控制同一摘要引出的邻域扩张。这里需要核对半球边界、固定错误质量和随维数增长的常数。

**关键一步。** 对能用的外包 $U$，取所有由它覆盖的法向量的闭包 $A_U$。若 $x$ 到 $A_U$ 的角距离小于 $\pi/2$，就有一条实际由 $U$ 覆盖的法向量与 $x$ 成锐角，故 $x\in U$。于是

$$
F_p(\pi/2+\theta_U)\le \sigma(A_U^{<\pi/2})
\le \sigma(U)\le 1/2+\epsilon,\qquad
\sigma(A_U)=F_p(\theta_U).
$$

所以 $\theta_U\le r_\epsilon$。外包族必须覆盖所有法向量。即使只要求每个半球在零测集之外被包含，取已有法向量的可数稠密子集，开半球之并仍覆盖上述开邻域，例外集只需可数并。因而

$$
N_{\rm out}\ge 1/F_p(r_\epsilon).
$$

这条连续单侧下界已有直接先例。[CapCover Filter，2026 年预印本，定理 IV.10](https://arxiv.org/pdf/2611.20132#page=7)取一个被存储的点、角阈值 $\pi/2$、负例中的条件误报率 $2\epsilon$，即得同一球冠公式。负例质量为 $1/2$，所以对应绝对误报质量 $\epsilon$。该文按整个字节计价，证明按状态数计数。本文不把这一单侧论证列为原创。

**括号的较强版本。** 对每个 $v$，其对应的两个端点至少有一个的单侧误差至多 $\epsilon/2$。若这个端点是下界 $L$，对补集和反向法线应用上一步，开闭边界不影响质量。每个端点按质量高于或低于 $1/2$ 只能担任一种角色。质量恰为 $1/2$ 时，两种角色各自能覆盖的法线集均为零测。因此 $N_{[\,]}\ge1/F_p(r_{\epsilon/2})$。若直接按端点对计数，同一对的两端误差由质量固定，仍可选单侧误差更小的一端作证。

**上界。** 取极大两两角距大于 $r$ 的法向量集。半径 $r/2$ 的球冠不交，故个数至多 $1/F_p(r/2)$，半径 $r$ 则覆盖球面。对每个中心，以 $\pi/2+r$ 和 $\pi/2-r$ 为外、内球冠半径，三角不等式保证夹住所有距中心至多 $r$ 的法线对应的半球。外包取 $r=r_\epsilon$，括号取 $r=r_{\epsilon/2}$，就得到

$$
\frac1{F_p(r_\epsilon)}\le N_{\rm out}\le\frac1{F_p(r_\epsilon/2)},\qquad
\frac1{F_p(r_{\epsilon/2})}\le N_{[\,]}\le\frac2{F_p(r_{\epsilon/2}/2)} .
$$

**常数。** 对 $0\le t\le1/\sqrt p$，$\cos^{p-2}t\ge(1-1/(2p))^{p-2}\ge1/2$。对 $0\le t\le\pi/2$，$\cos t\le \exp(-t^2/2)$。由此

$$
\frac1{\sqrt p}\le I_p\le\sqrt{\frac{2\pi}{p-2}}\le\frac5{\sqrt p},\qquad
\frac a{\sqrt p}\le r_a\le\frac{10a}{\sqrt p}\quad(0\le a\le1/16).
$$

最后一式用赤道侧宽 $t$ 的带状区域质量介于 $t\sqrt p/10$ 和 $t\sqrt p$ 之间，先在 $t=1/\sqrt p$ 检查覆盖范围。对 $0<r\le\pi/2$，在 $[r/2,r]$ 上用 $\sin t\ge r/\pi$，并用 $I_p\le\pi$，另一侧用 $\sin t\le t$，有

$$
\left(\frac r{2\pi}\right)^{p-1}\le F_p(r)\le
\frac{\sqrt p}{p-1}r^{p-1}\le r^{p-1}.
$$

因此 $0<\epsilon\le1/16$ 时，两种数的对数都等于

$$
(p-1)\log_2(\sqrt p/\epsilon)+O(p).
$$

这里的 $O(p)$ 常数与 $p,\epsilon$ 无关。特别地，一侧外包至少要 $(\sqrt p/(10\epsilon))^{p-1}$ 个。对照允许双向错误的普通分类，两个方向的异号概率恰为夹角除以 $\pi$，可看它们张成平面中的均匀方位角。取半径 $\pi\epsilon$ 的法线网即得 $O(p\log(1/\epsilon))$ 位。任意两个共用消息的方向夹角至多 $2\pi\epsilon$，故固定小 $\epsilon$ 下线性位数也有必要。

## 三、有限点集同样构成反例

这一步独立于把有限点集上界推广到连续分布的任何论证。取 $0<\epsilon\le1/64$，$\eta=\epsilon/\sqrt p$。可以选一组互不相同且关于原点对称的点 $X$，使均匀球面点 $Y$ 和均匀样本点 $Z\in X$ 有一个耦合满足

$$
\Pr(\angle(Y,Z)>\eta)\le\epsilon.
$$

具体取半径 $\eta/2$ 的网，按最近中心分成直径至多 $\eta$ 的格，边界按编号打破同分。格数 $K\le1/F_p(\eta/4)\le(8\pi\sqrt p/\epsilon)^{p-1}$。令 $n_0=\lceil K/\epsilon\rceil$，把格质量乘 $n_0$，先向下取整再按小数部分补足到总数 $n_0$。每格误差至多 $1/n_0$，格分布总变差至多 $K/(2n_0)$。在每个正质量格选取对应个数的不同点，避开已有点及其对跖点。先尽量在同格配对，再把剩余质量任意配对，即得到所需耦合。最后对 $Y,Z$ 同时乘一个公平随机符号，$Y$ 仍为均匀，$Z$ 在一共 $2n_0$ 个互异点上均匀。

记点集均匀测度为 $\nu$。每个 $H_v$ 都满足

$$
1/2\le\nu(H_v)\le F_p(\pi/2+\eta)+\epsilon\le1/2+2\epsilon.
$$

下界来自对跖对，上界来自耦合。取任一有效有限外包 $C\subseteq X$。它的质量至多 $1/2+3\epsilon$。令 $A_C$ 为它覆盖的法向量闭包，$\sigma(A_C)=F_p(\theta_C)$。当 $Z$ 到 $A_C$ 的角距严格小于 $\pi/2$ 时必有 $Z\in C$。于是

$$
F_p(\pi/2-\eta+\theta_C)
\le\sigma(A_C^{<\pi/2-\eta})
\le\nu(C)+\epsilon\le1/2+4\epsilon.
$$

得到 $\theta_C\le\eta+r_{4\epsilon}\le41\epsilon/\sqrt p$。这界控制了**每一个**有限外包所能代表的法向量球面质量。于是

$$
\boxed{\displaystyle
N_{[\,]}(X)\ \ge\ N_{\rm out}(X)\
\ge\ \left(\frac{\sqrt p}{41\epsilon}\right)^{p-1}.}
$$

这就与固定 $\epsilon$ 时 $\exp(O(p))$ 的维数依赖冲突。对于一般半空间，[Braverman 等的定理 3](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5)结合此式，给出有限点集上取最坏情形的外包熵 $\Theta(p\log(p/\epsilon))$。同阶括号上界由半误差的外包及补集构成。

### 点数只比维数多一个多项式因子

上面的直接离散化可能用很多点。为排除「只对特别大的点数有影响」这一解释，固定 $\epsilon_0=1/128$，取 $m=\lfloor\ln p/\ln\ln p\rfloor$，$g=\lfloor p/m\rfloor$。在 $g$ 个互相正交的 $m$ 维坐标块中，各放一份按误差 $2\epsilon_0$ 离散化的相同点集。由点数界，总点数至多 $p^{3/2+o(1)}$。取独立的单位法线 $v_j\in S^{m-1}$，将它们拼接后除以 $\sqrt g$，余坐标填零。一条经过原点的半空间便在各块实现各自的半球。

若外包在整个点集上的多报比例至多 $\epsilon_0$，则至少一半的块各自至多多报 $2\epsilon_0$，并且任何一块都不能漏报。对一个固定的全局外包，每块的子集已定。由上段的**单个外包**质量界，它能覆盖的法线组在乘积测度下至多为

$$
2^g\left(\frac{82\epsilon_0}{\sqrt m}\right)^{(m-1)g/2}.
$$

这里先选达标块，再对独立法线乘概率。所有组都要覆盖，因此仅用多项式个点就能使外包熵达到 $\Omega(p\log\log p)$，同样排除固定预算的线性位数。

### 核对常数的来源

[长版第 18 页对推论 2.5 的证明](https://arxiv.org/pdf/2111.10048#page=18)把 $M^*(1/2)$ 估为 $O(2^{5p/2})$，援用[其定理 3.7](https://arxiv.org/pdf/2111.10048#page=9)。[Mustafa 与 Ray 的定理 3(a)](https://lipn.fr/~mustafa/Research/Papers/macbeath_journal.pdf#page=3)及[证明中的浅切分](https://lipn.fr/~mustafa/Research/Papers/macbeath_journal.pdf#page=7)给出对阈值的阶数，不能据此把所有随维数变化的常数吸收到固定底数里。下面直接检查所需的特殊情形。

取上面的单块对称点集，$\epsilon=1/64$。每个闭半球至少含一半的点。一个 $1/2$-heavy $1/2$-Mnet 必须为每个这样的半球提供一个被完全包含、点数不少于总数四分之一的子集 $T$。无论按半球自身大小还是按门槛计算这一比例都足够。令 $A_T$ 是包含 $T$ 的所有法线的闭集。到 $-A_T$ 角距严格小于 $\pi/2$ 的样本点必在 $T$ 外，故若 $\sigma(A_T)=F_p(\theta)$，同样的耦合给出

$$
F_p(\pi/2-\eta+\theta)\le3/4+1/64.
$$

均匀球面点的第一坐标有二阶矩 $1/p$。取 $p\ge16$，则 $F_p(\pi/2+\arcsin(3/\sqrt p))\ge8/9$，故 $\theta\le\eta+\arcsin(3/\sqrt p)\le6/\sqrt p$。由此至少需要 $(\sqrt p/6)^{p-1}$ 个 $T$。这单独排除了上述固定底数估计。不涉及固定维数下只让误差门槛趋零的结论。

## 四、同时允许拒答和错答

一侧包含要求绝不能漏报。放宽到允许极低的错误概率时，保留信息的代价会如何变化？本节推导不依赖第三节对文献的判断。

### 设定和结果

编码器知道单位向量 $v$，留下 $M$ 种消息之一。解码器随后看到独立的均匀球面输入 $x$，可答正、负或拒答。所有映射可测。对**每个** $v$，拒答概率至多 $\epsilon$，答错概率至多 $\delta$，概率同时对 $x$ 和与输入独立的公共或私有随机性计算。两者都以全部请求为分母。固定长度只收 $\lceil\log_2 M\rceil$ 位，编解码时间不限。

下文 $p\ge3$，$0<a=\epsilon+\delta\le1/64$。记 $M_*$ 为允许随机的最少消息数。设

$$
J=\min\{p,\ 1+\ln(a/\delta)\},\qquad \delta=0\text{ 时取 }J=p.
$$

则

$$
\boxed{\displaystyle
\log_2 M_*=(p-1)\left(\log_2\frac1a+\frac12\log_2 J\right)+O(p).}
$$

加性误差中的常数与三个参数无关。下界甚至只要求对均匀独立的 $v,x$ 平均达标，上界是确定性规则且每个 $v$ 都达标。下面还给出更精确的非渐近表达。

固定 $0<\epsilon<1/64$ 时，若 $\delta$ 随维数按幂次趋零，额外开销的主项为 $\tfrac p2\log_2\ln p$。若 $\delta=\exp(-p^\alpha)$ 且 $0<\alpha\le1$，主项为 $\tfrac{\alpha p}{2}\log_2 p$。当 $\delta$ 达到指数小或为零时，主项相同。相比之下，允许小的固定正错率时只需线性位数。最后一项也可由下文的球冠界直接看出。

### 一个方向摘要的误差

取一个已知中心 $w$，当 $|\langle w,x\rangle|\le\sin r_{\epsilon/2}$ 时拒答，其余按中心的符号回答。拒答率恰为 $\epsilon$。真实法线与中心夹角为 $t$ 时，错误质量为

$$
\Psi_p(t,\epsilon)=\frac1\pi\int_0^t
\left(1-\frac{\sin^2 r_{\epsilon/2}}{\sin^2 s}\right)_+^{(p-2)/2}\,ds,
\qquad 0\le t\le\pi .
$$

当 $\epsilon=0$ 时取 $\Psi_p=t/\pi$，单点处的被积值不影响积分。推导如下。在两法线的平面上，$x$ 的投影半径 $R$ 与均匀方位角独立。用独立标准正态向量归一化生成 $x$，前两坐标平方和服从两自由度卡方分布，故

$$
\Pr(R>z)=\mathbb E\exp\left(-\frac{z^2}{2(1-z^2)}\sum_{j=3}^p G_j^2\right)
=(1-z^2)^{(p-2)/2},\quad 0\le z<1.
$$

两个符号相反的扇区各宽 $t$。从中心的分界线起量角 $s$，作答需 $R\sin s>\sin r_{\epsilon/2}$。积分得到上式。两法线平行时任选一个含它们的平面。函数 $\Psi_p$ 在 $[0,\pi]$ 上不减，在 $[0,\pi/2]$ 上凸，且

$$
t/\pi-\epsilon\le\Psi_p(t,\epsilon)\le t/\pi.
$$

定义 $\tau$ 为 $[0,\pi/2]$ 内满足 $\Psi_p(t,\epsilon)\le\delta$ 的最大 $t$。当 $\delta=0$ 时 $\tau=r_{\epsilon/2}$。总有 $0<\tau\le\pi a$。本节证明下面的界，其中 $C$ 是绝对常数。

$$
\frac{e^{-6}}{p F_p(\tau)}
\le M_*
\le \min\left\{\frac1{F_p(\tau/2)},\frac{Cp\ln(Cp/\tau)}{F_p(\tau)}\right\}.
$$

上界第一项直接取角半径 $\tau$ 的覆盖，每个中心使用上面的拒答规则。第二项先取半径 $\tau/p$ 的网，大小至多 $(4\pi p/\tau)^{p-1}$。再独立均匀抽球冠中心，每个网点被单个半径 $(1-1/p)\tau$ 的球冠覆盖的概率至少为

$$
F_p((1-1/p)\tau)\ge (1-1/p)^{p-1}F_p(\tau)\ge e^{-1}F_p(\tau).
$$

这里用 $\sin(\lambda s)\ge\lambda\sin s$，$0\le\lambda\le1$。对网点取并界即得所述中心数量。网点全被覆盖后，半径放回 $\tau$ 即覆盖整球。

### 任意形状的消息区域

固定全部随机性，某条消息代表一片法线 $A$，质量为 $u>0$。该消息的正、负作答区域为 $P,N$，拒答质量为 $b$。设 $T$ 是均匀落在极角半径 $F_p^{-1}(u)$ 的球冠内的点到北极的角距。该消息在均匀 $v\in A$、独立均匀 $x$ 下的平均错率至少为

$$
\mathcal E(u,b)=\mathbb E\,\Psi_p(T,b).
$$

**证明。** 对正答区域的正确质量，除以 $u$ 以前，积分为

$$
\iint {\bf1}_A(v){\bf1}_P(x){\bf1}_{[0,1]}(\langle v,x\rangle)
\,d\sigma(v)\,d\sigma(x).
$$

由 [Baernstein–Taylor 球面重排不等式，见 O'Neill 定理 1.1](https://arxiv.org/pdf/1810.06813v1#page=1)，替换为相同质量的两个北极球冠只会增大它。负答区域用 $-N$ 作同样变换，得到相同的北极法线冠和一个南极作答冠。零内积事件的乘积测度为零。两作答冠面积之和不超过一，故除零测边界外不会重叠。

固定这个北极法线冠，给定输入极角 $s$，正答的条件错误概率随 $s$ 不减。先看法线冠半径不超过 $\pi/2$ 的情形。给定法线极角 $t$，错误等价于纬球上均匀单位向量的一坐标小于 $-\cot t\cot s$，阈值随 $s$ 不减。再对 $t$ 积分即可。若法线冠大于半球，从全球错误质量 $1/2$ 减去南极补冠的相应质量，再除以 $u$。南极补冠的正答错误概率随 $s$ 不增，所以结论仍然成立。

因此，对一个极区作答，错误质量是作答面积的凸函数，边际代价由该极区边缘的条件错误概率给出。另一极区具有相同函数。固定总面积 $1-b$ 时，等分使错误之和最小。这恰好是上面按中心符号作答、赤道带拒答的规则。证明还给出 $\mathcal E(u,b)$ 随 $b$ 不增且凸。因 $\Psi_p$ 随 $t$ 不减，$\mathcal E(u,b)$ 随 $u$ 不减。

### 随机消息也要付出的位数

给 $v$ 均匀先验，固定全部独立随机种子，每种实现都把法线划成至多 $M$ 片。质量小于 $u_0=1/(pM)$ 的片合计至多 $1/p$。保留其余片，再将种子一同纳入条件分布。记 $\beta=p/(p-1)$。保留部分的平均拒答与错答分别至多为 $\beta\epsilon,\beta\delta$。用上面的单调性及对 $b$ 的 Jensen 不等式，得

$$
\mathcal E(u_0,\beta\epsilon)\le\beta\delta .
$$

取 $r=\min\{\pi/4,F_p^{-1}(u_0)\}$，把平均改在半径 $r$ 的冠里只会降低 $\mathcal E$。在 $[0,\pi/4]$ 上，$t\cot t\ge1/2$，所以 $\sin(\lambda t)\le\sqrt\lambda\sin t$ 对 $0\le\lambda\le1$ 成立。代入积分得 $F_p(\lambda r)/F_p(r)\le\lambda^{p/2}$。因此冠内平均极角至少为

$$
r\left(1-\int_0^1\lambda^{p/2}d\lambda\right)=\frac p{p+2}r.
$$

用 $\Psi_p$ 对极角的凸性，得 $\Psi_p(pr/(p+2),\beta\epsilon)\le\beta\delta$。若 $r=\pi/4$，则 $p/(4(p+2))\le\beta a$，与 $p\ge3,\ a\le1/64$ 矛盾。因此

$$
F_p^{-1}(u_0)\le(1+2/p)\tau',\qquad
\tau'=\tau_p(\beta\epsilon,\beta\delta),
$$

其中 $\tau_p$ 表示用指定两个预算重算 $\tau$。

还需控制轻微放宽预算的效果。令 $c=(1+2/(p-1))^2$。两条拒答带的半宽 $r_{\epsilon/2},r_{\beta\epsilon/2}$ 都至多 $1/\sqrt p$。在这段内 $\cos^{p-2}t$ 介于 $1/2$ 与 1 之间。比较新增带宽与原带宽，得 $r_{\beta\epsilon/2}\le (1+2(\beta-1))r_{\epsilon/2}=\sqrt c\,r_{\epsilon/2}$，正弦值也满足同一不等式。另一方面，$c\tau\le4\pi a<\pi/4$，故 $\sin(cs)\ge\sqrt c\,\sin s$ 对 $0\le s\le\tau$ 成立。在积分中换元可得

$$
\Psi_p(c\tau,\beta\epsilon)\ge c\Psi_p(\tau,\epsilon)=c\delta.
$$

若 $\delta>0$，由 $c\ge\beta$ 和正值段的严格递增性得 $\tau'\le c\tau$。若 $\delta=0$，直接用带宽不等式。最后用正弦凹性放大球冠，

$$
\frac1{pM}=u_0\le F_p((1+2/p)c\tau)
\le ((1+2/p)c)^{p-1} F_p(\tau)\le e^6 F_p(\tau).
$$

这证明了非渐近下界。

### 读出参数的阶数

只需证 $\tau=\Theta(a/\sqrt J)$。若 $\delta=0$，由赤道带宽界即得。若 $\delta\ge a/2$，由 $\pi\delta\le\tau\le\pi a$ 即得。余下 $0<\delta<a/2$，此时

$$
\frac{a}{2\pi\sqrt p}\le \sin r_{\epsilon/2}\le\frac{5a}{\sqrt p}.
$$

用 $\sin s\le t$ 及 $1-y\le e^{-y}$，有绝对常数 $c_1>0$ 使

$$
\Psi_p(t,\epsilon)\le(t/\pi)\exp(-c_1a^2/t^2),\qquad 0<t\le\pi/4.
$$

若 $J<p$，代入 $t=c_2 a/\sqrt J$，取足够小的绝对常数 $c_2$ 就能使右侧至多 $\delta$。若 $J=p$ 则 $\tau\ge r_{\epsilon/2}\ge a/(4\sqrt p)$。这给出所需的 $\tau$ 下界。

反过来，若 $\tau\le 20\pi a/\sqrt p$，上界已成立。否则在 $[\tau/2,\tau]$ 有 $\sin s\ge\tau/\pi$，正弦之比至多 $1/2$。用 $\ln(1-y)\ge-2y$ 对 $0\le y\le1/4$ 的界，得

$$
\delta=\Psi_p(\tau,\epsilon)\ge
\frac{\tau}{2\pi}\exp(-25\pi^2 a^2/\tau^2).
$$

所以 $1+\ln(a/\delta)\le1+\ln(2\pi a/\tau)+25\pi^2a^2/\tau^2=O(a^2/\tau^2)$，末步用 $a/\tau\ge1/\pi$。这就给出所需上界。将 $\tau$ 的估计与第二节的球冠质量界代回消息数两侧，即得本节开头的位数公式。

## 五、查询方向不均匀时的一个充分条件

球面推导提供了下界，也提供了便于计算的参照。实际比较的方向可能来自有限目录，分布可能跟用户向量有关。下面只在真实分界附近约束质量。对每个允许的向量与查询分布组合 $(v,\mu)$，设 $X\sim\mu$，要求

$$
\Pr(S\le z)\le Kz+c_0a\quad(z\ge0),\qquad
S=\sqrt p\,|\langle v,X\rangle|.
$$

其中 $K\ge1$ 是公开常数，$c_0>0$ 取足够小的绝对常数。$X$ 仍在单位球面上，且在给定 $v,\mu$ 后与编码随机性独立。约束只用真实 $v$，允许少量正好落在边界的查询。若同分很多，条件就可能失败。

**充分性。** 沿用第四节的 $a,J$。存在一个固定有限码本，解码器不需公共随机性。编码器只知道 $v$ 和公开参数、用私有随机性时，对每个这样的组合能同时满足两个预算，消息长度至多

$$
(p-1)\left(\log_2(K/a)+\tfrac12\log_2 J\right)+O(p).
$$

若编码器知道 $\mu$，还能从同一码本中选一条确定的消息。对固定 $K\ge2$，这一类的最坏位数与第四节主项相同，因为球面均匀输入满足条件。此时 $S$ 的密度为 $2(1-s^2/p)^{(p-3)/2}/(\sqrt p I_p)\le2$，$0\le s\le\sqrt p$。这个最坏下界不保证在某个指定的有限目录上成立。

### 只把一个方向编号传给解码器

对 $0<\rho<1/8$，令网格间距 $\Delta=\rho/\sqrt p$。每个 $v_i$ 独立随机舍入到相邻的两个网格点之一，向上取整的概率取 $v_i/\Delta$ 的小数部分。记得到的向量为 $W$，解码时直接使用这个向量，其长度可以略偏离一。网格近似及无偏随机舍入各有先例，见 [Pagh 与 Sivertsen 第 3 节](https://arxiv.org/pdf/1909.10766#page=6)及 [QSGD 第 3.1 节](https://arxiv.org/pdf/1610.02132#page=5)。

有 $\mathbb E W_i=v_i$ 且 $\|W-v\|_2\le\rho$。对每个固定单位查询 $x$，各项 $(W_i-v_i)x_i$ 独立，取值区间长度至多 $\Delta|x_i|$，长度平方和至多 $\rho^2/p$。因此 Hoeffding 不等式给出

$$
Z_x=\frac{\sqrt p}{\rho}|\langle W-v,x\rangle|\le\sqrt p,\qquad
\Pr(Z_x\ge z)\le 2\exp(-2z^2)\quad(z\ge0).
$$

还要计入消息长度。用所有满足 $1-\rho\le\|W\|_2\le1+\rho$ 的网格点作固定码本，存所选点的编号。给每个点放一个边长 $\Delta$ 的立方体，内部互不相交，且都在内外半径 $1\mp3\rho/2$ 的球壳里。若 $V_p$ 是单位球体积，码本大小至多

$$
\frac{V_p\big[(1+3\rho/2)^p-(1-3\rho/2)^p\big]}{\Delta^p}
\le (2\pi e)^{p/2}\,3p(1+3\rho/2)^{p-1}\rho^{-(p-1)}
\le(C/\rho)^{p-1}.
$$

此处 $V_p\le(2\pi e/p)^{p/2}$ 由在半径 $\sqrt p$ 的球上积分 $\exp(-\|x\|^2/2)$ 并与全空间积分比较得到。使用球壳可保留 $p-1$ 的指数，尤其在误差预算极小时有用。以下 $c,C$ 表示可变的正绝对常数。

### 从投影误差到两个预算

取 $\rho=c_1a/(K\sqrt J)$，$c_1>0$ 足够小。对任一固定正常数 $c$，由局部条件和尾积分有

$$
\mathbb E e^{-c S^2/\rho^2}
=\int_0^\infty 2ct e^{-ct^2}\Pr(S\le\rho t)\,dt
\le C_c K\rho+c_0a .
$$

- 若 $\delta\ge a/2$，直接按 $W$ 的符号作答。错误须有 $\rho Z_X\ge S$。先给定 $X$ 用投影尾界，再用上式积分，得错率至多 $C(K\rho+c_0a)$，可使其小于 $\delta/4$。
- 若 $\delta<a/2$，取 $h=\epsilon/(16K)$，在 $\sqrt p\,|\langle W,X\rangle|\le h$ 时拒答。拒答须有 $S\le2h$ 或 $\rho Z_X\ge S/2$。拒答率至多 $\epsilon/8+c_0a+C(K\rho+c_0a)$，可使其至多 $\epsilon/2$。若答错则 $\rho Z_X\ge h+S$。当 $J=p$ 时，$\rho\sqrt p<h$，所以答错不可能发生。其余情形的错率至多 $C(K\rho+c_0a)e^{-c h^2/\rho^2}$。因 $h\ge a/(32K)$ 且 $J=1+\ln(a/\delta)$，取足够小的 $c_1,c_0$ 即可使它至多 $\delta/4$。

这证明了私有随机编码的上界。若编码器知道 $\mu$，按每个条目的实际错率和拒答率分别用 Markov 不等式，超预算条目在选择分布下的总质量至多 $1/4+1/2<1$。为零的预算已被严格满足，因而总有一条确定消息同时合格。

## 两套坐标下的数值复核

第四节按两法线张成平面的投影半径积分。另可固定查询相对中心赤道的仰角 $s$，在其余 $p-1$ 个坐标形成的纬球上积分。给定仰角，异号要求该纬球单位向量的第一坐标低于 $-\tan s/\tan t$。两侧合并得到

$$
\Psi_p(t,\epsilon)=I_p^{-1}\int_{r_{\epsilon/2}}^t
\cos^{p-2}s\, I_{1-(\tan s/\tan t)^2}\!\left((p-2)/2,1/2\right)\,ds
$$

适用于 $r_{\epsilon/2}<t<\pi/2$，$I_z(\cdot,\cdot)$ 表示正则化不完全 Beta 函数。两套积分在 42 组参数上按下列脚本核对，最大绝对差小于 $3\times10^{-18}$。这是浮点交叉检查，不能替代重排不等式和量词证明。从仓库根目录使用锁文件、Python 3.12.16、SciPy 1.18.1。

```sh
export UV_CACHE_DIR=/tmp/uv-c2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 16 uv run --locked --offline python - <<'PY'
from itertools import product
from math import asin, cos, pi, sin, sqrt, tan
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta, betainc, betaincinv

def error(t, e, p):
    h = asin(sqrt(betaincinv(.5, (p-1)/2, e)))
    if t <= h:
        return 0., 0.
    def integral(f):
        return quad(f, h, t, epsabs=1e-18, epsrel=1e-11)[0]
    a = integral(lambda s: max(0., 1-(sin(h)/sin(s))**2)**((p-2)/2)) / pi
    b = integral(lambda s: cos(s)**(p-2)*betainc(
        (p-2)/2, .5, max(0., 1-(tan(s)/tan(t))**2))) / beta(.5, (p-1)/2)
    return a, b

diff = []
for p, e, d in product((3, 4, 7, 16, 32, 64, 256), (0., 1/128, 1/512), (1/2048, 1e-8)):
    t = brentq(lambda t: error(t, e, p)[0] - d, 0, pi/4, xtol=1e-16)
    a, b = error(t, e, p)
    diff.append(abs(a-b))
print(len(diff), max(diff))
PY
```

## 解释和后续核查

球面假设使「输入」可以是一个向量查询，也可以是两个候选的特征差方向。结论度量保存一条已经给定的线性分界所需的最坏消息长度。它没有从交互数据识别真实偏好，也没有把拟合模型的预测当作用户会选哪件的保证。若只有有限个已知候选对，输入分布可能非常不同。不能据此推翻[原研究](README.md)中的集合编码或随机近似上界。

相似性查询压缩已有同类球冠论证。[Ingber 等](https://arxiv.org/pdf/1307.6609#page=20)和[Steiner 等的有限长度分析](https://arxiv.org/pdf/1404.5173#page=20)约束漏报并研究误报。[CapCover](https://arxiv.org/pdf/2611.20132#page=7)直接覆盖连续单侧下界。[Pagh 与 Sivertsen](https://arxiv.org/pdf/1909.10766#page=3)研究必须区分两个内积阈值的情形。第四节同时考察两个方向的错答及单独的拒答区域。另一类相关研究从带噪数据中学习半空间，考察样本和计算复杂度，例如[Diakonikolas、Ren 与 Zarifis，NeurIPS 2024](https://proceedings.neurips.cc/paper_files/paper/2024/file/4fa8c1f39d3872d3a38d910e2c37f4c0-Paper-Conference.pdf#page=3)。[Montasser 的在线拒答工作](https://arxiv.org/pdf/2611.37947#page=7)也用括号，但其引理 1 采用了保留维数因子的界。本轮沿外包、括号、球面相似查询和可靠学习检索，未查到覆盖上述全部推导的文献或修订。这个检索不穷尽。

建议独立复核三处。其一，检查定理 3 的所有量词、原作者是否已有勘误以及本稿的有限化。其二，复查第四节对随机种子和较大消息区域的条件化、第五节随机舍入后的投影尾界和球壳计数。其三，查找允许漏报的相似性编码、带拒答的向量量化及单向通信下界是否已有同一插值。独立复核前保留为候选发现。
