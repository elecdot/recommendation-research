# 半空间外包及双预算编码的独立审阅

2026-12-19 · 独立 AI 审阅。[原稿](brackets.md)的 SHA-256 前 12 位是 `386e05224737`。下面先报告对原稿五节的复核，再列出本轮推导的加强版。加强版还需要另一位读者检查。

## 判断

1. 有限点集和连续球面两个反例均成立。冲突针对 ITCS 2022 定理 3、推论 5 和 6 中**维数增长时的统一常数**。固定维数的多项式误差依赖、分布式学习的通信复杂度下界、隐私算法的必要样本量是另外的问题。
2. 双预算位数式成立，包括公共随机性、私有随机性以及只对两输入独立均匀平均的下界。第五节的上界也成立，保留了查询相对真实分界的质量条件。应把逐点无误与逐方向概率零区分开。
3. 连续单侧公式已有直接先例。更有分量的结果是回答半空间外包的维数问题、说明一个实际使用的弱化条件仍会失败，以及给出任意可测消息和解码区域的联合错答与拒答界。仍不能从这些结果推断实际推荐任务需要的位数。

## 原文、常数和后续使用

[ITCS 2022 论文第 59:5 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=5)的定理 3 对每个有限点集给出一个通用集合族，族中成员任意。每个半空间的迹必须被某成员包含，多报按**全体**点数归一化。文中明确固定误差让维数增加。[第 59:6 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=6)甚至写出指数常数小于 7.03。把 $\left(2/\epsilon\right)^{O(p)}$ 中的隐常数理解成可依赖 $p$ 无法解释这些论断。推论 5 数括号端点，推论 6 明写所有概率测度。

[长版第 2 页](https://arxiv.org/pdf/2111.10048v1#page=2)规定，$\lambda$-heavy $\epsilon$-Mnet 对每个 $|S|\ge\epsilon|X|$ 的范围都要有 $T\subseteq S$ 且 $|T|\ge\lambda|S|$。[第 9 页定理 3.7](https://arxiv.org/pdf/2111.10048v1#page=9)和[第 18 页对 2.5 的证明](https://arxiv.org/pdf/2111.10048v1#page=18)之间有两处应分清。

- [Mustafa–Ray 定理 3(a)](https://lipn.fr/~mustafa/Research/Papers/macbeath_journal.pdf#page=3)给出 $O(\epsilon^{-\lfloor p/2\rfloor})$。[浅切分构造](https://lipn.fr/~mustafa/Research/Papers/macbeath_journal.pdf#page=7)中出现 $4^p$，另有渐近符号和几何复杂度函数。仅这个公式不能推出 $M^*(1/2)=O(2^{5p/2})$。下文直接排除后一估计，完全不需要判定上游每个隐常数。
- 第 18 页还将 VC 维数 $d_0$ 取为 $p/2$。仿射半空间能打散 $p+1$ 个仿射独立点，因为任意指定的 $\pm1$ 值都能由仿射函数插值。即便只看齐次类，坐标单位向量也能打散。[会议版备注 8](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=6)已给出一般半空间的正确 VC 维数。单改此项无法修复 Mnet 估计。

**版本核对。** [DROPS 页面](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ITCS.2022.59)、[arXiv 历史](https://arxiv.org/abs/2111.10048)和[Moran 的发表列表](https://shaymrn.cs.technion.ac.il/publications.html)未见更正，arXiv 只列 v1。[Ghosh 的论文列表第 24 项](https://sites.google.com/site/homepagearijitghosh/papersbyyear)标注 2026 年已获 *Combinatorics, Probability and Computing* 接收，所列论文链接仍为 arXiv 和 ITCS。按标题、作者、erratum、corrigendum、halfspace containers 及 Cambridge 期刊站点追查，未取得经修订的期刊全文。此处判断限于可核对的版本。期刊版可能改过，首次公开报告前应再查。

### 有限证据及一个被实际采用的弱条件

先用原稿的对跖点集，但只考察避开所有边界的法线。这些法线占满球面测度。每个迹恰有一半点。假设只要求对每个这样的迹，有一个包含它且至多占全体 $3/4$ 的集合 $C$。令 $A$ 为同一 $C$ 能覆盖的这些法线的闭包。

取原稿的离散误差 $\xi=1/64$、位置误差 $\eta=\xi/\sqrt p$。若 $Y$ 到 $A$ 的距离小于 $\pi/2-\eta$，在耦合成功时样本点 $Z$ 必定属于 $C$。记 $\sigma(A)=F_p(\theta)$。等周不等式给出

$$
F_p(\theta+\pi/2-\eta)\le3/4+\xi.
$$

球面坐标方差为 $1/p$，故 $p\ge16$ 时 $F_p(\pi/2+\arcsin(3/\sqrt p))\ge8/9$。于是 $\theta\le\eta+\arcsin(3/\sqrt p)\le6/\sqrt p$。每个 $C$ 的法线质量至多 $(6/\sqrt p)^{p-1}$。即使只处理上述满测度法线，仍需至少 $(\sqrt p/6)^{p-1}$ 个集合。取补集并将法线反向，便得到完全相同的 $1/2$-heavy $1/2$-Mnet 下界。若要求同一对相反法线中只覆盖一面，只能把下界除以二。

这个简化的反例直接适用于[Haghifam 等，2026 年预印本，引理 4.5 及备注 4.6](https://arxiv.org/pdf/2611.03599#page=29)。他们明确要求绝对常数，对偶候选菜单使用 $\eta=1/4$。[算法 3 第 3、7 行](https://arxiv.org/pdf/2611.03599#page=30)和[定理 4.7 的证明](https://arxiv.org/pdf/2611.03599#page=31)只需要上面检验的缩减性质。[Braverman 等定理 3](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5)仍能提供这一步，菜单对数的通用上界改为 $O(p\log(2p))$，取代第 3 行的 $\ln(8^{cp}+1)$。由此每轮选择的误差上界中这一项多出一个 $\log(2p)$ 因子。一般点集的反例无法排除专门利用可达候选集、数据或其他协议的办法。没有由此得到定理 4.7 的反例。

[Montasser，2026 年预印本第 7 页](https://arxiv.org/pdf/2611.37947#page=7)介绍性文字提到较强的维数依赖，但正式引理 1 使用 $(p/\epsilon)^{O(p)}$。这两种引用承担的证明责任不同。[Braverman 等提出的问题](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5)是能否让外包数匹配普通覆盖数的参数。上述固定误差就给出否定答案。按比特计，原稿对小误差的下界与其旧上界在最坏点集上同阶。

### 原稿离散化和球面的细节

- 最大分离网产生的最近中心格有直径至多 $\eta$。取整后只需给小数部分为正的格补点。总变差至多 $K/(2n_0)\le\xi/2$。同格耦合后两个变量同时随机反号，保持角距，并使样本在 $2n_0$ 个互异点上均匀。这一步避免把带权测度当成有限点集。
- 对任意固定外包，严格开邻域与三角不等式足以从闭包返回某条实际被覆盖的法线。跨越所有外包无需再对耦合失败概率取并界。一般 $\xi\le1/64$ 时，连续量转有限量、增加外包余量、再转回连续量得到 $1/2+4\xi$ 的界，因而 $\theta\le41\xi/\sqrt p$。只用避开边界的法线时第一步甚至不需要额外误差。若端点在有限集合上按闭半空间定义，开补半空间可小幅平移实现同一有限迹。
- 分块时 $m=\lfloor\ln p/\ln\ln p\rfloor$，每块点数的自然对数至多 $\frac12m\ln m+O(m)$，总点数为至多 $p^{3/2+o(1)}$。全局误差率按各块等权平均，无漏报是逐块要求。选定一组达标块之后，法线属于这些块各自可覆盖集合的事件独立。并界的 $2^g$ 只贡献 $O(g)$ 位。原稿得到的 $\Omega(p\log\log p)$ 成立，但没有给出多项式点数下的最优阶。
- 在连续情形，单侧包含若只逐法线几乎处处成立，可取法线子集的可数稠密子集后再取开半球之并。双端点按质量分角色，恰为 $1/2$ 的端点至多代表一个方向作上界、一个方向作下界。上界中闭的内外冠保证逐点夹住。$I_p$、$r_a$、$F_p$ 的粗界在 $p=3$ 也有效，代入后 $O(p)$ 与误差预算无关。
- 单侧连续公式正是 [CapCover Filter 定理 IV.10](https://arxiv.org/pdf/2611.20132#page=7)取 $n=1$、$\alpha=\pi/2$、条件误报率 $2\epsilon$ 的情形。该文的 $n$ 数存储的候选点，外包反例的 $|X|$ 数查询支持点。不能直接令两者相等来获得有限化。该定理对任意可测接受区域成立，其证明已经给出状态数界。

## 双预算及非均匀查询的复核

**拒答与错答。** 给定法线夹角 $t$，沿中心分界起算的两个异号扇区各宽 $t$。投影半径平方服从 $\mathrm{Beta}(1,(p-2)/2)$，方位角独立均匀。积分只计入越过拒答带的部分，因而原稿的 $\Psi_p$ 以全部输入为分母。在 $0\le t\le\pi/2$，更紧的粗界是 $\Psi_p(t,b)\ge t/\pi-b/2$。按中心的带符号投影条件化，另一方向相对中心预测异号的概率至多一半。拒答带内被消除的错误至多 $b/2$。此结论在 $t>\pi/2$ 不能照搬。

**重排。** [Baernstein–Taylor 不等式，见 O'Neill 定理 1.1](https://arxiv.org/pdf/1810.06813v1#page=1)允许非降的内积核。正答与反射后的负答分别重排，同一法线集合两次都变成相同北冠。恢复负答方向后两极作答冠的面积和至多一，所以同时可行。法线冠小于半球时，纬球阈值 $-\cot t\cot s$ 对输入极角 $s$ 非减。大冠用南极补冠相减。对给定总作答率，两个同形的凸代价在等分处最小。由此得到逐消息的平均错误下界 $\mathcal E(u,b)$。

**随机性。** 可以先把所有输入独立的种子固定，再按均匀法线取得消息区域的质量 $u$。原稿只保留质量至少 $1/(pM)$ 的区域，保留的联合概率至少 $1-1/p$。拒答和错答都非负，两个预算可以同时乘 $p/(p-1)$。先对区域质量用单调性，再对拒答用 Jensen，有效。放大预算时用 $c\tau\le4\pi a<\pi/4$ 控制正弦，$\delta=0$ 单独取带宽，最后 $(1+2/p)^{p-1}(1+2/(p-1))^{2(p-1)}\le e^6$。读阶数时，若 $0<\delta<a/2$，小角端的指数尾来自整个区间的上界，反方向只需最后半段。$J=p$ 用带宽作下界，$\delta\ge a/2$ 时 $\pi\delta\le\tau\le\pi a$ 已够。每种情况的常数都可统一。

措辞上，逐点无误的确定规则直接给出夹住每条法线的端点。逐法线错误**概率**为零时只直接给出几乎处处包含。例子是在一条法线的分界上把一个点答反。第四节的平均下界通过积分规避了这个问题。随机种子也无需保证某个固定实现在每条法线上同时达标。

**第五节。** 逐坐标舍入的区间长平方和至多 $\rho^2/p$，且确定性上限为 $\sqrt p$。球壳内外半径相差 $3\rho$，故体积给出 $\rho^{-(p-1)}$ 而非多一维的代价。该投影尾界已有非常直接的先例，[Alon 与 Klartag 定理 4.1 证明](https://arxiv.org/pdf/1610.00239#page=11)使用同样的无偏独立舍入和 Hoeffding 论证。

给出一组可核对的常数。取 $c_0=c_1=1/1024$。尾积分中 $C_c=\sqrt\pi/(2\sqrt c)$。若 $\delta\ge a/2$，错率至多 $2(C_2c_1+c_0)a<\delta/4$。其余情形，拒答率至多 $\epsilon/8+(3c_0+2C_{1/2}c_1)a<\epsilon/2$。当 $J=p$，$\rho\sqrt p\le a/(1024K)<h$。当 $J<p$，利用 $(S+h)^2\ge S^2+h^2$ 得错率至多 $2(C_2c_1+c_0)a\exp(-2048J)<\delta/4$。已知 $\mu$ 时两个预算分别用 Markov 不等式可同时达标。未知 $\mu$ 时保证对私有随机舍入取平均，不能把某次固定舍入当成对所有 $\mu$ 的统一保证。查询若依赖已发布的码字，给定输入再分析未条件化的舍入尾界就没有依据。

## 本轮加强版，仍待独立复核

仍用原稿第四节的范围，$p\ge3$、$0<a=\epsilon+\delta\le1/64$，$F=F_p$，$\tau$ 由单个方向的最坏误差给出。另取 $t_*$ 为满足 $\mathcal E(F(t_*),\epsilon)\le\delta$ 的最大极角。下面证明

$$
\boxed{\displaystyle
\frac{1}{e F(\tau)}
\ \le\ \frac1{F(t_*)}
\ \le\ M_*
\ \le\ \frac{16}{F(\tau)}.}
$$

当 $\delta=0$，$t_*=\tau=r_{\epsilon/2}$，所以中间的下界还保留了精确的球冠因子。任意两个预算下，$\log_2 M_*=-\log_2 F(\tau)+O(1)$。这里的上界用公共随机种子，每条法线都达标。下界允许公共或私有随机性且只需均匀平均。确定性逐法线规则也有 $(2+e(p-1)\ln(2p))/F(\tau)$ 个消息的上界，差 $O(\log p)$ 位。该式没有给出恰好最少的整数消息数。

### 球冠覆盖上界可直接用已知结果

[Böröczky–Wintsche 的覆盖界，见 Naszódi 定理 2.2 及再证明](https://arxiv.org/pdf/1404.1691#page=3)已有 $O(p\ln p)$ 的覆盖密度。这里附一个短证明。取极大 $\tau/p$-分离网，网点数至多

$$
1/F(\tau/(2p))\le(2p)^{p-1}/F(\tau).
$$

均匀独立取 $\lceil e(p-1)\ln(2p)/F(\tau)\rceil$ 个中心。半径先取 $(1-1/p)\tau$，每个中心覆盖某网点的概率至少为 $F(\tau)/e$。两个式子都来自正弦凹性。未覆盖网点的期望个数至多 $1/F(\tau)$。选一个不超过期望的实现，把**所有遗漏网点补作中心**，最后把半径放回 $\tau$。这就去掉了原稿第二个上界中额外的 $\ln(1/\tau)$ 依赖。同一办法适用于外包和双端点构造。

### 公共随机性下的层次编码，位数误差为常数

若许可公共随机种子，原稿的逐方向平均预算允许每条消息用不同的拒答带。此时可把 $O(p\ln p)$ 的消息倍数降到 **16**。被选中的中心编号直接包含所在层，不传额外半径。以下把两种损失按同一个比例放大或缩小，避免在两个预算之间交换损失。

记 $k(b)=\sin r_{b/2}$，即 $|\langle w,X\rangle|$ 的 $b$ 分位数。其密度在 $[0,1]$ 上非增，所以 $k$ 凸且 $k(0)=0$。对 $s\ge1$、$sb\le1$、$st\le\pi/2$，有

$$
k(sb)\ge s k(b),\qquad \sin(sx)\le s\sin x \quad(0\le x\le t),
\qquad
\Psi_p(st,sb)\le s\,\Psi_p(t,b).
$$

最后一步只需在原稿的误差积分中换元。取

$$
\lambda=1-\frac1{12p},\quad \alpha=1+\frac2p,\quad
s_j=\lambda\alpha^j,\quad
\theta_0=\tau_p(\lambda\epsilon,\lambda\delta),\quad
\theta_j=\alpha^j\theta_0.
$$

有 $F(\theta_0)\ge e^{-1/3}F(\tau)$。具体地，令 $\beta=1/\lambda$、$c=(1+2(\beta-1))^2$。在两条初始拒答带内，角密度介于 $1/(2I_p)$ 与 $1/I_p$ 之间，故 $k(\epsilon)\le\sqrt c\,k(\lambda\epsilon)$。由 $c\theta_0<\pi/4$ 及 $x\cot x\ge1/2$ 得 $\sin(cx)\ge\sqrt c\sin x$，$0\le x\le\theta_0$。从而 $\Psi_p(c\theta_0,\epsilon)\ge c\lambda\delta\ge\delta$。当 $\delta>0$，严格单调的正值段给出 $\tau\le c\theta_0$。当 $\delta=0$，直接由两带宽比较得到同一结论。正弦凹性及 $(p-1)\ln c\le4(p-1)/(12p-1)\le1/3$ 给出所需面积界。

设 $L$ 是首个 $s_L a\ge1/4$ 的下标。因 $\alpha^p\le e^2$、$a\le1/64$，有 $L\ge p+1$。在每层 $0\le j<L$，使用独立公共随机性抽

$$
n_j=\left\lceil\frac{\ln 32}{F(\theta_j)}\right\rceil
$$

个均匀中心。若存在角距不超过 $\theta_j$ 的中心，就用第一层命中里的最小编号，解码采用该中心及拒答率 $s_j\epsilon$。因为 $\theta_j\le\pi s_j a<\pi/4$，由上面的缩放式，命中的任意中心错率至多 $s_j\delta$。这些条件概率只关于随后独立的查询。若所有层都未命中，发一个保底编号。$\epsilon\ge a/2$ 时一律拒答，否则恒答正。两种损失分别至多为 $8s_L\epsilon,8s_L\delta$，因为较大的预算乘 $8s_L$ 已达一。

对每条固定法线，某层失败的概率至多 $1/32$。设首个命中层为 $D$，全部失败则 $D=L$。实际损失相对原预算的公共上界系数为 $s_D+7s_L{\bf1}_{\{D=L\}}$，即使某预算为零也适用。利用 $\Pr(D\ge j)\le32^{-j}$ 和 $\alpha/32\le1/16$，其均值至多为

$$
\lambda+\frac{2\lambda}{p}\frac{1/32}{1-\alpha/32}
+7\lambda(\alpha/32)^L
\le\lambda+\frac1{15p}+\frac7{16^{p+1}}<1.
$$

这同时保证两个预算。最后 $x\cot x\ge1/2$ 给出相邻两层的球冠面积比至少 $\alpha^{p/2}\ge\sqrt3$，其中最后一步由二项式定理。总消息数满足

$$
1+\sum_{j<L}n_j
\le 1+\frac{e^{1/3}(1+\ln32)}{(1-1/\sqrt3)F(\tau)}
\le\frac{16}{F(\tau)}.
$$

因此允许公共随机性时，$-\log_2 F(\tau)$ 两侧只差绝对常数位。按上、下界各自向上取整，差至多六位。若仅考核法线和输入同时独立均匀的平均损失，可固定一套中心使公共上界系数的法线平均值不超过一，得到同样大小的确定性码本。此固定法不能保证逐法线达标。对逐法线保证，共享中心的随机种子按原稿约定免费，单独给编码器私有随机性时还未获得这个常数差距。这里没有给出低计算成本的实现。

### 平均冠误差的局部联合凸性

引入两个北冠 $A_t,A_w$，面积 $u=F(t)$，$y=F(w)=(1-b)/2$，$b$ 是拒答质量。令 $V,X$ 为独立均匀球面点。定义

$$
H(u,y)=\Pr(V\in A_t,\ X\in A_w,\ \langle V,X\rangle<0),
\qquad
f(q,b)=2qH(1/q,(1-b)/2)=\mathcal E(1/q,b).
$$

这里 $q=1/u$，选倒数是因为按消息质量加权后，它的均值恰是正质量消息数。先证明 $q\ge1/F(\pi/4)$、$0\le b\le1$ 上 $f$ 联合凸。

令 $m=p-2$，$r=\pi/2-w$。只需在 $0\le r<t\le\pi/4$ 计算，其余 $t\le r$ 给出零错误。设

$$
z=\cot t\cot w,\qquad
h(z)=\frac1{I_{p-1}}\int_z^1(1-s^2)^{(m-2)/2}\,ds,\qquad
Q=\frac{(1-z^2)^{m/2}}{m I_{p-1}}.
$$

在 $z\ge1$ 时把二者取零。两个输入均固定在冠边缘时，余下两个独立纬球方向内积的尾概率给出 $H_{uy}=h(z)$。只固定法线一侧，得 $2H_u=\Psi_p(t,b)$。求导并用 $I_p I_{p-1}=2\pi/m$ （Beta 积分），有

$$
H_{uu}=Q\,\frac{F'(w)}{F'(t)},\qquad
H_{yy}=Q\,\frac{F'(t)}{F'(w)}.
$$

第二式由对称性得到，因 $w\le\pi/2$ 同样适用。将 $y$ 暂作第二自变量，$qH(1/q,y)$ 的 Hessian 为

$$
\begin{pmatrix}
u^3 H_{uu}&-uD\\
-uD&H_{yy}/u
\end{pmatrix},\qquad
D=h(z)-H_y/u.
$$

其中 $H_y/u$ 是冠内对 $h(\cot s\cot w)$ 的角平均，故 $D\ge0$。只需证 $D\le Q$。固定 $w$ 对 $t$ 求导，记 $h_t=d h(z(t))/dt$。由 $Q_t=z h_t$ 及 $H_{yu}=h$ 得

$$
\frac{d}{dt}\{F(t)(Q-D)\}=F'(t)Q-F(t)(1-z)h_t,\qquad
\frac{(1-z)h_t}{Q}=\frac{m z}{(1+z)\sin t\cos t}.
$$

对任一 $0<t<\pi/2$，积分 $F''(s)=m\cot s\,F'(s)$ 可得 $F'(t)/F(t)\ge m\cot t$。若 $t\le\pi/4$ 则 $\cos^2 t\ge1/2\ge z/(1+z)$，所以前式非负。起点 $t=r$ 的乘积为零，$r=0$ 用右极限。因而 $D\le Q$，Hessian 半正定。零错误区与正错误区交界处 $H,H_u,H_y$ 都趋于零，沿任一直线的导数连续拼接，联合凸性成立。换成仿射的 $y=(1-b)/2$ 并乘二不改变此结论。

**不能直接全局使用 Jensen。** $p=4,t=\pi/2,w=\pi/8$ 时 $h=1/2$。半球先验下 $H_y/u=w/\pi=1/8$，由两个方向异号比例得到。此时 $D=3/8>Q=1/4$，行列式为负。这说明必须处理允许偶尔使用的高质量消息。

### 小预算处的切平面能支持全部区域

先取 $\delta>0$。对冠内随机极角 $T$，原稿的 $\mathbb E T\ge pt/(p+2)$ 及上文的 $\Psi_p(t,b)\ge t/\pi-b/2$ 给出

$$
\mathcal E(F(\pi/4),b)\ge 3/20-b/2.
$$

所以 $t_*<\pi/4$，且 $t_*\le(1+2/p)\pi(\delta+\epsilon/2)\le 5\pi/192$。冠平均在正错误段严格递增，故 $f(q_*,\epsilon)=\delta$，其中 $u_*=F(t_*)$，$q_*=1/u_*$。记 $B=H_y(u_*,(1-\epsilon)/2)/u_*$，有 $0<B\le1/2$。切平面为

$$
L(q,b)=\delta+f_q(q_*,\epsilon)(q-q_*)-B(b-\epsilon),
\quad
f_q(q_*,\epsilon)=u_*[\delta-\Psi_p(t_*,\epsilon)]<0.
$$

当 $\epsilon=0$ 取单侧导数。局部联合凸性已给出 $q\ge1/F(\pi/4)$ 处的支持。对其余较大区域，单调性给出 $f(q,b)\ge\max(0,3/20-b/2)\ge B(3/10-b)$。由于 $L(0,b)=\Psi_p(t_*,\epsilon)+B(\epsilon-b)$，只需证

$$
\Psi_p(t_*,\epsilon)/B+\epsilon\le3/10.
$$

下面令 $t=t_*,\,r=r_{\epsilon/2},\,w=\pi/2-r$，以 $s\in(0,t)$ 作积分变量。写 $h_s^*=h(\cot s\cot w)$、$Q_s^*=Q(\cot s\cot w)$。两者在 $s\le r$ 为零，均随 $s$ 不减。取纬球坐标 $Y$，其密度为 $(1-y^2)^{(m-2)/2}/I_{p-1}$。对 $0\le z<1$，

$$
\ell=\mathbb E[Y\mid Y\ge z]=Q/h,\qquad
\mathbb E[Y^2\mid Y\ge z]=\frac{1+m z\ell}{m+1}.
$$

第二式由对 $y(1-y^2)^{m/2}$ 求导后积分得到。于是 $\ell^2\le1/(m+1)+z\ell$，故 $\ell\le z+1/\sqrt{p-1}$。代入 $z=\cot s\tan r\le\tan r/s$，可得

$$
h_s^*\ge\frac{s Q_s^*}{\tan r+t/\sqrt{p-1}}.
$$

$F'(s)$ 和 $h_s^*$ 同向单调，所以按 $F'$ 加权的平均至少为均匀平均。再将同一事实用于 $s$ 和 $Q_s^*$，有

$$
B=\frac1{F(t)}\int_0^t F'(s)h_s^*\,ds
\ \ge\ \frac1t\int_0^t h_s^*\,ds
\ \ge\ \frac{\int_0^t Q_s^*\,ds}{2(\tan r+t/\sqrt{p-1})}.
$$

另一方面 $\Psi_p(t,\epsilon)=2F'(w)\int_0^t Q_s^*\,ds$。$F'(w)r\le\epsilon/2$ 来自 $[w,\pi/2]$ 上密度递增。由 $I_p\ge I_{p+1}$ 及 $I_p I_{p+1}=2\pi/(p-1)$，还有 $F'(w)\le\sqrt{(p-1)/(2\pi)}$。用 $\tan r\le2r$，得

$$
\Psi_p(t,\epsilon)/B+\epsilon
\le5\epsilon+\frac{4t}{\sqrt{2\pi}}
\le\frac5{64}+\frac{5\pi}{48\sqrt{2\pi}}<3/10.
$$

切平面在全部区域下方。现在先固定随机种子，再按消息质量取平均，最后对种子平均。$q$ 的均值至多为 $M$，拒答均值至多为 $\epsilon$，故

$$
\delta\ge\mathbb E f(q,b)\ge\mathbb E L(q,b)
\ge\delta+ f_q(q_*,\epsilon)(M-q_*).
$$

因斜率为负，得到 $M\ge q_*$。若 $\delta=0$，对任意趋向零的正错率预算取右极限即得 $t_*\downarrow r_{\epsilon/2}$。上述证明在 $a=1/64$ 的边缘仍可取此极限，因为对 $t_*$ 所用的界只需 $\delta+\epsilon/2\le1/64$ 及 $\epsilon\le1/64$。

最后，$F'/F\ge m\cot t$ 意味着 $\log F$ 凹。$F(T)/u_*$ 在 $[0,1]$ 上均匀，因而 $F(\mathbb E T)\ge\exp(\mathbb E\ln F(T))=u_*/e$。又 $\Psi_p(\mathbb E T,\epsilon)\le\delta$ 来自 $\Psi_p$ 对极角的凸性。所以 $\tau\ge\mathbb E T$，即 $1/F(t_*)\ge1/(eF(\tau))$。证毕。

只想得到常数因子的下界时可以省去切平面这一步。把每条消息的 $q$ 换成 $\max(q,1/F(\pi/4))$，平均增量至多 $1/F(\pi/4)$。这只会减小 $f$，现在可直接用局部联合凸性和 Jensen，得到 $M\ge1/(eF(\tau))-1/F(\pi/4)$。由于 $F(\tau)\le\tau^{p-1}$ 且 $F(\pi/4)\ge(1/8)^{p-1}$，在 $\tau\le\pi/64$ 时右端至少为 $(1/e-(\pi/8)^2)/F(\tau)$。

## 复验和原创性边界

[独立核验脚本](verify-bracket-review.py)的 SHA-256 前 12 位为 `2497d32f9615`，根项目 `uv.lock` 为 `fbc425c3b208`。仅使用合成参数，Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1。可在仓库根目录运行。

```sh
export UV_CACHE_DIR=/tmp/uv-bracket-review OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 2097152
taskset -c 17 uv run --locked --offline python agents/collaborative-memory/collective/verify-bracket-review.py
```

- $p=3,4,5,8,13,32,64$ 共 294 组双积分表示对照，最大绝对差 $8.882\times10^{-16}$。在 $Q>10^{-14}$ 的 199 组中，最大的 $D/Q$ 为 0.9899550。另核算四维的大冠反例。
- 60 个切点、2,940 次切平面比较，浮点最大正超出量 $2.711\times10^{-20}$。另对 $3\le p\le8$ 的指定单位向量枚举 504 种舍入结果，共 2,016 次投影尾概率检查。浮点测试只能查错，普遍性依靠上面的证明。
- $p=3,4,7,16,32,48$，$a=1/64,10^{-3},10^{-4}$，$\delta/a=0,10^{-4},0.12,0.5,0.99,1$。108 套分层编码共 5,658 层，按 $(1-F(\theta_j))^{n_j}$ 计算各层失败率，并对每一层直接积分验算错误上界。所需消息数乘 $F(\tau)$ 的最大值约 5.729074，公共损失系数均值最大约 0.9996074。没有显式生成大规模码本。
- [Ahlswede、Yang 与 Zhang，1997 年，第 48 页](https://www.math.uni-bielefeld.de/ahlswede/homepage/public/121.pdf#page=1)早已研究压缩数据的相似性识别、两种错误概率及指数。[Ingber 与 Weissman，第 3 页](https://arxiv.org/pdf/1312.2063#page=3)说明了两类错误与零漏报的关系。[Ingber 等](https://arxiv.org/pdf/1307.6609#page=20)还用过球冠等周反推。这里同时控制的是不作答和作答错误，符号两侧的错误合并计数。不能把“压缩后控制两种风险”作为新颖性主张。
- [Pagh 与 Sivertsen，第 3 页](https://arxiv.org/pdf/1909.10766#page=3)对两个内积阈值之外的所有输入要求正确。这与第五节容许小概率错误和分界附近质量条件有交集。均匀舍入、球冠体积、零错误拒答和单侧下界各有先例。按半空间容器、括号熵、相似性识别、拒答、单向内积通信、球冠覆盖和球面重排检索，尚未找到同时给出原稿全部双预算插值或本轮支持平面界的原文。这只说明当前检索未命中。
- 若用作独立理论结果，建议以一般半空间的维数障碍、下游弱条件和允许随机化的双预算公式为核心。直接用 CapCover 的单点式、普通网和括号补集就能恢复若干端点情形。同行最可能追问的是非零极小错率为何改变所需位数、已知查询目录是否还会受影响。若定位为推荐论文，还需证明具体任务接近该方向分布或其边界条件，并比较把同一预算直接花在预测上的收益。一个指定目录甚至可能只有一个查询，直接存其答案即可。这些结论独立于评分向量如何学习，也没有估计用户偏好或推荐损失。
