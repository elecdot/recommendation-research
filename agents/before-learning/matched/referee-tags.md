# 在一个位置记录随机标签，能看出多少选择差异？

2026-12-25 · 委托内数学审阅与新增推导 · 基线 14d7a7a · [选择模型](onset.tex) · [标记原问题](../referee-impact.md) · [单表极值](marginal.tex)

我核对了负责人提出的固定标签数两条界和取消精确匹配前提的论证。两条界均成立。下文给出独立证明，加入标签数可随目录增长的界、指定差异幅度的界和同时达到三项保证的设计。新增部分尚需他人独立复核。只用了数学模型，没有接触个人记录。

## 审稿判断

值得主打的区别在于对很小的偏差要求相对精度，和只须发现有实际幅度的偏差。设报告种类数 $m$ 固定，目录有 $n$ 件。若标签有约 $\log n$ 种可能值，最坏情况下，最好的标签设计对末位身份差异的**相对**分辨率为 $1/\log n$ 量级。若身份分布相差一个固定常数，则可把分辨率提高到 $1/\sqrt{\log n}$ 量级，两者都无法再提高一个渐近量级。此时标签分布两两相距一个常数也办不到常数分辨率，许多候选的混合可以抵消。要得到不随 $n$ 衰减的保证，需要且只需标签值的数目至少是 $n$ 的某个固定正次幂。

这些结论比较的是**在所有反应表上分别取最大值的两个总变差**。使记录差和身份差最大的表可以不同。没有给出从自然抽到的少量反应表辨别差异的样本数，也没有给编码复杂度、拟合误差或实施福利的保证。标签与整串报告一起保留。仅保留标签或要求策略自己使用标签是别的问题。

### 量与结论

用 [onset.tex](onset.tex) 的固定表、无放回、自适应模型，令 $T=m\ge2$，$n\ge m+1$，固定一个位置 $s\in[m]$。两臂共用核 $K_i\in\Delta^r$，标签有 $r+1$ 个取值，$r\ge1$。给定查询路径，独立抽取 $U\sim K_{I_s}$，不反馈给策略。写 $W$ 为报告串，TV 为半倍的 $\ell_1$ 距离。记

$$
\eta=\max_x {\rm TV}_x((W,U)_+,(W,U)_-),\qquad
R=\max_x {\rm TV}_x((I_m)_+,(I_m)_-),\qquad
L=\max_{h\ {\rm 互异}}\sum_{i\ {\rm 有序}} |D_h(i)|.
$$

$D_h$ 是强制输入长 $m-1$ 的报告前缀 $h$ 后，两臂选择有序 $m$ 元组的概率差。互异指 $h$ 中各报告不同。$L$ 对有序元组求和，在交替情形下和 [onset.tex](onset.tex) 中每个集合只算一次的范数相差 $m!$。允许无条件比较任意两策略，也可将所有下确界限于逐表精确匹配 $W$ 的策略。两种版本的下列量级相同。

设 $B(r,t)=\binom{r+t}{t}$，$d=\min\{t\ge1:B(r,t)\ge n\}$，$k=\min(d,r)$，$\delta=\sqrt{k}/d$，$\asymp_m$ 的常数仅依赖 $m$。则

$$
\begin{aligned}
\sup_K\inf_{R>0}\frac{\eta}{R}&\asymp_m\frac1d,\\
\sup_K\inf_{R\ge\rho}\frac{\eta}{R}&\asymp_{m,\rho}\delta,\\
\sup_K\inf_{L>0}\frac{\eta}{L}&\asymp_m
\begin{cases}
n^{-1}, &(m,r)=(2,1),\\
(n^{m-1}\log n)^{-1/2}, &(m,r)=(2,2),(3,1),\\
n^{-(m-1)/2}, &r(m-1)>2 .
\end{cases}
\end{aligned}
$$

第二式取任意固定 $0<\rho\le R_*$，其中 $b_*=\min(m,n-m)$，$R_*=2b_*/[2+(m-1)b_*]$ 是逐表精确匹配时的最大幅度。对于不加精确匹配要求的版本，任意 $\rho_0>0$ 和 $\rho_0\le\rho\le1$ 还有

$$
\sup_K\inf_{R\ge\rho}\frac{\eta}{R}
\asymp_{m,\rho_0}\delta+(\rho-R_*)_+ .
$$

第三式即负责人提出的多尺度和的分段形式。**同一核**实现全部保证，且有更细的

$$
\eta\ \gtrsim_m\ R\max\left\{\frac1d,\frac{\delta}{\log(2/R)}\right\}\qquad (R>0).
$$

这里没有证明中间幅度 $\rho\to0$ 的最优插值。第三式的反向例子可以取 $L=2$。第一式的反向例子一般不能保证 $R$ 恒为正的常数量级。

固定 $r$ 时 $d\asymp_r n^{1/r}$。$r\asymp\log n$ 时 $d\asymp\log n$，直接比较二项式系数即可。$d$ 有界等价于 $r\ge n^c$ 对某个固定 $c>0$ 最终成立。若 $r+1\ge n$ 并标记末位，直接记录身份给 $\eta\ge R$。$n=m$ 时精确匹配下所有分母都为零，故排除这个退化情况。

## 从报告事件取出多线性检验

对实张量 $D$ 记 $\|D\|_\square=\sup_{\|f_a\|_\infty\le1}|D(f_1,\ldots,f_m)|$，右侧为多线性缩并，允许各位置取不同符号。令 $M_z=\operatorname{diag}(K_i\cdot z)$，$\|z\|_\infty\le1$。记 $D M_z^{(a)}$ 表示在第 $a$ 个输入乘上 $M_z$，并写

$$
T_{ab,z}(D)=D(M_z^{(a)}-M_z^{(b)}).
$$

对任一互异前缀 $h$，设 $D=D_h$。有

$$
\sup_{a,b,z}\|T_{ab,z}(D)\|_\square\lesssim_m\eta,\qquad
R\lesssim_m\eta+\max_{h\ {\rm 互异}}\|D_h\|_\square. \tag{1}
$$

**验证第一式。** 令 $\tau=(j,m)$。将 $m-1$ 个互不相交的集合分别染为 $h_1,\ldots,h_{m-1}$，其余染缺色。看单词 $(h,h_j)$。位置 $j,m$ 使用同一集合。用标签检验 $z$，所得差的绝对值至多 $2\eta$。因此在这类输入上，交换这两个位置后仍对称的张量

$$
A_z=D M_z^{(s)}+D^\tau M_z^{(\tau s)}
$$

缩并值至多 $4\eta$。将重复集合取作 $E\cup F,E,F$，其中 $E,F$ 彼此及与其他集合均不交。第一项减后两项后恰得 $2A_z(\ldots,1_E,\ldots,1_F)$。这就控制了互不相交的全部矩形。再将每件独立均匀扔进 $m$ 个桶，各集合与自己的桶取交，期望为原矩形值乘 $m^{-m}$，因为张量在重复身份上为零。展开每个符号为两指示量之差得 $\|A_z\|_\square\le6(2m)^m\eta$。

取 $z=\mathbf1$ 可知每个 $D+D^\tau$ 都小。取 $s<m$ 时的 $j=s$ 或 $s=m$ 时的 $j=1$，以 $A_z-A_{\mathbf1}M_z^{(\tau s)}$ 消去第二项，得到 (1) 所需的一个位置对。任意置换是 $O(m)$ 个这类末位换位的积，换位误差逐项相加，得 $\|D^\pi-\operatorname{sgn}(\pi)D\|_\square\lesssim_m\eta$。这一步将结论转移到任意位置对。整个论证不要求原报告精确匹配。

**验证第二式。** 对固定表与末位集合 $S$ 按前缀分解。互异前缀的贡献由对应张量范数控制。其余前缀 $h$ 至少缺两色 $b,c$。先把原 $b$ 全改为 $c$，再将每件独立地以 $1/m$ 概率标记。标记且在 $S$ 内的染 $b$，标记且在外的染 $c$。新表上单词 $(h,b)$ 的差取期望，正好是原表上事件“前缀 $h$ 且 $I_m\in S$”的差乘 $(1-1/m)^{m-1}/m$。无放回保证所有标记独立。故每个此类贡献至多 $em\eta$，与[原随机改色法](robust-note.md)相同。负责人只改 $S$ 内物品、对概率多项式在零处取导数的办法也成立。

**反向构造需要的事实。** 只动一个互异前缀 $h$，取任意非零交替、零边界张量 $D$ 作为该行差。所有量可先按未缩放的差计算。以 $2/\sum_i|D(i)|$ 缩放后，正负部各是一套有序列表概率。两者末项求和相同，故共用前 $m-1$ 件的抽法，只在收到 $h$ 后分用各自的条件末项，其他前缀共用一个末项规则。这是可执行的，且由[末步引理](onset.tex)逐表精确匹配报告。此时

$$
R\gtrsim_m\|D\|_\square,\qquad
\eta\lesssim_m\sup_{a,b,z}\|T_{ab,z}(D)\|_\square. \tag{2}
$$

第一式取任意输入 $f_j\in[-1,1]^n$。独立给物品 $i$ 以概率 $(1+f_j(i))/(2(m-1))$ 染 $h_j$，余量染缺色。用 $(1+f_m)/2$ 为末位得分，期望差为 $D(f_1,\ldots,f_m)/[2^m(m-1)^{m-1}]$。有常数输入的项因交替和零边界全为零。

第二式对每个固定表先看末位重复 $h_j$。交换两位置后取平均，$s$ 不在这两处时差为零，否则得到一个 $T$ 的缩并值的一半。处理缺色要注意，**标记末位时各末位报告的标签差之和未必为零**。此时将末位输入改作 $\mathbf1$，用零边界减去第一个位置的 $M_z$，总和就成为 $T_{m1,z}$ 的缩并。$s<m$ 时总和直接为零。总和扣去重复各色便控制缺色。对标签取对偶上确界，对有限个单词求和，得到 (2)。

## 末位身份的相对界

### 达到保证的格点

任取 $n$ 个互异单形格点，分母同为 $b\lesssim d$。取 $b=d$ 已足够，后面的联合设计用 $b=32d$。给定 $h$ 互异，将 $D_h$ 的第一、二个输入分别乘上对角相位 $e^{itM_z},e^{-itM_z}$，其余输入不变。缩并函数 $F_z(t)$ 的导数为 $i$ 倍的 $T_{12,z}(D_h)$ 作用于带相位输入。拆实部、虚部只付出常数四。由 (1) 得 $|F_z'(t)|\lesssim_m\eta$。

令 $z$ 各坐标独立均匀于 $[-1,1]$，在 $t=\pi b$ 取期望。任意两不同物品的 $b(K_i-K_j)$ 是非零整数向量，故相位差的指数均值为零。重复物品的系数已为零。于是 $\mathbb E_z F_z(\pi b)=0$，从 $0$ 积分即得 $\|D_h\|_\square\lesssim_m b\eta$。这直接给 $R\lesssim_m d\eta$，无需与维数有关的傅里叶乘子常数。

### 任意核的反例

当 $d$ 被只依赖 $m$ 的常数所界时，任取 $m+1$ 件做[单形边界](marginal.tex)，有 $R=2/(m+1)$、$\eta\le1$。以下设 $d$ 充分大。取整数 $p\asymp_m d$ 使

$$
N=B(r,2p-2)\le n/(4m^3).
$$

例如取 $p=\lfloor d/(16m^3)\rfloor$，因 $B(r,d-1)<n$ 且 $B(r,t)/B(r,d-1)\le(t+1)/d$ 对 $0\le t\le d-1$ 成立。令 $V_j$ 是 $K_i$ 前 $r$ 个坐标上总次数至多 $j$ 的多项式求值向量空间，$V_{-1}=0$，$P_j$ 为 $V_j\ominus V_{j-1}$ 的正交投影。取

$$
A=\sum_{j=0}^{p-1}(1-j/p)P_j .
$$

这是自伴收缩，$A\mathbf1=\mathbf1$。每个 $M_z$ 自伴且 $M_z V_j\subseteq V_{j+1}$，故按这些正交层和最后的 $V_{p-1}^\perp$ 分块时只有三条非零块对角线。相邻层的 $A$ 权重相差 $1/p$。每条偏对角线的各块有互正交的源和像，范数至多一。因此

$$
\|A M_z-M_z A\|_{2\to2}\le2/p. \tag{3}
$$

下面的有界向量同时保证零边界和交替化后仍有大缩并。逐个取 $\sigma_j$ 为

$$
[-1,1]^n\cap
\left(V_{2p-2}+\sum_{\ell<j}\operatorname{diag}(\sigma_\ell)V_{2p-2}\right)^\perp
$$

的一个顶点。至多 $mN$ 个分量绝对值小于一，否则可在这些分量上沿满足全部线性约束的非零方向双向移动。每个 $v=\sigma_j$ 或 $v=\sigma_j\sigma_\ell$（$\ell\ne j$，逐点积）满足

$$
Av=0,\qquad A\operatorname{diag}(v)A=0,
$$

因为 $A$ 的像在 $V_{p-1}$ 中，两像向量的逐点积在 $V_{2p-2}$ 中。

设

$$
H(f_1,\ldots,f_m)=
\langle\sigma_1 f_1,\,
A\operatorname{diag}(\sigma_2 f_2)A\cdots
\operatorname{diag}(\sigma_{m-1}f_{m-1})A(\sigma_m f_m)\rangle .
$$

$m=2$ 时两端之间只有一个 $A$。令 $D$ 为 $H$ 对所有输入排列按奇偶取符号的和。任一输入为 $\mathbf1$ 时各项皆零，故 $D$ 是循环。代入 $f_j=\sigma_j$ 后所有非恒等排列因上述乘积正交性消失。恒等排列只含 $\sigma_j^2$。若全换成 $\mathbf1$ 则值为 $n$。从左至右逐一换回，每次右边未换部分给出 $\mathbf1$，左边范数至多 $\sqrt n$，故每次变化至多 $\sqrt{nmN}$。于是 $\|D\|_\square\ge n-m\sqrt{nmN}\ge n/2$。

为估计 $T_{ab,z}$，在每个排列中将 $M_z$ 从一个输入移向另一个。它与每个对角因子交换。跨越每个 $A$ 用 (3)，两个端点的范数至多 $\sqrt n$，中间各因子为收缩。总误差至多 $2m!(m-1)n/p$。用 (2) 即得 $\eta/R\lesssim_m1/d$。这个论证允许某些 $K_i$ 完全相同，也允许各层的实际维数小于标称维数。

## 固定幅度下的分辨率

### 有间距的核

若所有不同 $i,j$ 满足 $\|K_i-K_j\|_2\ge c\delta$，上述相位法给出更强的绝对保证。取 $t_0=C/\delta$，$C$ 充分大。对每对物品有

$$
\left|\mathbb E_z e^{it_0 (K_i-K_j)\cdot z}\right|
\le (1+t_0^2\|K_i-K_j\|_2^2/8)^{-1/2}\le1/2 .
$$

第一步把各坐标的 $\sin u/u$ 相乘，用 $(\sin u/u)^2\le(1+u^2/8)^{-1}$。在 $|u|\le2$ 可截泰勒展开至四次，在外用 $1/|u|$。使用 $\ell$ 个独立相位之和，相当于 $z$ 取它们的平均、时长为 $\ell t_0$，导数界仍适用。每行有序 $\ell_1$ 范数至多二，故 (1) 给

$$
R\lesssim_m\ell\eta/\delta+2^{-\ell}.
$$

取 $\ell\asymp_m\log(2/R)$ 使尾项至多 $R/2$，得到开头所述保证。

### 任意核中都有一批混合后难以区分的物品

设 $n\ge2m$。下面证明对任意 $K$ 都有集合 $S$，$|S|\ge2m$，满足

$$
\sup_{\|z\|_\infty\le1}
\frac1{|S|}\sum_{i\in S}|(K_i-\overline K_S)\cdot z|
\lesssim_m\delta . \tag{4}
$$

这里先选共同的 $z$ 再取绝对值求平均。若允许每个 $i$ 各选一个 $z$，左端变为平均 $\ell_1$ 距离，结论一般不成立。例如取 $b=\lceil 32\log n\rceil$，用 $2b$ 个标签组成 $b$ 对，每件在每对的一个标签上放 $1/b$ 质量，独立均匀选左右。任两件左右决定相异少于 $b/4$ 次的概率至多 $e^{-b/8}$，并合所有物品对后可保证两两 TV 至少 $1/4$。三角不等式迫使每个至少两件的子集平均 $\ell_1$ 离差为常数量级，此时 $\delta$ 却趋于零。

$d$ 有界时用平凡界。否则令 $C_m=128m^2$，$q=\lfloor(d-1)/C_m\rfloor$，设 $d\ge2C_m$。按前 $r$ 个坐标的 $\lfloor qK_i\rfloor$ 分桶，至多有 $B(r,q)$ 桶。取最大桶，大小 $N_0$ 满足

$$
N_0\ge n/B(r,q)>B(r,d-1)/B(r,q)
\ge\max\{d/(q+1),(1+r/(d-1))^{d-1-q}\}.
$$

于是 $N_0\ge(2m)^2$ 且 $\log N_0\gtrsim d\log(1+r/d)$。桶内每行前 $r$ 项减去共同量化下端点后得向量 $v_i$，各项在 $[0,1/q)$ 内。取 $c=\min(1,r/q)$，令 $p_i=(v_i/c,1-\|v_i\|_1/c)$，是概率向量，且 $K_i-K_j=c(p_i-p_j)$。相对于 $\nu=(1/(2r),\ldots,1/(2r),1/2)$，有

$$
{\rm KL}(p_i\|\nu)\le H_0=\log(2\max(1,r/q)).
$$

取桶内均匀索引。假设每个大小至少 $2m$ 的子集 $A$，用 $p_i$ 替换 (4) 中的 $K_i$ 后，左端都大于 $u$。递归地按某个见证 $z$ 的 $(p_i-\overline p_A)\cdot z$ 正负分成两个非空子集，直至大小小于 $2m$。在一个节点内以 $w_B=|B|/|A|$ 表示子集比例。按正负分开保证 $\sum_Bw_B\|\overline p_B-\overline p_A\|_1>u$。由相对熵分解、Pinsker 不等式和平方凸性，

$$
\sum_B w_B {\rm KL}(\overline p_B\|\nu)-{\rm KL}(\overline p_A\|\nu)
=\sum_Bw_B{\rm KL}(\overline p_B\|\overline p_A)>u^2/2 .
$$

沿随机路径求期望，叶子相对熵至多 $H_0$，故期望深度至多 $2H_0/u^2$。每层二分平均最多减少 $\log 2$ 的对数大小，期望深度至少 $\log(N_0/(2m))/\log 2$。取 $u$ 为足够大的常数乘 $\sqrt{H_0/\log N_0}$ 就矛盾。回到 $K$，右端多乘 $c$。若 $d\le r$，所得界为 $O_m(1/\sqrt d)$，若 $d\ge r$，为 $O_m(\sqrt r/d)$。这证明 (4)。

将 $S$ 均分成大小差至多一的 $2m$ 组。用 [marginal.tex 的极值构造](marginal.tex) 在这 $2m$ 个“物品”上实现 $R_*=2m/[2+m(m-1)]$。每组预抽一个独立均匀代表，查询该组时只查这件。给定代表身份即得到固定的组报告表，故原报告仍逐表匹配。把极值表扩展为每组同色，按组投影即知 $R\ge R_*$，由原定理也有反向界。

若把标签核统一换成 $\overline K_S$ 则两臂完全打平。对任意报告串 $w$ 与标签检验 $z$，每臂换核引起的差至多

$$
\sum_G |G|^{-1}\sum_{i\in G}|(K_i-\overline K_S)\cdot z|\lesssim_m\delta .
$$

因为查询路径上该位置选到组 $G$ 的代表 $i$，概率至多其被预抽的概率 $1/|G|$。各组大小至少 $|S|/(4m)$。按 $m^m$ 个单词分别取标签对偶检验并相加，得 $\eta\lesssim_m\delta$。$m+1\le n<2m$ 时直接用 [marginal.tex](marginal.tex) 的 $n$ 件极值构造，常数吸收有限的 $n$。这给出固定幅度的反向界，且允许与共同策略混合而等比例缩小两种差。

### 超出精确匹配的最大幅度需要付出多少

设 $E=\max_x{\rm TV}_x(W_+,W_-)\le\eta$。事实上任意两策略满足

$$
R\le R_*+C_m E. \tag{5}
$$

取使 $R$ 达到的表 $x$ 和末位事件 $I_m\in S$。按 $(x_i,1_{\{i\in S\}})$ 将物品压到 $N'\le\min(2m,n)$ 类。类只用来汇总有符号质量。对于互异前缀 $h$，把 $D_h$ 在每一维按类求和得到 $B_h$。总有序质量至多二。由 (1) 证明中只看原报告的换位估计，$B_h$ 和其交替化 $A_h=(1/m!)\sum_\pi\operatorname{sgn}(\pi) B_h^\pi$ 的有序 $\ell_1$ 距离至多 $C_m E$。确实，每个类元组是原矩形，即使类有重复也适用，且类元组个数至多 $(2m)^m$。

再把末项求和记为 $\partial$。对互不相交的 $m-1$ 个集合，依次染成 $h$，余下全染缺色，$\partial D_h$ 在这些集合上的矩形和就是前缀 $h$ 的概率差。它至多为 $E$ 的绝对值界。独立分桶照前推广到任意矩形，故 $\|\partial B_h\|_1\lesssim_m E$，进而 $G=\partial A_h$ 满足 $\|G\|_1\lesssim_m E$。选定一个类 $v$，令

$$
H(i_1,\ldots,i_m)
=\sum_{j=1}^m(-1)^{m-j}1_{\{i_j=v\}}
G(i_1,\ldots,\widehat i_j,\ldots,i_m).
$$

这是交替张量，$\partial H=G$，因为 $\partial G=0$。其有序质量至多 $m\|G\|_1$。故 $C_h=A_h-H$ 是循环，和 $B_h$ 的有序距离至多 $C_m E$。若类数太少，循环自然为零。

重复前缀由 (1) 的改色证明贡献至多 $C_m E$。其余贡献用 $C_h$ 代替 $B_h$ 只损失 $C_m E$。对这些循环照 [onset.tex 的行列式恒等式](onset.tex) 求和，得单个循环 $\sum_h\epsilon_h C_h$。它每集合计一次的质量至多 $2+C_m E$，因为互异前缀恰有 $m!$ 个。将类任选代表嵌回原物品，循环在其余物品上取零。按比例缩至质量二后，[单表极值](marginal.tex)约束这个得分差至多为 $R_*$，从而推出 (5)。

若 $\rho>R_*$，将上节的极值策略对以权重 $\lambda=(\rho-R_*)/(1-R_*)$ 混入一对确定策略，使末位分别固定落在同一极值事件 $S$ 内、外。每臂都可预定合法的 $m$ 件次序。该表该事件的差恰为 $\rho$，由凸性 $R=\rho$ 且 $\eta\lesssim_m\delta+\lambda$。$R_*<1$ 时 $1-R_*$ 有只依赖 $m$ 的正下界。结合 (5) 和有间距核的界，得到全部固定正幅度的断言。

## 有序路径差的界

令 $a=\min\{r,\lfloor2/(m-1)\rfloor+1\}$。先给达到保证所需的几何条件，再构造一个同时满足前面两节要求的核。

### 上控每个互异前缀的有序总质量

设不同格点的欧氏距离至少 $1/(32d)$，任一格点半径 $u\ge1/(32d)$ 的球内有至多 $C_m n u^a$ 个点。对 $D=D_h$ 和 $b=2,\ldots,m$，将 $T_{1b,z}$ 视为额外有一个输入 $z$ 的 $(m+1)$ 线性型。由 (1) 和[混合 Littlewood 不等式，定理 1.1](https://arxiv.org/pdf/1501.00965#page=2)，

$$
\sum_{i_1}
\left(\sum_{i_2,\ldots,i_m} D(i)^2
             \|K_{i_1}-K_{i_b}\|_2^2\right)^{1/2}\lesssim_m\eta .
$$

也可对其余 $m$ 个输入各用一组独立符号，在第一维按行选最优符号，再迭代 Khintchine 不等式。**让标签也作一维输入**消除了逐个标签求和的维数代价。对 $b$ 求和控制每行按 $u_i=\max_{b\ge2}\|K_{i_1}-K_{i_b}\|_2$ 加权的二范数之和。只在互异物品上逐行用 Cauchy 不等式，得到

$$
\sum_i |D(i)|\lesssim_m\eta
\max_{i_1}\left(\sum_{i_2,\ldots,i_m\ {\rm 互异且异于}\ i_1}u_i^{-2}\right)^{1/2}.
$$

以半径 $2,1,1/2,\ldots$ 分壳至 $1/(32d)$。括号内至多为常数乘

$$
n^{m-1}\sum_{j=0}^{\lceil\log_2(32d)\rceil}
2^{(2-a(m-1))j}.
$$

当 $a(m-1)>2$，和为常数量级。其余情况 $a=r\le2$，$d\asymp_m n^{1/r}$。这恰给出表中三段。

### 同时达到三种保证的一个设计

取 $t=16d$，备选格点为

$$
K_{\alpha,\beta}=
\frac{(\alpha,\beta,2t-\|\alpha\|_1-\|\beta\|_1)}{2t},
\qquad
\alpha\in\mathbb Z_{\ge0}^{a},\quad
\beta\in\mathbb Z_{\ge0}^{r-a},\quad
\|\alpha\|_1,\|\beta\|_1\le t .
$$

每个固定 $\alpha$ 是一桶。有 $P=B(a,t)$ 桶，每桶 $Q=B(r-a,t)$ 个点，$PQ\ge B(r,t)$。从中依次选出 $n$ 点，禁止使用已选了 $\lceil2n/P\rceil$ 个点的桶，并禁止与已选点在前 $r$ 个整数坐标上的平方距离小于 $k/100$。

后一种禁区每个中心至多有 $V=2^h\binom{r+h}{h}$ 个点，$h=\lfloor k/100\rfloor$。因为整数向量的 $\ell_1$ 范数不超过平方二范数。若 $h=0$ 则 $V=1$，否则

$$
\log V\le h\log(2e(r+h)/h)
\le (k/100)\log(202er/k)
\le (k/3)\log(1+r/k).
$$

另一方面

$$
\frac{B(r,2d)}{B(r,d)}
\ge(1+r/(2d))^d\ge(1+r/k)^{k/3},\qquad
\frac{B(r,16d)}{B(r,2d)}\ge\frac{16d+1}{2d+1}>5.
$$

前一串最后一步分别看 $d\le r$ 和 $d>r$ 即得。因此 $PQ>5nV$。至多一半的桶已满，所有距离禁区合计小于总容量的五分之一，故选点可完成。所得格点互异、分母 $32d$、欧氏间距至少 $\sqrt{k}/(320d)$。

又 $d\lesssim_m n^{1/a}$，因为 $B(r,d-1)\ge B(a,d-1)\ge d^a/a!$。所以 $P\asymp_m d^a\lesssim_m n$，每桶至多 $C_m n/d^a$ 个入选点。半径 $u\ge1/(32d)$ 的球只能遇到 $O_m((du)^a)$ 个不同的 $\alpha$，给出上述壳计数假设。这也是单一设计无需在三项目标之间取舍的原因。此处只证明存在及可构造，未优化枚举时间。

### 任意核的多尺度反例

先设 $r(m-1)\le2$，故 $r\le2$。取 $n\ge4m$，前 $r$ 个坐标的单位立方体按二进等分至 $J=\lfloor\log_2(n/(4m))/r\rfloor$ 层，边界点用一致的归属约定。每个 $m$ 元集 $F$ 取包含它且有至少 $2m$ 件物品的最深块，记深度 $j_F$，权重 $w_F=4^{j_F}$。每层 $j$ 有至多 $2^{jr}$ 块，未满 $2m$ 件的块共含少于 $n/2$ 件。其余块按 $\binom{u}{m}\gtrsim_m u^m$ 和凸性，共含至少 $c_m n^m 2^{-jr(m-1)}$ 个 $m$ 元集。由 $\sum_{j\le j_F}4^j\le(4/3)w_F$，

$$
W=\sum_F w_F\gtrsim_m n^m
\sum_{j=0}^J 2^{(2-r(m-1))j}.
$$

每件独立等概率分作活跃或锚点。仅留全部活跃且其最深块有锚点的 $F$，每个保留概率至少 $2^{-m}(1-2^{-m})$，故有一次分组留下 $\Omega_m(W)$ 总权重。给每个留下的 $F$ 在该块选一锚点 $b_F$。令 $D$ 为这些 $F\cup\{b_F\}$ 的有向单形边界乘 $w_F$ 和独立随机正负号之和。各边界唯一的全活跃面是其自己的 $F$，故 $\sum_i|D(i)|\gtrsim_m W$，没有相消损失。

固定 $T_{uv,z}$ 的两个位置、$m$ 个符号输入及一个标签符号输入。每个边界的贡献不超过 $C_m w_F2^{-j_F}$，因为同块内任两件的标签 $\ell_1$ 距离至多 $2r2^{-j_F}$。平方和至多 $C_m W$。用独立符号的指数尾界并合至多 $m^2 2^{mn+r+1}$ 个检验，存在一组符号使所有检验绝对值至多 $C_m\sqrt{nW}$。故由 (2) 可实现 $L=2$ 且 $\eta/L\lesssim_m\sqrt{n/W}$。有限个小 $n$ 用单形边界，常数吸收。

若 $r(m-1)>2$，直接令每件带完整身份为标签，在上述构造中只用第零层，$W=\binom nm$。同一证明只需并合 $m^2 2^{mn+n}$ 项，得 $\eta/L\lesssim_m n^{-(m-1)/2}$。由完整身份再抽 $K_i$ 是共同的随机后处理，任意标签核都不会增大 TV。由此反向常数对任意大的 $r$ 都统一。

## 先例与尚可质疑之处

- [Hillas 与 Liu，定义 8](https://econwpa.ub.uni-muenchen.de/econ-wp/game/papers/9605/9605001.pdf#page=7) 给出了逐对手动作不可区分的判据，[既有审查](../prior-sequences.md)给出了策略树到该判据的直接归约。把联合记录作为新信号便已覆盖精确提问形式。定量问题还需利用反应串和可实施性。
- [Xu，式 (3.3) 及第 12 页的 Jacobi 矩阵](https://arxiv.org/pdf/math/0401418#page=12) 已有离散多元正交多项式的块三对角表示。[Magnin 与 Roland，定理 14 的证明](https://arxiv.org/pdf/1209.2713#page=11) 用布尔傅里叶次数赋权构造乘性对抗矩阵，利用一次查询只跨相邻层。这里的新增主张应落在对所有标签检验同时有效的收缩估计、强制零边界的向量选择、交替化后仍有大缩并和策略实现上。
- [Schütt 的熵数定理](https://www.sciencedirect.com/science/article/pii/0021904584900212) 已研究有限维 $\ell_p$ 到 $\ell_q$ 恒等映射的熵数。取一范数球在二范数下的覆盖，和本稿 $\delta$ 的几何间距紧邻。仅靠找到两个欧氏近点无法得到 (4)，因为标签检验用的是 $\ell_\infty$ 对偶向量，点对代价会变成 $\ell_1$ 距离。
- [Pellegrino，定理 1.1](https://arxiv.org/pdf/1501.00965#page=2) 直接给出这里的行范数不等式。[Defant、Mastyło 与 Pérez Hernández，定理 6.6](https://arxiv.org/pdf/2107.10131#page=29) 在 $p=1$ 给出布尔齐次多项式相同的 $n^{(m-1)/2}$ 量级，他们的[式 (12)](https://arxiv.org/pdf/2107.10131#page=33)已有任意系数的随机符号界。[Hardin 与 Saff，定理 2.1](https://arxiv.org/pdf/math-ph/0311024#page=9) 给出两点逆距离能量在临界维数的 $n^2\log n$ 规律。值得核查的增量是多尺度权重在交替和零边界的双重约束下仍可实现，以及三点、单维的另一个临界情形。

我按不可区分策略、近交换算子、次数分层的对抗矩阵、单形与范数球的覆盖、混合 Littlewood 不等式、Sidon 常数和离散 Riesz 能量检索。上述来源覆盖了多件证明工具，未找到直接给出这三个策略比值的定理。检索未穷尽其他术语及未索引文献。若稿件把固定维数格点、混合范数、一般不可区分判据或二点能量临界对数本身作为主要贡献，先例足以构成强质疑。建议把最接近实际提问的固定幅度区别放到正文，并由另一位审阅者重点复查 (2)、(3)、(4) 与联合格点设计。

## 合成复核记录

从仓库根目录运行下列代码，基线 14d7a7a，根锁文件 SHA-256 前缀 fbc425c3b208，CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1。种子 251225，无训练或切分。用连续合成标签核，直接由等式约束求顶点。逐例检查向量饱和数、零边界所需的正交关系、(3) 对全部标签符号的算子范数界以及每个排列的缩并。算子范数只需在 $V_p$ 上求，因交换子作用于其正交补为零。三例恒等项除以 $n$ 分别为 0.95739、0.97222、0.97819，非恒等项均小于 $10^{-8}$ 的绝对容差。另在 121 对整数参数上用精确整数复核联合设计的容量不等式。有限检查不验证一般渐近量级。

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 0,1 uv run --offline --locked python -B - <<'PY'
from itertools import combinations_with_replacement, permutations, product
from math import comb
import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(251225)
for m,r,p,n in [(2,1,6,512),(3,2,3,2048),(4,3,2,3072)]:
    K = rng.dirichlet(np.ones(r+1), n)
    # Affine coordinates and a common total-degree order
    X = (r+1)*K[:,:r]-1
    V = np.column_stack([X[:,j].prod(axis=1) for l in range(2*p-1)
                         for j in combinations_with_replacement(range(r),l)])
    V = np.linalg.qr(V)[0]
    assert V.shape[1] <= n/(4*m**3)
    s = []
    for j in range(m):
        E = np.column_stack([V]+[v[:,None]*V for v in s]).T
        sol = linprog(rng.normal(size=n), A_eq=E, b_eq=np.zeros(len(E)),
                      bounds=(-1,1), method='highs-ds')
        assert sol.success and np.count_nonzero(abs(sol.x)<1-1e-9)<=len(E)
        s.append(sol.x)
    U = V[:,:comb(r+p,p)]
    w = np.repeat([1-l/p for l in range(p+1)],
                  [comb(r+l-1,l) for l in range(p+1)])
    def A(f):
        return U@(w*(U.T@f))
    assert np.max(abs(A(np.ones(n))-1))<1e-8
    for z in product((-1,1),repeat=r+1):
        M = U.T@((K@z)[:,None]*U)
        assert np.linalg.norm(M*(w[:,None]-w),2)<=2/p+1e-8
    for v in s+[a*b for a,b in permutations(s,2)]:
        assert np.max(abs(A(v)))<1e-8
        assert np.max(abs((U.T@(v[:,None]*U))*np.outer(w,w)))<1e-8
    for perm in permutations(range(m)):
        v = s[-1]*s[perm[-1]]
        for j in range(m-2,-1,-1):
            v = A(v)*s[j]*s[perm[j]]
        if perm==tuple(range(m)):
            assert v.sum()>=n/2
            print((m,r,p,n),round(v.sum()/n,5))
        else:
            assert abs(v.sum())<1e-8

for r,d in product([1,2,3,7,31,99,100,102,211,1024,4003],repeat=2):
    h=min(r,d)//100
    assert comb(r+16*d,r)>5*comb(r+d,r)*(2**h)*comb(r+h,h)
PY
~~~
