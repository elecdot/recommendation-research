# 一次随机标记的中间幅度独立复审

2026-12-25 · 仓库基线 c4f5082 · [被审稿](../matched/referee-envelope.md) SHA-256 前缀 4c9beee3ab7f · [第一稿](../matched/referee-tags.md) e5f020a04e6c · [第二稿](../matched/referee-tags2.md) b69bda843b22

## 结论与适用范围

**支持把式 (1) 作为主定理。** 我没有发现影响量级的漏洞。这里的“精确”指全幅度上有匹配的上下界，常数依赖固定的 $m,C$。第 2 至 5 步甚至可以只平衡最高次投影，再用少量均匀权重替代删行。下文给出可直接采用的证明。

按[选择模型](../matched/onset.tex)固定入场信息。$T=m\ge2$，$n\ge m+1$，$r\ge1$，逐步读固定反应表 $x$，查询无放回。两臂可自由设计。给定整条路径，在预先指定的一个位置 $s$ 用共同的 $K_{I_s}\in\Delta^r$ 抽一次标签 $U$，不反馈。观测含完整报告串 $W$。取
$$
 \eta=\max_x {\rm TV}_x((W,U)_+,(W,U)_-),\qquad
 R=\max_x {\rm TV}_x((I_m)_+,(I_m)_-).
$$
这两个最大值各自取遍全部表。既不固定一张表，也不以路径总质量作分母。即使是每件都不同的标签律，指定表上也可能发生混合抵消，见[第二稿 (B)、(C)](../matched/referee-tags2.md)。记 $b_*=\min(m,n-m)$，$R_*=2b_*/[2+(m-1)b_*]$，其来源是[单表预算](../matched/marginal.tex)。

令 $B(r,j)=\binom{r+j}{j}$，$d=\min\{j\ge1:B(r,j)\ge n\}$，$k=\min(r,d)$，$\delta=\sqrt{k}/d$，$p=\log(2/\rho)$，所有对数为自然对数。对任意策略对取下确界，或者把它限于逐表精确匹配 $W$ 的策略对，均有
$$
 0<\rho\le R_*,\quad r\le Cd
 \quad\Longrightarrow\quad
 \mathcal V(\rho):=\sup_K\inf_{R\ge\rho}\eta/R
 \asymp_{m,C}\max\{1/d,\delta/\sqrt p\}.
$$
两种下确界分别有上述量级，未证明二者数值相等。下界用一个核同时保护全部幅度，上界对每个核、每个给定幅度允许另选策略对。

等价地，标签数可到 $O(\log n)$。若 $r\le Cd$ 且 $d\ge2$，则 $\log n>r\log(1+(d-1)/r)\ge r\log(1+1/(2C))$，$d=1$ 单独吸收。反过来 $r\le C'\log n$ 蕴含 $r/d\le C'\log(e(1+r/d))$，故 $r/d$ 有界。此表述便于看清 $p$ 达到 $k$ 量级时分辨率降到 $1/d$ 的原因。

## 逐项核验

### 从最坏表到可实施策略

[第一稿 (1)、(2)](../matched/referee-tags.md) 的两向归约在此处足用。对任意策略，重复末色的对称化、拆分互不相交的指示矩形、随机分桶后恢复任意矩形，这三步依次用到同一反应表、对全部表的保证及无重复身份。标记位置不在重复对时，先选一个含标记位的末位换位，再用常数标签控制其余换位的误差。重复前缀缺两色，合并缺色后随机改色，期望系数恰为 $(1-1/m)^{m-1}/m$。故下界无需假定原报告匹配。反向构造用一条互异报告前缀的交替零边界数组 $T$。按**有序**质量 $S_T=\sum|T(i)|$ 缩放 $2/S_T$ 后，正负部有同一前 $m-1$ 件边际，可以共用此前的抽法。只改指定行的末步即逐表匹配。由随机染色及标签检验有
$$
 R\gtrsim_m \|T\|_\square/S_T,\qquad
 \frac\eta R\lesssim_m
 \frac{\sup_{a,b,z}\|T(M_z^{(a)}-M_z^{(b)})\|_\square}{\|T\|_\square}.
$$
这里 $\square$ 是逐位置输入实数、模长至多一的多线性缩并范数，$M_z=\operatorname{diag}(K_i\cdot z)$，$\|z\|_\infty\le1$。标记末位时，把末色求和仍有一项 $T(\ldots,M_z\mathbf1)$，须减去一个常数输入的零项改写成位置差。第一稿已这样做。$S_T$ 只在第一式出现，故大缩并与小比值还需要总质量上界才能兑现幅度。

[第二稿 (D)](../matched/referee-tags2.md) 的禁区计数成立。$\lambda=6+2\log(1+r/k)$ 给 $4r2^{-\lambda}\le k/16$，剩余常数 $(1/3-2/100)\log2-6/100-1/16>0$。在 $[0,1]$ 用 $\log(1+\tau^2v^2/8)\ge(\tau^2/8)\log(1+v^2)$。于是分母 $32d$ 的格点上一次随机相位的余项至多常数乘 $e^{-\tau^2 k/1600}$。取 $\tau$ 与 $\sqrt{\log(2C_m/R)/k}$ 同阶，超过一则用整数格点在 $32\pi d$ 的精确消去。由 $R\ge\rho$ 知 $\log(2/R)\le p$，故方向正确。

### 子集选择确实同时控制所有检验

写 $J=d\log(1+r/d)$，$D=\log(1+r/k)$。则 $J\asymp kD$。只在 $k$ 足够大时取 $q=\lfloor(d-1)/16\rfloor$，按前 $r$ 个坐标的整数部分 $\lfloor qK_i\rfloor$ 分桶。最大桶 $S_0$ 的对数大小至少 $(d-1-q)\log(1+r/(d-1))\ge J/2$。公共下端点平移加缩放 $c=\min(1,r/q)$ 后补足末项，所成概率行 $u_i$ 对参考行 $\nu=(1/(2r),\dots,1/(2r),1/2)$ 的密度比逐项不超过 $e^H=2\max(1,r/q)$，且 $K_i-K_j=c(u_i-u_j)$。

取非空 $S\subseteq S_0$ 最大化 $\mathrm{KL}(\bar u_S\|\nu)+\lambda\log|S|$，$\lambda=4H/J$。凸性给 $\mathrm{KL}(\bar u_S\|\nu)\le H$，故 $N=|S|\ge e^{J/4}$。对 $T\subset S$、$w=|T|/N\in(0,1)$，须**同时**比较 $T$ 与 $S\setminus T$。两不等式加权相加，熵差恰为
$$
 w\,\mathrm{KL}(\bar u_T\|\bar u_S)+(1-w)\,\mathrm{KL}(\bar u_{S\setminus T}\|\bar u_S)
 \le\lambda[-w\log w-(1-w)\log(1-w)].
$$
即使 $\bar u_S$ 有零坐标，各子集均在其支撑内。对 $X_i=(K_i-\bar K_S)\cdot z$ 的单侧尾集，$|\bar X_T|>v$ 迫使 $v^2\le2c^2\lambda\log(e/w)$。这里用的一范数版 Pinsker 也可先合并差为正和非正的坐标，再用二元相对熵对第一参数的二阶导数至少为四。$r\le d$ 时 $H=O(1),c\lesssim r/d,J\gtrsim r$，$r>d$ 时 $H\lesssim D,J=dD$。两支均有 $c^2\lambda\lesssim\delta^2$。

因此对 $M\ge1$ 和任何可依赖 $z$ 的权重 $a_i\ge0,\sum a_i\le1,\max a_i\le M/N$，有
$$
 \sum_i a_i X_i^2
 \le \int_0^{4c^2}\min\{1,2eM e^{-c_0 t/\delta^2}\}\,dt
 \lesssim\min\{(k/d)^2,\delta^2\log(2M)\}.
$$
尾集选择发生在固定 $S$ 之后，完全没有按 $2^{r+1}$ 合并概率的损失。

### 原投影论证

取 $l=\lfloor a k\rfloor$，$1\le h\le l$，$t=B(r,l)$，$u=B(r,l+h)$，$b=u/t$。$a$ 充分小绝对常数即可，因为 $\log B(r,2l)\lesssim a(1+\log(1/a))J$。这样 $u\le e^{J/100}$，$\log b\lesssim hD$。若需一般位置，先扰动全体核再分桶，不能假定给定的退化核已满足满秩。单形内点的单项式独立性给每个指定子式一个非零例子，有限交稠密。固定 $n,r,\rho$，有限策略树的条件概率单形乘积紧，$R,\eta$ 连续，逐表匹配闭，故可取极限。无须让子集、杠杆分数或缩放本身收敛。

同一正对角缩放下，记次数至多 $j$ 的求值投影为 $Q_j$，$P=Q_l$，$w_i=P_{ii}$，$A=h^{-1}\sum_{j=l}^{l+h-1}Q_j$。两个对数行列式按秩归一化再求和的梯度为 $w_i/t+(Q_{l+h})_{ii}/u$。在零和超平面的最小点梯度平行于 $\mathbf1$，分量之和为二。任一非零零和向量的前 $t$ 个最大坐标之和严格为正，$u$ 同理，单位球紧性及所有子式非零给强制增长。因而原式 (6) 的两个上界可同时达到。$P,A$ 各层嵌套，$A$ 本身通常只是收缩，不能把不同层的投影视为两两正交。互正交的是差层 $E_j=Q_j-Q_{j-1}$。

用 $F_f=\operatorname{diag}(f)P$，$B=\operatorname{diag}(w)^{-1}(P\circ A)$。迹恒等式源于 $P^2=P$。故 $B$ 在权重 $w_i/t$ 下自伴收缩，由 $AP=P$ 得 $B\mathbf1=\mathbf1$。它未必逐项非负。写 $D_G$ 为原稿保留集的坐标投影，实际链用 $C=D_G B D_G$，故
$$
 \|C\mathbf1-\mathbf1\|_w\le
 \|(I-D_G)\mathbf1\|_w+\|D_G B(I-D_G)\mathbf1\|_w\le2\sqrt\xi.
$$
$A^2\preceq Q_{l+h}$ 给保留行的绝对和至多 $\sqrt{2b/\xi}$。删行只作用于两端，$\operatorname{diag}(X)$ 与 $D_G$ 交换。不能先删行再把截断后的 $Q_j$ 当成正交投影。原稿先在全空间估计迹，顺序正确。

### 一个可替代第 2 至 5 步的简化

**只平衡 $Q_{l+h}$ 即可。** 沿用上段的一般位置和同一行缩放，只最小化最高次的一个对数行列式，得 $(Q_{l+h})_{ii}=u/N$。嵌套性给 $w_i\le u/N$，这已足以压住顶点未饱和的质量。无需底层也有 $O(t/N)$ 的逐行上界。

取 $\alpha=1-\xi$，$0<\xi<1/2$ 仅依赖 $m$。在全部 $N$ 行定义
$$
 \mu_i=\alpha w_i/t+\xi/N,\qquad
 C_{ij}=\frac{\alpha P_{ij}A_{ij}}{t\mu_i},\qquad
 F_f=\sqrt{\alpha}\operatorname{diag}(f)P.
$$
则 $\sum\mu_i=1$ 且 $\xi/N\le\mu_i\le b/N$。在此内积下
$$
 \langle f,Cg\rangle_\mu=t^{-1}\operatorname{tr}(F_f^\top A F_g),\qquad
 t^{-1}\|F_f\|_{\rm F}^2=\alpha\sum_i w_i f_i^2/t\le\|f\|_\mu^2.
$$
所以 $C$ 自伴收缩。又 $(C\mathbf1)_i=1-\xi/(N\mu_i)$ 逐坐标成立，故 $\|C\mathbf1-\mathbf1\|_\mu^2\le\xi$。行和用 Cauchy 直接估计
$$
 \sum_j|C_{ij}|
 \le\frac{\alpha\sqrt{w_i(A^2)_{ii}}}{t\mu_i}
 \le\sqrt{\frac{\alpha u}{Nt\mu_i}}\le\sqrt{b/\xi}=:H_1.
$$
此时既无需删行，也无需控制缩放的条件数。

记 $X=\operatorname{diag}(X_i)$。同一行缩放和仿射乘法交换，故 $X\operatorname{im} Q_j\subseteq\operatorname{im} Q_{j+1}$。自伴性补上反向零块，从而 $[Q_j,X]=E_j X E_{j+1}-E_{j+1}X E_j$，在最后一层也成立。对 $\|f\|_\mu,\|g\|_\mu\le1$，$\|f\|_\infty,\|g\|_\infty\le H_1^m$，
$$
 \left|t^{-1}\sum_{j=l}^{l+h-1}\operatorname{tr}(F_f^\top E_j X E_{j+1}F_g)\right|
 \le \left(\sum_i a_i X_i^2\right)^{1/2},\qquad
 a_i=t^{-1}\sum_{j=l}^{l+h-1}\|e_i^\top E_{j+1}F_g\|_2^2 .
$$
这是对 $E_jF_f$ 与 $X E_{j+1}F_g$ 在各层的 Frobenius 内积作一次 Cauchy。正交性给 $\sum a_i\le1$。逐行以 $\|F_g\|_{2\to2}\le H_1^m$ 控制，得 $a_i\le H_1^{2m}u/(Nt)=b H_1^{2m}/N$。应用前述积分式，再交换 $f,g$，除以 $h$，得到
$$
 |\langle f,[C,X]g\rangle_\mu|
 \lesssim_m h^{-1}\min\{k/d,\delta\sqrt{1+\log b}\}.
$$
这里控制的是有界输入的双线性型。原稿 (8) 用 $2bH_1^{2m}/N$，同一证明成立。若删掉输入的最大模长条件，这个证明不再给出所需增益。

令 $\mathcal U=\operatorname{span}(\mathbf1,\operatorname{im}C)$。逐项积的秩至多 $tu$，故 $\dim\mathcal U\le1+tu$。按原稿第 5 步逐个取立方体截面的顶点 $\sigma_j$，要求 $v=\sigma_j$ 及 $v=\sigma_j\sigma_s$（$s<j$）均与所有 $ab$、$a,b\in\mathcal U$ 在 $\mu$ 下正交。每步未饱和坐标的总质量至多
$$
 m(1+tu)^2 b/N\le4m u^4/N=o(1).
$$
这一步解释了为何底层投影的杠杆分数上界可以放宽。由自伴性，$Cv=0$ 且 $C\operatorname{diag}(v)C=0$。按原稿排列交替化后，常数输入在端点或内部皆消失。代入各 $\sigma_j$，每个非恒等排列都有一个错位，因而整项为零。恒等项由逐因子替换下界为 $1-m\sqrt{o(1)}-(m-1)\sqrt\xi$，可取至少 $1/2$。$m=2$ 时只用两端。每跨一处 $C$，两侧向量的二范数至多一，最大模长至多 $H_1^m$，故可用上式。沿绝对值逐行展开，$S_T\le m!H_1^{m-1}$。于是同得原式 (9)
$$
 R\ge c_m e^{-C_m hD},\qquad
 \eta/R\lesssim_m\min\{k/(dh),\delta\sqrt{D/h}\}.
$$

### 选参及任意字母表

当 $p\ge A_m D$ 时取 $h=\min(l,\lfloor c'_m p/D\rfloor)$。先取 $C_m c'_m\le1/2$，再增大 $A_m$ 使 $c'_m p/D\ge2$ 且 $c_m e^{-p/2}\ge2e^{-p}$，因此幅度有效。碰到 $l$ 时由第一项得 $O_m(1/d)$，否则 $h\asymp_m p/D$。小 $k$ 或 $p<A_mD$ 时用[第一稿固定幅度构造](../matched/referee-tags.md)。后一分支有 $\delta D/\sqrt p\gtrsim_m\delta$ 且 $kD/(dp)\gtrsim_m\delta$，不会丢失原稿所报一般上界。$r\le Cd$ 时 $D\asymp_C1$，全区间得证。

对任意 $r$，在上述结果外，原稿 (10) 至 (13) 可保留为补充。

- 有符号极小极大式 (10) 成立。总质量一及绝对质量至多 $M$ 允许把 $(M+1)/2$ 放在最小处，$-(M-1)/2$ 放在最大处。常数函数可直接取点质量。原式 (11) 限于 $0<\rho\le c_m$，其左侧须先排除 $\eta/R$ 已有正常数下界的情形，再从第一稿 (1) 找到大缩并。右侧的角色选择对有符号总量取期望，保留指示可并入检验输入。取有向边界后，前 $m$ 个角色只看见删去最后角色的一个面。两边用的元组长度相差一，故 (11) 只给夹逼。
- 对 (13)，令 $a_j=\mathbb E|f_j|^2$。条件独立给 $\mathbb E[\overline{f_j}f(I)z(Y_{j+1})]=\mathbb E[\overline{f_j}f_{j+1}z(Y_{j+1})]$，虚部可减 $|f_j|^2 z(Y_{j+1})$。几何权重求和的精确恒等式为
  $$
    (1-s)\sum_{j<L}s^j(a_{j+1}-a_j)=
    \frac{1-s}{s}\big(\langle f,Af\rangle-a_0-\gamma(\|f\|^2-a_L)\big).
  $$
  末项符号正确。用复向量测试自伴的 $iA^{-1/2}[A,M_z]A^{-1/2}$ 得相对交换子界。这里 $s$ 局部表示几何比率，正文宜另取符号，避免与标记位置冲突。
- $g(A)-g(\gamma)I$ 含 $A-\gamma I$ 因子。各 $T_j$ 的像同在最高次求值空间，秩不按样本串数累计。展开 $[g(A),M_z]$ 后，非负数列的 Hilbert 矩阵估计可先去掉三角截断。谱和 $\sum_{j\ge0}\lambda(1-\lambda)^{2j}=1/(2-\lambda)$ 有界，除以 $g(1)-g(\gamma)\gtrsim h$ 得 $O(\delta/\sqrt h)$。绝对行和付 $\exp(O(e^h))$，因此 $h=\min(L,\lfloor\tfrac12\log p\rfloor)$ 给原式 (12)。这保证 $k,p\to\infty$ 时为 $o(\delta)$，一般还差一个对数层级。
- 直接用矩阵对数的障碍论证也成立。固定 $h$ 后每个固定阶的符号积在经验字集上是一致的近似特征向量，$\gamma>0$ 固定才可应用标量 Lipschitz 界。若平均绝对行和沿子列有界，平方相关推前的有符号测度在紧区间有弱收敛子列。固定正整数矩的有放回与无放回误差为 $O_j(1/b)$ 乘此质量界。全纯函数之差在正整数消失，经圆盘变换的零点违反有界非零函数的零点条件。缩放后极限在 $\log((1-\gamma)/\gamma)+i\pi$ 有简单零点，故对每个固定 $h$ 和充分小的固定 $\beta$ 得矛盾。仅排除该截断下用此矩阵对数的平均绝对行和作统一上界，未排除其他近似或其他截断。

综上，一般 $r$ 的上界可写为
$$
 \mathcal V(\rho)\lesssim_m
 \max\left\{1/d,\min\left\{
 \delta/\sqrt{\log(2+p)},\delta D/\sqrt p,kD/(dp)
 \right\}\right\}.
$$
比如 $r=d^2,n=B(r,d),\rho=1/d$，下界为 $1/\sqrt{d\log d}$ 量级，上界为 $1/\sqrt{d\log\log d}$ 量级。**这个缺口仍在。**

## 随机核的量词与算子

分组设计取 $L=8k$，$k=d\to\infty$，$q=\lfloor(r+1)/L\rfloor$，$\log q\ge16$。由二项式界 $q^{k-1}\le n\le(32q)^k$。近距离对的概率总和至多 $(32q)^{2k}2^{8k}q^{-4k}=o(1)$。不同位置超过一半，在分母 $L$ 下至少有 $L$ 个非零单位坐标，故第二稿的单相位证明适用。

取 $l=\lfloor k/32\rfloor$，总次数至多 $l+1$ 的积空间维数 $b_0\le q^{k/8}$。令 $v_i$ 为一行正交基求值，$\|v_i\|^2=b_0$，$\mathbb E v_iv_i^\top=I$。因此 $U^*U=n^{-1}\sum_i v_i v_i^\top$，以 $q^{-k/8}$ 为误差阈值时，Frobenius 二阶矩给失败概率至多 $q^{1-k/2}$。任一相关模式指示均在该空间，故统一得到相对频率控制。截断的条件期望核非负，经验绝对行和由这些相对频率给出。不能直接对有符号插值后的算子使用非负性，须先对每个核取界再乘总绝对质量。

插值基系数和至多 $(4e)^{2h}$，矩泛函在 $h$ 至 $2h$ 次上为零，故尺度代价只有 $\theta_0^{-h}$。截断误差在 $2h$ 次内至多 $(C_1/\theta_0)^h e^{-c_1 k}$，其余次数用 $|w_j|\le4^{-h}\theta_0^{j-2h}$。相邻差乘 $\sqrt{j+1}$ 后为 $O(h^{-1/2})$。对乘法的上行块，按输出集合 $B$ 先用 $j+1$ 个来源的 Cauchy，再按输入集计数至多 $L-j$ 个去向，范数至多 $\sqrt{(j+1)(L-j)}/L$。由此得 $O(1/\sqrt{Lh})$。

建议明写 $U$ 的定义域为次数至多 $l+1$ 的函数。将 $T$ 在严格高于 $l$ 次的空间补零，$M$ 为整个积空间上的乘法，$M_z$ 为样本对角矩阵。由于 $T$ 的像止于 $l$ 次，$M_z UT=UMT$，取伴随得 $TU^*M_z=TMU^*$。因此 $[UTU^*,M_z]=U[T,M]U^*$，无须 $U$ 在高次空间等距。常数输入可由 $U\mathbf1=\mathbf1$ 及 $\|U^*U-I\|\le\varepsilon$ 处理。低秩、绝对行和及 $1+o(1)$ 的谱范数足够实施策略，所有好事件同时适用于各 $h$。当 $p$ 有界时另用固定幅度构造。

无预分组设计用 $\log q\ge64$，保留概率至少 $e^{-2L}$，故高概率有 $N'\ge q^{k/2}$。条件于保留索引，所留字确为独立均匀积样本。换阈值 $q^{-k/16}$ 后，上述二阶矩失败概率至多 $q^{-k/8}$。上界策略可以只查保留部分。下界所需最小距离仍须在**全目录**验证，用原稿的超几何并合界即可。两种设计均是高概率对固定随机核、所有幅度同时求阶，无法代替对任意大字母表核的上界。

## 先例与主文取舍

- [Belovs，§3.4 式 (13)–(14) 与 Claim 13](https://drops.dagstuhl.de/storage/00lipics/lipics-vol310-tqc2024/LIPIcs.TQC.2024.11/LIPIcs.TQC.2024.11.pdf#page=8) 给出嵌套投影的线性下降权重及查询掩码的正交分解。[Xu，第 12 页](https://arxiv.org/pdf/math/0401418#page=12) 将坐标乘法写为块三对角 Jacobi 矩阵。二者支持基础分层结构。这里的带权迹、秩比与全体标签检验的尾界还需单独论证。
- 建议补引 [Barthe，命题 3 及命题 6](https://arxiv.org/pdf/math/9705210#page=10)。原文直接给出 Cauchy–Binet 展开、基多面体及相对内部的可达性。[Hardt 与 Moitra，引理 24](https://proceedings.mlr.press/v30/Hardt13.pdf#page=17) 写出梯度条件。[Dadush 与 Ramachandran，定义 2.1](https://arxiv.org/pdf/2402.04799#page=7) 给出缩放后投影对角元的表述，[Jambulapati、Li、Tian，第 4 页式 (4)](https://arxiv.org/pdf/2504.05687#page=4) 也明确回引前者。只平衡最高次后可以直接采用经典单矩阵结论。
- [Iyer 等，定理 7](https://arxiv.org/pdf/2107.06309#page=5) 给出有符号矩过滤，具体乘积核见[第 8 页](https://arxiv.org/pdf/2107.06309#page=8)，宜把原稿“紧接的构造”定位到这里。[Pisier，第 898 页式 (1.7) 后](https://archive.intlpress.com/site/pub/files/_fulltext/journals/mrl/2017/0024/0003/MRL-2017-0024-0003-a013.pdf#page=6) 是高斯一阶投影的近似，给出依赖精度的 $L^1$ 界。此处小正保留率、截断和有限经验字集另需证明。
- [Hobert、Roy、Robert，第 7–8 页](https://arxiv.org/pdf/0911.4546#page=7) 给出后验重抽核的 $Q^*Q$ 表示，原文也注明前人来源。几何混合后的相对交换子界由上述鞅差恒等式给出。此次核查不能确定各组合论证的优先权。

**建议主文保留**两个不同的最大值、同表反例、张量归约、单相位下界、全区间定理及归一化。一旦省去归一化，固定幅度和相对界的区分就失去依据。**建议附录保留**任意字母表上界和随机稀疏核精确阶。对偶式和矩阵对数障碍可留作研究记录，除非正文专门讨论大字母表的未决问题。没有样本数、自然抽表、真实人群或部署推断。

## 合成复核

在仓库根目录、根 uv 环境，锁文件 SHA-256 前缀 fbc425c3b208，CPython 3.12.16，NumPy 2.5.5，SciPy 1.18.1。未使用个人记录，无训练和切分。原稿两段代码以其种子 251225 重放，恒等项 0.867340、最大绝对行和 1.276525、最小相对杠杆分数 0.226347，插值矩通过，式 (13) 三个最大比值为 0.599277、0.715478、0.767641。

~~~bash
awk '/^~~~bash$/{copy=1;next}/^~~~$/{copy=0}copy' agents/before-learning/matched/referee-envelope.md > /tmp/lightgcn-envelopeaudit-replay.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 UV_CONCURRENT_INSTALLS=1 UV_CONCURRENT_BUILDS=1 taskset --cpu-list 0,1 bash -e /tmp/lightgcn-envelopeaudit-replay.sh
~~~

另做固定的五组求值例，组内八个符号组合全部出现。$N=40,r=1,l=h=2,m=3$。中组缩放至 $10^{-3}$，以便原稿的阈值真的删掉八行。最高次投影对角元精确相等，两层均满足 (6) 的上界。两种方法都检查加权收缩、完整标签符号集的分层与迹恒等式、行质量、交替化和零边界。删行版的恒等缩并及有序质量为 0.99999906、1.63138726，均匀混合权重版为 0.99981970、1.63109379。该例验证代数，参数未按渐近选参，且组内核重复。

~~~bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 UV_CACHE_DIR=/tmp/lightgcn-uv-cache taskset --cpu-list 0,1 uv run --offline --locked python -B - <<'PY'
from itertools import product, permutations
import numpy as np
x=np.repeat(np.linspace(-1,1,5),8)
n,t,u,m,xi=len(x),3,5,3,1e-4
K=np.column_stack((1+x,1-x))/2
V=np.where(x==0,1e-3,1.)[:,None]*x[:,None]**np.arange(u)
U=np.linalg.qr(V)[0]
Q=[U[:,:j+1]@U[:,:j+1].T for j in range(u)]
P,A=Q[2],(Q[2]+Q[3])/2
w=P.diagonal()
assert np.allclose(Q[4].diagonal(),u/n) and max(w)<=2*t/n
S=np.tile(np.array(list(product([-1.,1.],repeat=m))).T,5)
G=w>=xi*t/n
assert (~G).sum()==8
for smooth in (False,True):
    g=np.ones(n) if smooth else G.astype(float)
    a=1-xi if smooth else 1.
    mu=a*w/t+(1-a)/n
    C=a*(P*A)*np.outer(g,g)/(t*mu[:,None])
    H=np.sqrt((1 if smooth else 2)*u/(xi*t))
    assert np.isclose(mu.sum(),1) and max(np.abs(C).sum(1))<=H
    J=C*np.sqrt(mu[:,None]/mu)
    assert np.allclose(J,J.T) and np.linalg.norm(J,2)<=1+1e-10
    assert np.linalg.norm(np.sqrt(mu)*(C.sum(1)-1))<=2*np.sqrt(xi)
    for v in list(S)+[s*r for s,r in permutations(S,2)]:
        assert np.max(abs(C@v))<1e-10 and np.max(abs((C*v)@C))<1e-10
    for z in product((-1,1), repeat=2):
        y=K@z
        dx=y[None,:]-y[:,None]
        D=sum(((Q[j]-Q[j-1])*y)@(Q[j+1]-Q[j]) for j in (2,3))
        assert np.allclose(2*A*dx,D-D.T)
        for f,r in permutations([np.ones(n),x,np.sin(3*x),np.cos(13*x)],2):
            F=np.sqrt(a)*(f*g)[:,None]*P
            R=np.sqrt(a)*(r*g)[:,None]*P
            assert np.isclose((mu*f)@(C*dx)@r,(F*((A*dx)@R)).sum()/t)
            W=sum((((Q[j+1]-Q[j])@R)**2).sum(1) for j in (2,3))/t
            assert W.sum()<=1+1e-10 and max(W)<=u/(t*n)+1e-10
            assert abs((F*(D@R)).sum()/t)<=np.sqrt(W@(y*y))+1e-10
    T=np.einsum('i,ij,j,jk,k->ijk',mu*S[0],C,S[1],C,S[2])
    T=sum(np.linalg.det(np.eye(m)[list(p)])*T.transpose(p) for p in permutations(range(m)))
    v=np.einsum('ijk,i,j,k->',T,*S)
    assert np.max(abs(T.sum(2)))<1e-10 and v>.5
    assert abs(T).sum()<=6*max(np.abs(C).sum(1))**2+1e-10
    print(smooth, round(v,8),round(abs(T).sum(),8),round(max(np.abs(C).sum(1)),8))
PY
~~~
