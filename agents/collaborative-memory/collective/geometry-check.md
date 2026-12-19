# 半球编码的独立核验

2026-12-19 · 独立 AI 审阅。核对版本为 [原稿](brackets.md) `386e05224737`、[加强版](bracket-review.md) `227fcd1bed14`，均为文件 SHA-256 前 12 位。下文给出自己的证明和[独立数值检查](geometry_check.py)。

**审阅结论。** 两份稿件的核心结果通过本轮核查。有限反例否定了 ITCS 2022 会议版对维数的统一指数依赖。连续单侧下界已有直接文献先例。最有希望独立成篇的是随机编码的双预算界。它把极小正错率与零错率放在同一个非渐近公式中，且对所有维数和允许的预算，按位计上下界最多差六位。这个判断只涉及已给定线性分界的编码，不能用来替代原研究对用户行为、模型学习或有限推荐目录的实证判断。

## 定理和量词

在 $\mathbb R^p$ 中取 $p\ge3$。法线 $v$ 和查询 $x$ 都在单位球面上。编码时只见 $v$，发送 $M$ 个可能编号中的一个。解码时见到编号和独立均匀的 $x$，要预测 $\mathbf1_{\{\langle v,x\rangle\ge0\}}$，也可拒答。允许与输入独立的公私随机种子，所有映射可测。拒答与答错分别按**全部请求**计，预算分别为 $\epsilon,\delta\ge0$，$0<a=\epsilon+\delta\le1/64$。计费只计固定长度编号，公共随机种子、固定程序和计算成本不计。这里不允许通过数据相关的共享码本传递额外信息。

下文 $\sigma$ 是均匀球面概率。记 $m=p-2$，$I_p=\int_0^\pi\sin^m s\,ds$，$F(t)=I_p^{-1}\int_0^t\sin^m s\,ds$。$r(b)$ 满足 $2F(\pi/2+r(b))-1=b$，对应原稿的 $r_{b/2}$。按中心方向的符号作答、在赤道带拒答时，法线到中心夹角为 $t$ 的错率为

$$
\Psi(t,b)=\frac1\pi\int_0^t
\left(1-\frac{\sin^2 r(b)}{\sin^2 s}\right)_+^{m/2}ds .
$$

零拒答时取 $\Psi(t,0)=t/\pi$。积分端点的单点取值不影响结果。取 $T_t$ 的分布为北极半径 $t$ 的冠内均匀法线的极角。令

$$
\tau=\max\{t\le\pi/2:\Psi(t,\epsilon)\le\delta\},\qquad
t_*=\max\{t\le\pi:\mathbb E\Psi(T_t,\epsilon)\le\delta\}.
$$

记 $M_{\rm av}$ 为只要求对独立均匀 $v,x$ 和随机性平均达标的最少消息数，$M_{\rm pub}$ 为要求每个 $v$ 对 $x$ 和随机性平均达标的最少消息数。则

$$
\boxed{\frac{1}{eF(\tau)}\le\frac1{F(t_*)}
\le M_{\rm av}\le M_{\rm pub}\le\frac{16}{F(\tau)}.}
$$

上界对平均模型也可用确定性规则。对逐法线模型，若随机性仅在编码端可用，当前只能沿用确定性覆盖上界。错误概率为零只推出几乎处处无误。若主张逐查询零错误，需要另查边界。均匀连续输入下，边界问题不影响这里的概率。

## 一、一个同时适用于两种下界的重排论证

以下是 [Baernstein–Taylor 球面重排定理，见 O'Neill 定理 1.1](https://arxiv.org/pdf/1810.06813v1#page=1)的所需特例。对两个给定质量的可测集合 $A,B$ 和有界非降核 $K$，积分
$\int_A\int_B K(v\cdot x)\,d\sigma(x)d\sigma(v)$
在两个同向北冠处最大。为便于独立核对，给出双点反射证明。

先把两个指示函数换成 $[0,1]$ 值的 Lipschitz 函数。固定各自的值分布及 Lipschitz 常数上界，得到一致范数下的紧集，因等度连续且均匀极限保留分布。取令核积分最大的函数对，再在这些最大者中令两函数与北向高度的内积之和最大。两个目标在一致范数下连续。

过原点取一个反射，北极严格位于正侧。每一对互为反射的点，把两函数各自较大的值放到正侧。各半球内取最大值或最小值保留 Lipschitz 上界，跨界时沿最短弧分两段，得到同一上界。两个正侧点同侧配对的内积不小于异侧配对的内积。故每组四项之和只会增大，这就是两个数同序相乘再求和的比较。如果某个函数在较高点严格小于较低点，取交换这两点的反射，北极在较高点一侧。由连续性，交换在正测度集合上严格提高第二个目标，矛盾。因此两个函数均随高度单调，等高时由连续性取相同值。其上水平集都是同向冠。

用球面测度的正则性把指示函数在 $L^1$ 中用此类函数逼近。若 $h$ 逼近 $\mathbf1_A$，重排后 $h^*$ 到等质量北冠指示函数的 $L^1$ 距离为 $\int_0^1|\sigma(h>s)-\sigma(A)|\,ds$，至多为原距离。核有界，积分也收敛，结论成立。

这个定理还有一个直接推论。若两个正质量集合 $A,D$ 之间角距至少为 $d\in(0,\pi)$，质量分别为 $F(t),F(w)$，则 $t+w\le\pi-d$。把 $A,-D$ 用核 $\mathbf1_{\{v\cdot x\ge-\cos d\}}$ 重排，原积分已经等于质量之积。若 $t+w>\pi-d$，两个北冠内能取同一大圆上分居北极两侧、角距严格介于 $\pi-d$ 与 $\pi$ 的内点，其小邻域就造成正质量损失。由此可直接推出下文所需的开邻域等周界。

## 二、固定一条消息的最佳冠形误差

将 $x$ 投影到同时包含中心与法线的任一二维线性子空间，方位角均匀，投影半径 $R$ 独立，对 $0\le z\le1$ 有 $\Pr(R>z)=(1-z^2)^{m/2}$。最后一式可将独立标准高斯向量归一化后，用头两维平方和的指数尾概率对后 $m$ 维积分得到。按中心的符号回答，拒答带为 $|x_1|\le\sin r(b)$，其中第一轴是中心。异号的两个扇区各宽 $t$，从中心赤道起量角 $s$，要作答须 $R\sin s>\sin r(b)$，所以错率正是 $\Psi(t,b)$。它对 $t$ 非降，在 $[0,\pi/2]$ 上凸。若 $t\le\pi/2$，固定 $x_1$ 后余下投影对称，中心符号答错的条件概率至多一半，因此
$\Psi(t,b)\ge t/\pi-b/2$。

固定全部种子。某条消息对应法线集 $A$，质量 $u>0$，解码器正、负作答区分别为 $P,N$，拒答质量为 $b$。对 $(A,P)$ 和 $(A,-N)$ 分别用核 $\mathbf1_{\{v\cdot x\ge0\}}$ 重排，正确总量只会增加。两次法线都变成同一北冠，恢复符号后两作答区分居两极，面积和 $\le1$，不会因重叠引入新约束。零内积的乘积概率为零。

对北冠法线先验，正答的条件错误随查询极角 $s$ 非降。冠半径 $\le\pi/2$ 时，固定法线极角 $t$，其余纬球方向内积小于 $-\cot t\cot s$ 才出错，阈值随 $s$ 非降。较大冠则从全球误差质量 $1/2$ 中扣除南极补冠的非增贡献。于是正答冠的总误差是作答面积的凸函数，负答冠有同一个函数。固定总面积时等分最优。任意消息的条件误差因而至少为

$$
f(q,b)=\mathbb E\Psi(T_t,b),\qquad q=1/u,\quad t=F^{-1}(1/q).
$$

$f$ 对 $q,b$ 分别非增。这个结论只涉及一片法线的平均误差，多个同质量球冠是否能拼成分区尚未假设。

**与已有局部问题的精确关系。** [Zhang、Chaudhuri，NeurIPS 2014，长版第 7 页](https://arxiv.org/pdf/1407.2657#page=7)的 $\Phi_D(V,\eta)$ 是用一条可随机拒答的规则，使每个 $v\in V$ 的错误质量至多 $\eta$ 时的最小拒答率。其 [引理 14 及证明](https://arxiv.org/pdf/1407.2657#page=22)对各向同性对数凹输入、齐次分类器小球在 $0<\eta<r$ 时给出 $O(r\ln(cr/\eta))$ 的上界。标准高斯方向均匀，独立半径可以并入规则的随机性。对于球面、以两分类器异号概率为距离的球 $V=B(h_0,t/\pi)$，$0<t\le\pi/2$，这里得到

$$
\Phi_\sigma(V,\eta)=\min\{b\in[0,1]:\Psi(t,b)\le\eta\}.
$$

证明取极角恰为 $t$ 的均匀纬球先验。任一规则在最坏法线上的错误至少为这个先验下的平均错误。给定查询，中心符号是后验多数符号之一，少数概率随 $|x_1|$ 非增，理由同上。因此要在固定作答率下把错误降至最低，应从 $|x_1|$ 大的地方开始作答，随机化也无法提高。这个赤道拒答规则对冠内所有方向都达到所需上界。若用开球定义，从内侧逼近 $t$ 即可。此观察把本题与已有问题对齐，单个法线球上的最优性本身不足以推出任意编码的消息数下界。

## 三、局部联合凸性和全局支撑

### 换用边缘损失的独立证明

加强版直接求平均冠损失的 Hessian。这里先看边缘法线，再积分。记

$$
g(q,b)=\Psi(F^{-1}(1/q),b),\qquad
f(q,b)=\int_0^1g(q/s,b)\,ds.
$$

第二式因为 $F(T_t)/F(t)$ 均匀。故只须证明 $g$ 在 $q\ge q_0=1/F(\pi/4)$、$0\le b\le1$ 上联合凸。

记 $r=r(b)$、$k=\sin r$。只考虑活跃区 $0<r<t<\pi/4$。令 $Y$ 为 $S^{p-2}$ 上均匀点的第一坐标，密度 $\rho(y)\propto(1-y^2)^{(m-2)/2}$，尾概率 $h(z)=\Pr(Y>z)$，$z=\cot t\tan r$。提高拒答率时，刚切掉的两个纬球上的条件错误都是 $h(z)$。利用角度积分的上端导数和移动拒答带的下端导数，得到

$$
\Psi_t=\frac{(1-k^2/\sin^2t)^{m/2}}\pi,\qquad
\Psi_b=-h(z),\quad
\frac{dr}{db}=\frac{I_p}{2\cos^m r}.
$$

因此 $\Psi_{bb}=\rho(z)z_b>0$，$\Psi_{tb}=\rho(z)z_t$，且
$z_t=-z/(\sin t\cos t)$、$z_b=z(dr/db)/(\sin r\cos r)$。从 $\Psi_t$ 对 $b$ 再求一次导数有
$\Psi_{tb}/\Psi_t=-m\sin r\cos r\,(dr/db)/(\sin^2t-k^2)$。代入可消去纬球密度与归一化常数，

$$
\frac{\Psi_{tb}^2}{\Psi_{bb}\Psi_t}
=\frac{m k^2\cos^2r}{(\sin^2t-k^2)\sin t\cos t},
\quad
\frac{\Psi_{tt}}{\Psi_t}=\frac{m k^2\cot t}{\sin^2t-k^2},
\quad
\frac{\Psi_{tb}^2/\Psi_{bb}-\Psi_{tt}}{\Psi_t}
=\frac{m k^2}{\sin t\cos t}.
$$

对 $t(q)=F^{-1}(1/q)$，有 $t'=-F^2/F'$，所以
$t''/(t')^2=2F'/F-m\cot t$。积分 $F''(s)=m\cot s\,F'(s)$ 得 $F'/F\ge m\cot t$。故

$$
g_{qq}-\frac{g_{qb}^2}{g_{bb}}
=(t')^2\Psi_t
\left(\frac{2F'}F-m\cot t-\frac{m\sin^2 r}{\sin t\cos t}\right)\ge0 ,
$$

最后用了 $\sin^2r\le\cos^2t$。这证明活跃区 Hessian 半正定。$t\le r$ 时损失为零。接缝处 $\Psi_t,\Psi_b$ 均趋零，包括 $p=3$ 时密度在端点无界的情形。沿任一线段限制，正值区各连通分量内导数非降，接缝处导数为零，所以整体导数非降。外边界由连续性补上。由积分式，$f$ 在同一矩形区域联合凸。

**对加强版另一条证明的核查。** 其坐标是 $y=(1-b)/2$。对 $qH(1/q,y)$ 直接求导得到行列式 $u^2(Q^2-D^2)$。$D\ge0$ 来自边缘尾概率不小于冠内平均，$[F(Q-D)]'\ge0$ 用到 $\cos^2t\ge z/(1+z)$，在该域确实成立。$p=4,t=\pi/2,w=\pi/8$ 时 $D=1/2-w/\pi=3/8$，$Q=1/4$，所以对所有消息直接用 Jensen 会留下实质漏洞。

### 大冠的两种处理

在 $[0,\pi/4]$ 上有 $x\cot x\ge1/2$。对 $\ln\sin x$ 积分得 $\sin(\lambda x)\le\sqrt\lambda\sin x$，$0<\lambda\le1$。所以 $F(\lambda t)/F(t)\le\lambda^{p/2}$，
$\mathbb ET_t\ge pt/(p+2)$。结合第二节，
$f(q_0,b)\ge3/20-b/2$。于是 $t_*<\pi/4$，且

$$
t_*\le(1+2/p)\pi(\delta+\epsilon/2)\le5\pi/192 .
$$

正错误段冠平均严格递增，因为 $\Psi$ 的边缘值严格大于冠平均。若 $\delta>0$，令 $t=t_*,u=F(t),q_*=1/u$，$B=-f_b(q_*,\epsilon)>0$，则

$$
f(q_*,\epsilon)=\delta,\qquad
f_q(q_*,\epsilon)=u(\delta-\Psi(t,\epsilon))<0,\qquad
L(q,b)=\delta+f_q(q_*,\epsilon)(q-q_*)-B(b-\epsilon).
$$

第一变量导数来自对冠内平均的上限求导。第二变量导数可对冠内法线逐个求导，因切掉质量 $\Delta b$ 最多改变 $\Delta b$ 错率，差商有界。$\epsilon=0$ 时取右导数。局部凸性给 $q\ge q_0$ 上 $f\ge L$。其余区域由 $B\le1/2$ 得

$$
f(q,b)\ge\max(0,3/20-b/2)\ge B(3/10-b).
$$

而 $L(q,b)\le L(0,b)=\Psi(t,\epsilon)+B(\epsilon-b)$。只需证 $\Psi(t,\epsilon)/B+\epsilon\le3/10$。以下给出与加强版不同的斜率估计。

仍记 $r=r(\epsilon)$，$z=\tan r/\tan t$，$W=(Y-z)_+$。固定 $Y$，查询的绝对仰角为 $A$，$C=\tan A$ 与 $Y$ 独立，密度为 $2(1+C^2)^{-p/2}/I_p$。这里把两个查询半球反射至同一侧，再把纬球坐标朝向取成出错的方向。符号错误且作答恰要求 $\tan r<C<Y\tan t$。密度非增，故

$$
\Psi(t,\epsilon)\le \frac{2\cos^p r}{I_p}\tan t\,\mathbb E W.
$$

斜率则是冠内法线在拒答带边界的平均错误。条件于 $Y>z$，要求法线极角大于 $\arctan(\tan r/Y)$。因此

$$
B=\mathbb E\!\left[\mathbf1_{\{Y>z\}}
\left(1-\frac{F(\arctan(\tan r/Y))}{F(t)}\right)\right]
\ge\mathbb E[W/Y\,;\,Y>z].
$$

期望中的商只在 $Y>z$ 处取值。末步用 $F(s)/\tan s$ 在 $0<s\le\pi/4$ 非降。事实上，由
$\sin^{m+1} s=(m+1)\int_0^s\cos x\sin^m x\,dx$
得 $F'/F\ge(m+1)\cot s$，而 $(m+1)\cos^2s\ge1$。

Cauchy 不等式给 $(\mathbb E W)^2\le B\mathbb E[YW]$。再把 $(y-z)^2(1-y^2)^{m/2}$ 的导数从 $z$ 积到 $1$，两端均为零，于是

$$
2\mathbb E W
=2\mathbb E[Y^2 W]+m\mathbb E[Y W^2]
\ge p\mathbb E[W^3],\qquad
\frac{\mathbb E W}{B}
\le z+\frac{\mathbb E[W^2]}{\mathbb E W}
\le z+\sqrt{2/p}.
$$

又 $2\cos^p r\tan r/I_p\le2r\cos^m r/I_p\le\epsilon$，$I_p\ge1/\sqrt p$。后一式对 $0\le x\le1/\sqrt p$ 用 $\cos^m x\ge(1-1/(2p))^m\ge1/2$ 对称积分。合并得到

$$
\frac{\Psi(t,\epsilon)}{B}+\epsilon
\le2\epsilon+2\sqrt2\tan t
\le2/64+2\sqrt2\tan(5\pi/192)<0.27.
$$

这就得到全局下支撑。加强版使用 $Q/h$ 的条件矩方法也成立，其常数上界约为 $0.20868$。

### 随机性和平均预算

对每个固定的种子实现，按法线的均匀概率抽取消息片，忽略质量为零的片。私有随机性也先固定，即使把两端随机种子都揭示给分析者，原来的编码和解码映射仍是同一对确定函数。由于查询独立，片内仍为均匀法线与独立均匀查询。均匀随机变量阈值化也能实现任意可测有限输出概率核。对质量倒数 $q$，

$$
\mathbb E[q\mid\text{种子}]=\sum_{i:u_i>0}u_i/u_i\le M.
$$

先在各片内用第二节，再把种子和消息一起平均。用 $\mathbb E b\le\epsilon$ 和两个斜率的符号，得到
$\delta\ge\mathbb E f(q,b)\ge\mathbb E L(q,b)\ge\delta+f_q(q_*,\epsilon)(M-q_*)$，
即 $M\ge q_*$。没有要求同一个种子对所有法线同时达标。$\delta=0$ 时可让正错率预算向零递减。上文只需 $\epsilon\le1/64$ 和 $\delta+\epsilon/2\le1/64$，所以在预算边界也可取这个极限。由连续性与正值段严格递增性 $t_*\downarrow r(\epsilon)=\tau$。

最后，$F'/F\ge m\cot t$ 意味着 $\ln F$ 凹。因 $F(T_{t_*})/F(t_*)$ 均匀，$F(\mathbb ET_{t_*})\ge F(t_*)/e$。而 $\Psi(\mathbb ET_{t_*},\epsilon)\le\delta$ 由凸性得到，故 $F(\tau)\ge F(t_*)/e$。

**只需常数位误差时可截断。** 将每条消息的 $q$ 换成 $\max(q,q_0)$，损失下界变小，均值至多 $M+q_0$。在局部域内直接 Jensen 得 $M\ge1/F(t_*)-q_0$。用 $F(s)\le s^{p-1}$、$F(\pi/4)\ge(1/8)^{p-1}$ 和 $\tau\le\pi/64$ 即得 $M F(\tau)\ge e^{-1}-(\pi/8)^2>0.2136$。面积上界对 $\sin x\le x$ 积分，下界在 $[\pi/8,\pi/4]$ 上用 $\sin x\ge1/4$ 和 $I_p\le\pi$。若篇幅紧，截断已足以给出 $O(1)$ 位精度。保留全局支撑可得到精确的平均冠下界及零错端点。

## 四、分层公共随机上界的复算

设 $k(b)=\sin r(b)$。绝对第一坐标的密度正比于 $(1-k^2)^{(p-3)/2}$，非增，故分位数函数 $k$ 凸且 $k(0)=0$。当 $s\ge1,sb\le1,st\le\pi/2$ 时，$k(sb)\ge sk(b)$ 且 $\sin(sx)\le s\sin x$ 对 $0\le x\le t$ 成立。代入误差积分换元得到

$$
\Psi(st,sb)\le s\Psi(t,b).
$$

这个方向只能直接处理**放大**损失。最初留余量的缩小步骤须另证。取

$$
\lambda=1-\frac1{12p},\qquad
\alpha=1+\frac2p,\qquad
s_j=\lambda\alpha^j,\qquad
\theta_0=\tau_p(\lambda\epsilon,\lambda\delta),\quad
\theta_j=\alpha^j\theta_0 .
$$

这里 $\tau_p$ 表示用括号内预算重算 $\tau$。由 $\cos x\le e^{-x^2/2}$ 得 $I_p\le\sqrt{2\pi/(p-2)}\le5/\sqrt p$。在 $[0,1/\sqrt p]$ 上 $\cos^m x\in[1/2,1]$，故两种初始带宽都在该区间。令 $\beta=1/\lambda$、$c=(1+2(\beta-1))^2$。比较带宽差和原宽度的两个积分，$r(\epsilon)\le\sqrt c\,r(\lambda\epsilon)$，由凹性同样有 $k(\epsilon)\le\sqrt c\,k(\lambda\epsilon)$。因为 $\theta_0\le\pi\lambda a$ 且 $c\theta_0<\pi/4$，有 $\sin(cx)\ge\sqrt c\,\sin x$ 对 $0\le x\le\theta_0$ 成立。故正错率时 $\Psi(c\theta_0,\epsilon)\ge c\lambda\delta\ge\delta$，得到 $\tau\le c\theta_0$。零错率时直接用带宽比较。由正弦凹性及 $(p-1)\ln c\le4(p-1)/(12p-1)<1/3$，

$$
F(\theta_0)\ge c^{-(p-1)}F(\tau)\ge e^{-1/3}F(\tau).
$$

令 $L$ 为首个满足 $s_La\ge1/4$ 的下标。因 $\alpha^p\le e^2<16$，有 $L\ge p+1$。第 $j<L$ 层用公共随机性独立抽 $n_j=\lceil\ln(32)/F(\theta_j)\rceil$ 个均匀中心，各层也独立。发送第一层命中的最小编号，命中指角距至多 $\theta_j$。不重复使用同一编号，解码器因而知道所在层。拒答带按 $s_j\epsilon$ 设置。$\theta_j\le\pi s_j a<\pi/4$，所以缩放公式保证错率 $\le s_j\delta$。全未命中则用一个额外编号，若 $\epsilon\ge a/2$ 全部拒答，否则恒答正。较大的预算乘 $8s_L$ 已至少为一，所以保底的两项损失逐项至多为 $8s_L$ 倍预算，包括其中之一为零时。

对任何固定 $v$，第 $j$ 层全失的概率是 $(1-F(\theta_j))^{n_j}\le1/32$。令 $D$ 为首个命中层，保底时令 $D=L$。独立性给 $\Pr(D\ge j)\le32^{-j}$。用尾和公式，两项预算的共同放大系数的期望至多

$$
\begin{aligned}
\mathbb E[s_D+7s_L\mathbf1_{\{D=L\}}]
&\le\lambda+\frac{2\lambda}{p}\frac{1/32}{1-\alpha/32}
       +7\lambda(\alpha/32)^L\\
&\le1-\frac1{12p}+\frac1{15p}+\frac7{16^{p+1}}<1 .
\end{aligned}
$$

最后一步对 $p=3$ 已成立，$p/16^{p+1}$ 递减。因此没有交换两种损失。若只要求对均匀法线平均达标，可以固定一套中心使**共同系数**对法线的平均值小于一。不能仅凭两项期望各达标就声称可同时固定随机种子。

由第三节的面积缩放，$F(\theta_{j+1})/F(\theta_j)\ge\alpha^{p/2}\ge\sqrt3$，只在两层均存在时使用。计入每层上取整和保底编号，

$$
M F(\tau)\le1+\frac{e^{1/3}(1+\ln32)}{1-1/\sqrt3}
<15.747<16 .
$$

所以 $\log_2(16e)<5.45$，两边各向上取整差至多六位。确定性逐法线覆盖则仍可用加强版的随机选点后补网点法，其密度阶已有先例，见 [Naszódi 定理 2.2](https://arxiv.org/pdf/1404.1691#page=3)。

## 五、有限反例和文献范围

**直接核对。** [Dutta、Ghosh、Moran 的 ITCS 2022 会议版 59:5 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=5)定理 3 要对任意给定的有限点集、所有半空间共用一族外包，要求包含，额外点数按全部点数计。推论 5 的上端点已经给出同样的外包。推论 6 允许任意概率测度，因此也包括有限均匀测度。[59:6 页](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=6)还写出 7.03 的指数常数。固定 $\epsilon$ 令 $p$ 增长时，这三处都要求 $\exp(O(p))$。不涉及可依赖维数的固定维渐近常数。

**用一个固定阈值即可反驳。** 对 $\xi=1/64,\eta=\xi/\sqrt p$，用有限个半径 $\eta/2$ 的球冠覆盖球面。按编号打破距离并列，最近中心格直径 $\le\eta$。设有 $K$ 个正质量格，取 $n=\lceil K/\xi\rceil$。把格质量乘 $n$ 取整，余数按最大的小数部分补齐，每格频率误差至多 $1/n$。在各格选对应数目的互异点，且避开此前点的对跖点。两种格分布的总变差 $\le K/(2n)$，先匹配同格公共质量，再匹配剩余质量，在选中的格内各按自身条件分布抽样。最后把两个变量同时随机反号。于是均匀球面点 $Y$ 与均匀有限点 $Z$ 可以耦合，$\Pr(\angle(Y,Z)>\eta)\le\xi$，有限点集 $X$ 有 $2n$ 个互异点且对跖对称。

避开所有样本分界的法线占满测度。任一这样的半球恰包含一半样本点。只要求每个这种半球的迹能被某个 $|C|\le3|X|/4$ 的集合包含。取该 $C$ 覆盖的法线闭包 $A$，设 $\sigma(A)=F(\theta)>0$。若 $Y$ 到 $A$ 的角距严格小于 $\pi/2-\eta$ 且耦合成功，则 $Z$ 与某条实际被覆盖的法线成锐角，因此 $Z\in C$。故该开邻域的质量至多 $3/4+\xi$。对 $A$ 和邻域补集应用第一节的距离结论，

$$
F(\theta+\pi/2-\eta)\le3/4+\xi.
$$

由 $\mathbb E Y_1^2=1/p$ 和 Markov，$p\ge16$ 时 $F(\pi/2+\arcsin(3/\sqrt p))\ge8/9$。于是 $\theta\le\eta+\arcsin(3/\sqrt p)\le6/\sqrt p$。由 $F(\theta)\le\theta^{p-1}$，覆盖所有达标法线至少需 $(\sqrt p/6)^{p-1}$ 个集合。这里的耦合对每个固定 $C$ 给出确定性质量界，不用随外包数累积失败概率。若只需对相反法线中的一面作保证，最多损失因子二。以 $C$ 的补集和反向法线表述，完全相同的下界适用于 $1/2$-heavy $1/2$-Mnet。

对于 $0<\epsilon\le1/64$，改取 $\xi=\epsilon$，仍用避开分界的法线，则上式右端为 $1/2+2\epsilon$。由第四节赤道带界，$\theta\le\eta+20\epsilon/\sqrt p=21\epsilon/\sqrt p$。这略简化原稿中的常数 41。若要多项式点数的例子，取极大 $\eta/2$ 分离网，$K\le1/F(\eta/4)\le(8\pi\sqrt p/\xi)^{p-1}$，末步在积分后半段用 $\sin x\ge2x/\pi$。按原稿分块，把维数改为 $m_0=\lfloor\ln p/\ln\ln p\rfloor$，取 $g=\lfloor p/m_0\rfloor$ 份正交等大副本。各块法线独立均匀，拼接并归一化得到全局法线。固定全局误差 $1/128$，至少半数块误差不超过 $1/64$ 且全部块均须包含。固定外包的法线组质量至多
$2^g(21/(64\sqrt{m_0}))^{(m_0-1)g/2}$，
总样本量至多 $p^{3/2+o(1)}$，所需位数至少为 $\Omega(p\log\log p)$。这一步没有声称多项式点数下的最优阶。

**冲突的位置。** [长版第 18 页](https://arxiv.org/pdf/2111.10048v1#page=18)将 $M^*(1/2)$ 估计为 $O(2^{5p/2})$，这被固定阈值的例子直接排除。[其第 9 页定理 3.7](https://arxiv.org/pdf/2111.10048v1#page=9)若把底数的 $O(1)$ 理解为对维数也统一，同样受此反例约束。[Mustafa–Ray 定理 3(a)](https://lipn.fr/~mustafa/Research/Papers/macbeath_journal.pdf#page=3)写出的误差阶数本身不保证隐常数能满足这个要求。另有把 VC 维数写成 $p/2$ 的问题，仿射函数在 $p+1$ 个仿射独立点上就能任意插值。修正 VC 维数不足以消除上述矛盾。

[Braverman 等，COLT 2021 定理 3 及随后问题](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5)给出 $(p/\epsilon)^{O(p)}$，并问能否达到普通覆盖的参数。反例给出否定答案，与该上界合起来使最坏有限点集的位数为 $\Theta(p\log(p/\epsilon))$。固定阈值版本还直接否定 [Haghifam 等预印本引理 4.5](https://arxiv.org/pdf/2611.03599#page=29)对一般有限集的统一界，也覆盖其 [算法 3 所用的四分之三缩减条件](https://arxiv.org/pdf/2611.03599#page=30)。这只表明该通用证明工具失效。专门可达的集合、其隐私算法的结论和分布式学习的最优通信量均未在此被推翻。

**版本限制。** [arXiv 版本历史](https://arxiv.org/abs/2111.10048)当前可见 v1。[Ghosh 个人论文表第 24 项](https://sites.google.com/site/homepagearijitghosh/papersbyyear)写明 2026 年已获 *Combinatorics, Probability and Computing* 接收。我按题名、作者、期刊站点、erratum 和 corrigendum 搜索，未取得可核对的期刊修订正文。对尚未核对的版本不作结论。

## 六、哪些结果能承担原创性主张

以下是截至本轮检索的判断，并非首创证明。核查过 halfspace containers、bracketing entropy、Mnets、spherical similarity identification、confidence-rated prediction、abstention、inner product filters 与 spherical rearrangement 等关键词及相关原文。不同来源的错误事件和量词是比较重点。

| 结果 | 最近的可核对先例 | 本轮判断 |
| --- | --- | --- |
| 均匀球面单侧外包下界 | [CapCover Filter，定理 IV.10](https://arxiv.org/pdf/2611.20132#page=7)把存储点数取一、角阈值取 $\pi/2$、条件误报率取 $2\epsilon$，其 $\eta$ 恰为 $1/2+\epsilon$。更早的 [Ingber 等，式 80–81](https://arxiv.org/pdf/1307.6609#page=20)已用球面等周与按消息扩张。 | 公式与证明要点都有先例。连续下界和双端点的直接改写应作为背景。 |
| 有限外包和括号的维数依赖 | [Braverman 等的问题](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5)和第五节各原文。CapCover 中存储的点数与此处查询支持点数不同。 | 有清楚的独立纠错价值。可作为短文，尤其应保留有限等权点、弱化条件和多项式样本反例。仅靠连续单侧公式很难支撑高强度原创性主张。 |
| 中心附近拒答的单方向尾概率 | [Balcan、Broder、Zhang，COLT 2007，引理 6–7](https://www.cs.cmu.edu/~ninamf/papers/active-ls.pdf#page=16)已给单位球体上的带外异号指数尾。[Zhang、Chaudhuri 的问题定义](https://arxiv.org/pdf/1407.2657#page=7)及 [Hanneke 第 23–24 页](https://jmlr.org/papers/volume17/15-655/15-655.pdf#page=23)允许对整片假设共同限制错误、优化拒答。 | 不应宣称首次发现低错率可降低拒答量。$\Psi$ 的局部精确关系可用于解释主定理。 |
| 随机化和双预算消息数 | [Steiner 等定理 5](https://arxiv.org/pdf/1404.5173#page=10)给出相似性检索的有限长度下界。[Pagh、Sivertsen 第 3 页](https://arxiv.org/pdf/1909.10766#page=3)研究两阈值外须可靠区分的输入。[The Cost of Compression，式 13](https://aclanthology.org/2026.findings-aacl.232.pdf#page=15)也把拒答与编码成本关联，针对有限事实和已作答请求中的条件错误。 | 这些原文未给出这里对任意可测消息区域、两种独立预算的统一六位差距。最有分量的候选贡献是平均冠下界、全局支撑和逐法线分层随机上界的组合。适合作为独立理论论文核心，仍需领域同行和新版本文献核查。 |

原稿的量级推导与本界兼容。以 $J=\min(p,1+\ln(a/\delta))$ 记截断对数，零错时取 $J=p$。若 $\delta\ge a/2$ 用 $\pi\delta\le\tau\le\pi a$。其余情形 $k(\epsilon)\asymp a/\sqrt p$，在积分全段以 $\sin s\le t$ 上界、最后半段以 $\sin s\ge t/\pi$ 下界，可分别得 $\Psi(t,\epsilon)\le(t/\pi)e^{-c a^2/t^2}$ 以及 $t\ge20\pi a/\sqrt p$ 时 $\Psi(t,\epsilon)\ge(t/(2\pi))e^{-25\pi^2a^2/t^2}$。结合零错带宽可得 $\tau\asymp a/\sqrt J$，故主项为 $(p-1)\log_2(\sqrt J/a)+O(p)$。这里的 $O(p)$ 来自把球冠公式化简成初等量级。保留球冠才有绝对常数位精度。

原稿第五节的非均匀扩展也未发现反例。无偏舍入在固定查询上的独立区间长度平方和为至多 $\rho^2/p$，网格球壳体积保留 $p-1$ 的指数，给定分布后可用两次 Markov 和并界选定一个码字。关键前提是查询与舍入随机性在给定法线和查询分布后独立，且真实边界附近有质量上界。这个扩展可作为适用性补充。它没有给出指定有限目录下的匹配下界。

## 七、独立数值复验

[脚本](geometry_check.py) SHA-256 前 12 位 `4cfe9aaeaa27`，`uv.lock` 为 `fbc425c3b208`，仓库基准 `342c9a6`。只用合成参数，无外部样本、训练或数据切分。Python 3.12.16、NumPy 2.5.5、SciPy 1.18.1。在仓库根目录运行

```sh
ulimit -v 2097152
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset -c 18 uv run --locked --offline python -W error agents/collaborative-memory/collective/geometry_check.py
```

独立计算从法线极角 $s$ 和查询绝对仰角 $x$ 出发，使用

$$
f(1/F(t),b)
=\frac{2}{F(t)I_p^2}
\int_{r(b)}^t\sin^m s
\int_{r(b)}^s\cos^m x\,
h(\tan x/\tan s)\,dx\,ds
$$

适用于 $r(b)<t\le\pi/2$。大于半球时用南极补冠和反号关系。每一维用 56 点 Gauss–Legendre，端点用平方变量替换。边缘误差用里面一重积分。由这组数值直接做二阶中心差分并用步长 $0.004,0.002$ 外推。各层命中概率用二项独立性计算。固定法线下首个命中的中心在命中冠内均匀，故对应层的条件错率正是冠内平均。这样能计算该随机码在均匀查询下的平均风险，不需生成海量中心。

- $p=3,4,6,11,24,40$，$t=0.013,0.3,0.78$，$z=0.12,0.38,0.6$。平均冠和边缘损失各 54 个 Hessian 均正定。以解析矩阵最大绝对元素为分母，最大元素误差分别为 $1.791\times10^{-8}$ 和 $1.370\times10^{-8}$。四维大冠反例在脚本缩放坐标下行列式为 $-4.851971\times10^{-5}$。
- 同六个维数，$a\in\{1/64,1/4096\}$，$\delta/a\in\{0,1/9,3/4,1,2^{-3p}\}$。48 个正错率切点，共 3,024 次比较，切平面最大正超出量 $1.908\times10^{-17}$。用 112 点复算两个根的误差，最大相对残差 $1.865\times10^{-12}$。
- 共 60 套码、2,305 层。最大的 $M F(\tau)$ 为 5.729073，最大的 $F(t_*)/F(\tau)$ 为 2.684232。正预算下拒答和错误分别最多消耗预算的 0.9995288 和 0.9745406，零预算按零单独检查。

这是浮点查错记录。对巨大中心数的上取整，双精度不会保留每个整数单位。严格取整、所有维数和极小预算的保证均由解析证明给出。
