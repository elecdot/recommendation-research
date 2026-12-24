# 同一件的独立标签要读多少次才保得住混合物的差异？

2026-12-25 · 独立审查 · [被审稿](repeat-note.md) SHA-256 前缀 `b243c0f07ba8`，98 行 · [原问题](../README.md) · 本地基线 `6e66108`

## 判断

**所列三个主张在固定 $m\ge2$、$r\ge1$ 时通过证明审查。若独立成稿，建议大修。** 最值得保留的是同一套 $n$ 个概率向量要同时应付所有混合方向，允许 $r$ 随 $n$ 增长，在部分可辨区内得到 $-\log\beta_T\asymp_m d^2/T$。秩门槛、单个标签序列的信道和多项式谱都有直接先例。只报常数稳定性的阶，也容易由经典编码界的短推导得到。论文需要把贡献和这些已知结果分清。

审查中得到四项可独立复核的补充。

* **改用 KL、平方 Hellinger 或卡方散度会改变可行性。** 当有 $2k$ 个符号、恰有 $\binom{2k}k$ 件时，后三种准则共同需要 $k\log k+O_m(k)$ 次才保留一半，TV 只需 $\Theta_m(k)$ 次。多放一件，后三种准则就永远不能保证正比例。文末还给出接近最大目录时的二阶项。这一方向的文献覆盖比原问题窄。
* **新增独立重放实验。** 若能在已知表上重放黑箱策略并知道基准末位身份律，$d\le T\le c_m S$ 时，检验身份律是否改变至少 $\varepsilon$ 的样本数为 $\sqrt n\exp(\Theta_m(d^2/T))/\varepsilon^2$，估计该律则把 $\sqrt n$ 换成 $n$。这一结论需要额外观察权限，下文给出构造和下界。
* **未覆盖的起始区间确实改变规律。** 对 $d_0\le T<d$，我得到 $-\log\beta_T\asymp_m d+\log n$。其中 $\log n$ 不能删，即使 $m=2$、$T=1$ 也会主导。下文先给短反例和上界，再给一般下界的较长证明。后者是新推导，建议单独再审。
* **当 $r\le C_*d$ 时可固定一个设计。** 同一组点能同时给出稿件中所有 $T\ge d$ 的构造性保证。未证明 $r/d$ 任意大时也能同时实现两种保证。

本报告只讨论可设计、条件独立、策略不可见的标签，且比较的是概率律。若一次抽签后把结果抄写 $T$ 次，则任意两个混合物的 TV 都与只读一次相同。若记录员本就能保留身份，则直接保留身份无失真。把问题用于实际审核，需要说明为何允许独立标记却不能保留身份，如何估计两个记录律，以及每个标签、每个样本的成本。单看 $\beta_T$ 推不出用户数、隐私保证或推荐收益。

## 逐步审查

**从策略到矩阵。** 令 $P$ 的第 $i$ 列为计数分布 $P_{p_i,T}$。给定计数，所有顺序等可能，故两个方向都有随机后处理，TV 相同。对每个报告值 $a$，投影到末位报告和标签给出 $Pq_{C_a}$（在类外把 $q$ 置零），其中 $q$ 是末位身份差。报告精确匹配保证每类分别平衡。缺值时 $q=0$ 依赖[末步定理](../matched/onset.tex)，不能仅由最后一项报告同分布推出。全值时每类至多 $N=n-m+1$ 件，故 $\eta\ge\frac12\sum_a\|Pq_{C_a}\|_1\ge\beta_T(p)\|q\|_1/2$。反过来把最差支撑放进一类，归一化方向 $\gamma$ 取 $q=4\gamma/(m+1)$ 即饱和[单表预算](../matched/marginal.tex)。按[等分实现](../matched/referee-tags2.md)把同一循环分到 $m!$ 个有序互异前缀，每行有符号投影恰为 $q/m!$，完整前缀不增加 TV。因而最差比值甚至可要求原身份 TV 恰为 $2/(m+1)$。这是选表及两条自由策略的存在结论，固定基准时未证明。

**秩。** 齐次次数 $T$ 的单项式在 $\sum x_i=1$ 上线性无关，因可沿正射线缩放到开正锥。指定 $N$ 列可取满秩，秩亏是若干子式同时为零的真代数集。有限个支撑取交成立。列和为一使一切依赖自动零和。给定设计时最小比值是紧集上的连续函数最小值，优化设计也达到最大值。删去末次读数证明单调性。应写明 $T$ 为非负整数，$m$ 是报告长度，二者不同。

**投影上界。** $d_0\le T$ 给 $d\le d_0+m-1\le mT$。若 $T\le c_m S$，则 $k\le mc_m d$。取 $mc_m<1$，必有 $k=r$，并可使 $d$ 足够大以使用取整估计。$B(r,L)/B(r,d-1)\le(L+1)/d$ 来自第一乘积因子，取 $L=\lfloor d/(8m)\rfloor$ 足以留一半维数。$Q=Q^*=Q^2$，故 $\mathbb E\|Qu\|_1\gtrsim\sum_i\sqrt{Q_{ii}}\ge\operatorname{tr}Q$。比较期望之比时，$Qu=0$ 的符号向量两端同时为零。令 $K$ 表示在选定 $N$ 点上的核矩阵，则原稿省略的换算是

$$
 \beta_T(p)^2\lesssim N^{-2}\sum_s\frac{v_s^\top Qv_s}{\nu_s}
 =N^{-2}\operatorname{tr}(QK)
 =N^{-2}\sum_{a>L}\lambda_a\sum_j\|Q(\phi_{aj}(p_i))_{i=1}^N\|_2^2 .
$$

这里 $\phi_{aj}$ 是第 $a$ 层实正交归一基。最后取遍所有设计才得到 $\beta_T$ 的界。$Q$ 消去低次层，无须抽样点服从参考先验。自伴条件期望算子等同于下节列出的加权 Bernstein–Durrmeyer 算子。后验的上升阶乘和计数的下降阶乘给出正确的商空间系数。$\log(1+1/T)\ge1/(2T)$ 加上 $\sum_{j<a}j/T$ 足以得到稿中谱界。两个变量分别是多项式，故 $L^2$ 等式在边界点仍成立。

**分块。** 稿件第 54 行的球谐论断成立，也可直接省去。$A\le a<2A$ 的整组基函数提升到球面后已经互相正交，乘 $\|w\|_2^2$ 的适当幂统一次数 $4A$。于是对角和至多为包含空间投影核的对角值。因旋转不变和球面测度归一，该值恰为维数 $B(r,4A)$。齐次多项式限制到球面是单射。再用 $B(r,4A)/B(r,d-1)\le(1+4A/d)^r$ 及 $N>B(r,d-1)/m$。记 $u=d^2/T$，第 $j$ 块对数上界为 $-c_m'4^j u+C_m(j+1)r+O_m(1)$，取 $u\ge r/c_m$ 即可吸收并求和。这里调小 $c_m$ 还保证右端小于 $1/2$。不可把全部层的单层粗界直接相加。

**三种设计。** 格点插值的齐次化逐系数由正上升阶乘支配，求和为 $[z^d]\,(1-z\sum x_i)^{-d}$，确实给出 $\binom{2d-1}{d}<4^d$。大字母表下坏交集概率至多 $(8d/(r+1))^{2d}$，而 $B(r,d)\le(e(1+r/d))^d$，所以可取固定且充分大的 $C_*$。$T$ 次少于或恰等于 $2d$ 种符号的概率至多 $2^{4d-T}$。任何最大错误率 $\delta$ 的解码给 $\|P\gamma\|_1\ge(1-2\delta)\|\gamma\|_1$。小字母表时，反射至多 $2^{r+1}$ 倍，帽体积常数可吸收它。角距 $a$ 给弦距至少 $2a/\pi$。平方根经验向量的均方误差甚至至多 $(|\operatorname{supp}p|-1)/T$。用 Markov 不等式即得常数保证。

**球面逼近与 Bernstein 系数。** 最近中心的符号在半径 $a/3$ 内恒定，因为逐坐标取绝对值不增角距。核是 Fejér 核的常数倍再取 $2r$ 次幂。内外积分的 $1/r$ 消去，尾比为 $(C/(Ja))^{3r}$ 量级的上界。卷积中的符号不变性可通过对代表多项式做符号平均实现，故次数减半。选择稿中 $C_0$ 时须在 $J$ 隐含常数之后取定，确保 $T\ge4L$。

复平方根的实虚部正交，因为 $\sum y_i=1$。相关 Laurent 多项式乘 $z^{2L}$ 后在单位圆盘全纯，$z=e^{-t}$ 得到正确增长界。$V=0$ 由齐次多项式连续延拓，$V>0$ 时取 $w=\sqrt{1-V^2}$，有 $(T/2-L)\log V+L\log(1+w)\le-Tw^2/8+Lw\le2L^2/T$。为避免零半径取系数时直接限制到 $\alpha_i>0$ 的面。$s=\lfloor T/4\rfloor\ge T/8$ 在 $T\ge4$ 成立，常数多项式可另列。傅里叶正交、Poisson 条件化和 Stirling 比较均正确，代价是 $e^{O(r)}$。只有在适用范围内 $r\le d^2/T$ 才能吸收该项。取符号为 $\operatorname{sgn}\gamma_i$ 后，计数得分的有符号期望至少 $1/2$，经最大系数归一化即可。

## 直接先例与量词

| 先例 | 复核后的边界 |
| --- | --- |
| [Kleinberg 与 Sandler，STOC 2004，定义 2](https://www.cs.cornell.edu/home/kleinber/stoc04-mixture.pdf)、[Arora 等，ICML 2016，假设 5.2](https://proceedings.mlr.press/v48/arorab16.pdf#page=6)、[Golowich、Moitra 与 Rohatgi，假设 1.1](https://arxiv.org/pdf/2201.04735#page=3) | 协同过滤已有一范数独立系数，主题模型已有稀疏支撑条件数，POMDP 已有两个输入分布上一范数比。稿件给定 $p$ 的对象就是逐支撑取后一系数。若前两者允许非零和方向，记其受限最小增益为 $a$，则 $a\le\beta_T(p)\le3a$。取达界向量，减去坐标和乘支撑中任意一个单位向量，代价至多 $a$。当 $a<1/3$ 时比值至多 $2a/(1-a)$，其余情形用一。|
| [Allman、Matias、Rhodes，2009，第 25–26 页](https://arxiv.org/pdf/0809.5032#page=25)、[Vandermeulen 与 Saitenmacher，引理 5.2](https://arxiv.org/pdf/2207.11164#page=7) | 前者在隐状态转移取恒等的证明中，正是用重复同一行的张量幂、素数和 Vandermonde 得到 $\binom{r+T}{T}$ 阈值。后者对任一 $k$ 列独立给出幂后至少 $\min(n,T(k-1)+1)$ 列独立。分组样本下未知混合分量可辨识的 $2s-1$ 阈值涉及两套至多 $s$ 分量的模型。稿件设计并知道同一本字典，限制差的总支撑，量词不同。|
| [Ditzian，1995，式 (1.5)、(2.4) 及条目 N](https://www.acta.hu/download.phtml?id=2283#page=6)、[Lee 与 Kennedy，2026，第 7–9 页](https://arxiv.org/pdf/2610.04135#page=7)、[Zhi Zhang 与 Amini，2026，命题 5.7](https://arxiv.org/pdf/2610.21363#page=25) | Ditzian 取 Jacobi 指数全为 $-1/2$，维数 $r$，次数 $T$，就是本文算子与全部特征值。后两份预印本已在二项混合中把同类谱用于平滑密度的逐点估计、集成学习及系数均方稳定性。这里需从任意原子字典产生零和的一范数方向，且控制随维数增长的投影核。 |
| [Baran，2018，定理 2.1](https://www.journals.anstar.edu.pl/index.php/sti/en/article/download/238/279#page=4)、[Vinayak 等，2019，引理 4.4](https://arxiv.org/pdf/1902.04553#page=12)、[Jiahao Zhang、Wen、Chen，2026，引理 A.1](https://arxiv.org/pdf/2612.08876#page=13) | Baran 已给复齐次多项式在单纯形上的精确增长函数。Vinayak 等对单个移位 Chebyshev 多项式升阶给 $(T+1)e^{L^2/T}$，后一份预印本以同类 Cauchy 取系数及配方得到 $4e^{2L^2/T}$，$L\le T/2$。稿件的一元特例也可把后者的复界改为区间增长界直接得到。最有辨识度的是多元任意有界多项式和计数分布最大点概率比较的 $e^{O(r)}$ 损耗。 |
| [Li 与 Tan，2026，定理 3.1](https://arxiv.org/pdf/2610.14535#page=5) | 同在单纯形升阶，其正系数证书用原阶最大绝对 Bernstein 系数与正下界之比，且固定维数。稿中仅用函数上确界，允许原系数很大、函数变号。 |
| [Tang，ISIT 2025，式 (1)、定理 1–2](https://web.mit.edu/jstang/www/papers/multinomial_isit2025.pdf#page=3)、[Baniasadi 等，2026，式 (4)、定理 2](https://arxiv.org/pdf/2612.21294#page=3) | 输入与计数信道相同。两篇优化输入先验的互信息，涉及散度装填、Jeffreys 混合和归一化最大似然。即使最优互信息很大，也不直接下界任意两个混合分布的 TV 比。下节说明其中的最大似然和确已足够解释常数门槛的必要性。 |

以上是针对原文的有限检索，另查过多元 Bernstein 升阶、混合权重恢复、删列后满秩及稳定性。未找到直接给出本稿全维数区间的最优混合方向 TV 指数界或下文缺列区间量级的论文。不能据此宣称首创。尤其应继续排查多元逼近及数值线性代数中对固定余维插值的结果。

## 为什么仅有常数门槛还不够

下式是对上述 [NML 归一化常数](https://arxiv.org/pdf/2612.21294#page=3) 的直接应用。在任意 $N$ 列上取均匀随机等量正负号，$N$ 为奇数时随机留一列为零。记 $N'=2\lfloor N/2\rfloor$，则符号向量恰为零和、一范数 $N'$，不同分量的协方差非正。令 $M(s)=\max_xP_{x,T}(s)$，对行先用二阶矩再用 Cauchy–Schwarz，

$$
 \beta_T(p)\le\frac1{N'}\sum_s\Big(\sum_{i\le N}P_{p_i,T}(s)^2\Big)^{1/2}
 \le\frac{\sqrt{N\sum_s M(s)}}{N'}.
$$

直接和 Jeffreys 预测概率比较。设 $a=(r+1)/2$，则对 $T\ge1$，

$$
 \frac{M(s)}{\nu_s}
 =\frac{\Gamma(T+a)}{\Gamma(a)T^T}\prod_j\frac{\Gamma(1/2)s_j^{s_j}}{\Gamma(s_j+1/2)}
 \le C^{r+1}\frac{e^T\Gamma(T+a)}{T^T\Gamma(a)}
 \le C_1^r(1+T/r)^{r/2}.
$$

零项用 $0^0=1$。最后一步用 Stirling 和 $(1+a/T)^T\le e^a$。于是常数增益要求 $N\le C_2^r(1+T/r)^{r/2}$。当 $d/r$ 足够大时，$N\ge B(r,d-1)/m\ge (d/r)^r/m$ 给 $T\gtrsim_m d^2/r$。其余范围由 $T\ge d_0\ge d/m$ 结束。这个短证在 $T\ll d^2/r$ 时只产生关于 $r\log(1+d^2/(rT))$ 的指数损失，解释了为何还要做高次谱截断。

## 一个可同时使用的中小字母表设计

固定 $r\le C_*d$，记 $D=B(r,d)$。在球面闭正卦限上选 **全部** $D$ 个点，使两两角距至少 $a=c\min(1,r/d)$，在此约束下最大化平方坐标的次数 $d$ 插值行列式绝对值。这里 $c$ 是充分小的常数。稿件的帽体积论证对 $D$ 同样成立，可保证有严格分离的开集，行列式在其上无法恒为零，故最大绝对值为正。任留 $n$ 点即可沿用原稿最近中心和球面卷积的全部保证。

还需验证 $T=d$ 附近。令 $L_i$ 为对应基数插值多项式。用另一点替换第 $i$ 点时行列式比为 $L_i$，故 $|L_i(w_0^2,\ldots,w_r^2)|\le1$，除非 $w$ 落在其他点或其符号反射的半径 $a$ 帽中。取 $c$ 更小使并集球面概率至多 $\epsilon^r$，$\epsilon$ 为充分小的绝对常数。

固定任意 $w_*$。在以它为极点的球坐标中，$\theta\in[\pi/4,3\pi/4]$ 的体积元至少 $(1/\sqrt2)^{r-1}d\theta/\pi$ 乘其余方向上的均匀概率。因此有一条过 $w_*$ 的大圆，在此角区间内好集长度至少一。沿大圆限制得到次数至多 $2d$ 的三角多项式，乘 $z^{2d}$ 后是次数至多 $4d$ 的普通多项式。在好集上取 $4d+1$ 个角距至少 $c'/d$ 的点，按顺序做 Lagrange 插值。第 $j$ 个分母至少 $(c''/d)^{4d}j!(4d-j)!$，分子至多 $2^{4d}$，求和得 $|L_i(w_*^2)|\le e^{Cd}$。这里 $w_*^2$ 表示逐项平方。

因 $D\le2^{r+d}\le e^{C'd}$，任意符号插值的单纯形上确界至多 $e^{C''d}$。把插值多项式在普通分母 $d$ 格点的值代回稿件的 $4^d$ 插值界，得到次数 $d$ 的最大 Bernstein 系数至多 $e^{C'''d}$。这就同时给出小 $T$ 保证。此处是存在性论证，没有估计求行列式极值的复杂度。

## 新推导　计数维数比字典少常数个时

**命题。** 固定 $m\ge2$。当 $d_0\le T<d$ 时存在只依赖 $m$ 的正数 $c_m,C_m$ 使

$$
 e^{-C_m(d+\log n)}\le\beta_T\le e^{-c_m(d+\log n)}. \tag{1}
$$

### 短上界与反例

此时计数行数 $D=B(r,T)$ 满足 $N\le D<n$。取一范数一的完整零方向 $v$，去掉绝对值最小的 $m-1$ 项，其总绝对质量 $\delta\le(m-1)/n$。在剩余某坐标调回零和，总代价至多 $2\delta$，故 $n>2(m-1)$ 时

$$
 \beta_T\le\frac{2(m-1)}{n-2(m-1)}.
$$

若 $T\le c_m' S$，再用被审稿的指数上界和 $T<d$。否则 $r\gtrsim_m d$，从 $n>B(r,d-1)$ 得 $\log n\gtrsim_m d$。有限小 $n$ 用紧性和 $\beta_T<1$ 调常数，后者因为 $n>D\ge r+1$ 迫使至少两列共用一个符号。

特别取 $m=2,n=r+2,T=1$。此时 $d=2$，却有 $\beta_1=O(1/n)$。字典取 $r+1$ 个顶点再加均匀向量，其增益恰为 $1/(r+1)$。设 $D=r+1$，若用了均匀列且其权为 $b$，则必少一个顶点。按剩余顶点先用反三角不等式，再把缺失坐标的 $|b|/D$ 加回，得输出至少 $1-2|b|+2|b|/D\ge1/D$。均匀列对其余 $D-1$ 个顶点的等权混合达到该值。因而原稿的 $e^{-Cd^2/T}$ 不能直接向左延伸。这里没有断言该字典为精确最优。

### 下界的思路与一个可先用的特例

写 $t=T,\ q=n-D\in[1,m-1],\ H=t+\log D$。由于 $t\le d\le t+m-1$ 和 $D\ge n/m$，$H\asymp_m d+\log n$。以下常数可依赖固定的 $q$。目标是构造 $D+q$ 个点，使任意 $D$ 列组成的矩阵之逆的一范数至多 $e^{CH}$，这样任何 $N\le D$ 列都合格。

从一组向内平移缩放的规则格点开始。用变换坐标 $x$，$\sum_{i=0}^r x_i=t$，实际概率是

$$
 p_i=\frac{x_i+\tau_i}{t+\sum_j\tau_j},\qquad
 \tau_0=1,\quad \tau_i=\min(1,t/r)\ \ (i\ge1).
$$

基准点 $x=\alpha$ 遍历总和为 $t$ 的非负整数向量。以基数多项式 $L_\alpha(x)=\prod_i\binom{x_i}{\alpha_i}$ 为坐标，定义列 $L(x)=(L_\alpha(x))_\alpha$。该坐标系从原计数概率向量经线性变换得到，变换的一范数至多 $e^{Ct}$。事实上以 $s=\sum p_i$ 齐次化，每个下降因子由 $(t+\sum\tau)p_i+(\tau_i+j)s$ 逐系数支配。对 $\alpha$ 求和并用上升阶乘卷积得到 $\binom{2t+2\sum\tau-1}{t}s^t$。

再加 $q$ 点，令 $s_j=j/(2q+2)$，$j=1,\ldots,q$，$\ell=t+\sum_{i\ge2}\tau_i/2$，取

$$
 x_0=-s_j,\qquad x_1=\ell+s_j,\qquad x_i=-\tau_i/2\quad(i\ge2).
$$

所得矩阵是 $[I\mid E]$。每个 $|E_{\alpha j}|$ 都在 $e^{-CH}$ 和 $e^{CH}$ 之间。上界已证。下界用 $\binom{\ell+s_j}{b}\ge1$ 对 $0\le b\le t$，以及 $|\binom{-u}{b}|\ge u/b$ 对 $b\ge1,u>0$。各非零分母的对数和至多 $t$，$\tau_i$ 的损失至多 $t\log\max(1,r/t)\le\log D$。

**若 $q=1$，至此已经足够。** 任意删除一列，消元后只需对一个非零标量求逆。若 $q>1$，把 $E$ 中任意小方阵都当作非奇异是错误的。例如 $r\ge3$，两行有相同的 $\alpha_0,\alpha_1$ 就成比例。下面用微扰解决这个问题。

### 有限次数多项式的小值概率

以下基本引理便于统一控制所有子集。若 $R\le e^{CH}$ 个变量的实多项式次数至多固定的 $b$，某个单项式系数绝对值至少 $a$，则对每个固定 $A>0$，存在 $C'=C'(A,b,C)$，使独立均匀 $[-1,1]$ 变量下

$$
 \Pr\{|F|<a e^{-C'H}\}\le e^{-AH}. \tag{2}
$$

证明时令 $M=\binom{R+b}b$。取总次数 $j$ 最大且系数至少 $a(2M)^{-j}$ 的单项式。固定该单项式支撑外的一切变量，留下至多 $b$ 个变量。此系数至多被高次项污染其一半。单变量次数至多 $b$ 时，若绝对值不超过 $u$ 的集合占比 $\delta>0$，可取 $b+1$ 个间距至少 $c_b\delta$ 的点，插值得每个系数至多 $C_b u\delta^{-b}$。多变量时对指定系数逐变量归纳。把首变量某次幂的系数视作其余变量的多项式，若它含绝对值至少 $v$ 的系数，先估计该多项式小于 $\sqrt{uv}$ 的概率，再条件于其余变量对首变量用一元界。得到常数乘 $(u/v)^{c_b}$，其中 $c_b>0$，足以推出 (2)。常数多项式直接处理。

若 $t$ 本身由 $q$ 控制，另取任意 $q$ 个补点，每点先在 $[0,1]^{r+1}$ 独立均匀取坐标再归一化。对任意 $h\le q$ 个补点和 $h$ 个缺失格点，把补点列乘各自归一化分母的 $t$ 次幂。相应 $h$ 阶子式变成次数至多 $ht$ 的多项式，其在补点恰等于缺失格点概率时绝对值为一。单项式至多 $e^{CH}$ 项，故有系数至少 $e^{-CH}$。把区间仿射变为 $[-1,1]$ 后同理。由 (2) 及并合界，可令所有子式同时至少 $e^{-C'H}$。还原列时每个分母至多 $(r+1)^t\le e^{C''H}$，仍符合要求。以下只需处理 $t\ge 2b_0$，其中 $b_0=(2q+2)^2$。

### 格点附近的低阶系数

在变换坐标中，格点 $\beta$ 可作扰动 $x=\beta+z$，其中 $z_1,\ldots,z_r$ 自由，$z_0=-\sum_{i\ge1}z_i$。把 $L_\alpha(\beta+z)$ 写为这些自由变量的多项式。所有 $\alpha$ 的绝对系数总和至多 $\binom{2t+2r-1}t\le e^{CH}$。这是把第零坐标中的变量绝对系数和估为 $r$，其余估为一，再用上升阶乘卷积。这里及下文的指数常数均与 $r,t$ 无关。

固定 $h\le q$ 个缺失格点 $M$，$h$ 个补点 $J$，以及由至多 $q$ 个已使用格点构成的禁集 $U$，不妨令 $M\cap U=\emptyset$。给定单位向量 $y,v\in\mathbb R^h$，设 $f(x)=y^\top L_M(x)$。以下性质是关键。存在 $\beta\notin M\cup U$ 使

$$
 |E_{\beta,J}v|\ge e^{-CH},\qquad
 \max_{1\le|\eta|\le b}|[z^\eta]f(\beta+z)|\ge e^{-CH}, \tag{3}
$$

其中 $b$ 只依赖 $q$。

先按绝对值排序 $y$，在首个相邻比低于 $e^{-KH}$ 处截断，得到保留集合 $M'$。若无此位置则全保留。最小保留幅度 $u\ge e^{-KqH}/\sqrt q$，被舍弃幅度均至多 $ue^{-KH}$。下面对保留部分找一组 $h$ 个格点，它们的零号坐标是连续整数，每点都有非恒定系数至少 $ue^{-C_0H}$，$C_0$ 独立于 $K$。由绝对系数和界，取足够大的 $K$ 后舍弃部分不影响结论。

1. 若某个 $i\ge1$ 使 $a=\max_{\alpha\in M'}(\alpha_0+\alpha_i)\ge b_0$，固定一个达到最大值的 $\alpha$，保持 $0,i$ 两坐标之外的数值等于这个 $\alpha$。任何能在此直线上存活的项，其外部指标逐个不超过固定值，故由最大性知外部指标完全相同。保留部分是直线坐标 $w=x_0$ 上次数至多 $a$ 的多项式 $g$，在 $0,\ldots,a$ 中只在至多 $q$ 个位置 $F$ 非零，非零值绝对值至少 $u$。去掉 $M\cup U$ 至多 $2q$ 个禁点，有连续 $h$ 点可用。

   对每个可用点 $l$，写 $g=R V$，$R(w)=\prod_{j\in\{0,\ldots,a\}\setminus F}(w-j)/a!$，则 $\deg V\le |F|-1$。在 $j\in F$ 有 $|R(j)|\le1$，故 $V$ 在 $l$ 展开的某个系数至少 $u/(q(1+a)^q)$。又 $|R'(l)|\ge2^{-a}(1+a)^{-q}$，由 $l!(a-l)!/a!$ 除去至多 $q$ 个距离得到。$R(l+w)$ 的绝对系数总和至多 $(a+1)^2$。依次从一次到 $|F|$ 次比较 $g=RV$ 的系数，这是对角为 $R'(l)$ 的三角方程，故 $g(l+w)$ 至少一个对应系数不小于 $ue^{-C_0H}$。该方向就是自由坐标 $i$ 的正负变化。
2. 否则所有保留项的每个指标都小于 $b_0$。取任一保留项 $\alpha$，选包含 $0$、不含 $1$ 的坐标集 $I$，使 $\sum_{i\in I}\alpha_i$ 在 $[b_0,2b_0]$ 中且 $|I|\le b_0+1$。这可从零号坐标开始逐次添加非零坐标做到，因为 $t\ge2b_0$。固定 $I$ 外指标等于 $\alpha$ 的相应值，保留部分在此截面次数至多 $b=b_0(b_0+1)$。截面含 $\alpha$，其函数值绝对值至少 $u$。零号坐标从零到该截面总质量各选一个整点，删去禁点后仍有连续 $h$ 个零号坐标。由在各点的 Taylor 展开回代 $\alpha$，位移、维数和次数都有只依赖 $q$ 的上界，故每点至少一个系数绝对值大于等于 $c_q u$。常数项为零，因为所选点不属于 $M$。

只剩检查这 $h$ 个点给出的 $E_{\beta,J}$ 行合起来的最小奇异值至少 $e^{-CH}$。当其一号坐标固定时，逐行逐列去掉非零因子，剩下的是 $h$ 个连续次数的上升阶乘 $(s_j)^{\overline l}$。更明确地，若起始次数为 $l_0$，除去首个次数的公共列因子及各行的阶乘比，得到 $(s_j+l_0)^{\overline u}$，$0\le u<h$。这是首一多项式的 Vandermonde 行列式。取出的因子中，取自其余坐标的组合数乘积和初始二项式均至少 $e^{-CH}$，相邻固定个数阶乘之比仅损失 $(1+t)^{O_q(1)}$。

当第一种情形的 $i=1$ 时，行随 $l$ 变化的因子是 $\binom{-s_j}l\binom{\ell+s_j}{a-l}$。同样取出起始次数的部分，令 $w_j=s_j+l_0$，$c=\ell-a+1\ge1$，余下除行常数外为 $w_j^{\overline u}/(w_j+c)^{\overline u}$。每列乘 $(w_j+c)^{\overline{h-1}}$，得到次数至多 $h-1$ 的

$$
 R_u(w)=w^{\overline u}(w+c+u)^{\overline{h-1-u}}.
$$

在 $0,-1,\ldots,-(h-1)$ 处计算为三角阵，对角项 $(-1)^u u! c^{\overline{h-1-u}}$。除以该等距点组的 Vandermonde 行列式，知系数矩阵行列式绝对值至少一。换到 $w_j$ 仍有只依赖 $q$ 的正下界，因为不同 $s_j$ 间距至少 $1/(2q+2)$。各行常数含 $(a-l_0)^{\underline u}/(l_0+1)^{\overline u}$，分母和所乘列因子均至多 $(C(1+t))^{O_q(1)}$。综上子式至少 $e^{-CH}$，由上界和伴随矩阵公式即得最小奇异值界，故其中一行满足 (3)。

### 依次提高有限个奇异值

令 $W$ 的各列是格点受扰后的 $L$ 列。若自由扰动绝对值不超过 $\epsilon=e^{-K_1H}$，取 $K_1$ 足够大，则仍给正概率，且 $W$ 及其逆与单位阵的算子范数距离均至多 $e^{CH}\epsilon$。可令 $|\det W|\in[1/2,2]$，因为 $D\le e^H$。把 $L,E$ 改成 $\widetilde L=W^{-1}L,\widetilde E=W^{-1}E$，(3) 在未扰动格点上依然成立，取稍小的右端即可。这是绝对系数和界的直接结果，$K_1$ 在 (3) 的常数确定后取定。

暂只固定一个 $M,J$。考察 $B=\widetilde E_{M,J}$。选择 $\beta$ 为尚未动过的基准列，在该列作扰动 $z$。置 $w=\widetilde L(\beta+z)-e_\beta$，则更新前后的矩阵满足

$$
 B'=B-\frac{w_M\widetilde E_{\beta,J}}{1+w_\beta}. \tag{4}
$$

由列替换的秩一逆公式得到。基准坐标中的 $w$ 没有常数项。假设当前已有前 $k$ 个奇异值至少 $\epsilon^a$，初始 $k=0,a=0$。取第 $k+1$ 对左右奇异向量 $y,v$，由 (3) 选 $\beta$。在半径 $\rho=\epsilon^{a+2}$ 内可选扰动使

$$
 |y^\top w_M|\ge e^{-CH}\rho^b .
$$

确实，保留到次数 $b$，令 $z=\rho Z$，则有系数至少 $e^{-CH}\rho^b$。把该单项式支撑外的变量置零，在剩下至多 $b$ 个变量的单位立方体上有限维插值即可取得这个量级。高次项至多 $e^{CH}\rho^{b+1}$，已可忽略。于是 (4) 在这对向量上的改变量绝对值至少 $l=e^{-CH}\rho^b$，这里允许扩大 $C$。

若原第 $k+1$ 个奇异值已至少 $l/4$，直接保留它。否则按 (4) 更新。投影到更新前的前 $k+1$ 对奇异向量上，取行列式并除以原前 $k$ 个奇异值之积。对角阵加秩一矩阵的展开恰为

$$
 \sigma_{k+1}\left(1+\sum_{i=1}^k\Delta_{ii}/\sigma_i\right)+\Delta_{k+1,k+1},
$$

其中 $\Delta$ 是同一坐标下的改变量。括号中偏离一的量至多 $q e^{CH}\rho/\epsilon^a<1/2$，所以结果绝对值至少 $l/2$。因 $\|B'\|_2\le e^{CH}$，前 $k+1$ 个奇异值均至少 $e^{-CH}\epsilon^{ka}\rho^b$。两种情形中取新指数 $ka+(a+2)b+2$ 即可，必要时增大固定 $K_1$。最多 $q$ 步后有 $|\det B|\ge\epsilon^{A_q}$，$A_q$ 只依赖 $q$。这个推导至此允许针对不同子式选择不同扰动，下一步才固定共同设计。

### 从各自可行到同一套点

把 $W$ 中索引为 $M$ 的列替换为 $E_J$，所得行列式记为 $F_{M,J}(z)$，其绝对值等于 $|\det W|\,|\det B|$。前段证明在半径 $\epsilon$ 内其上确界至少 $\epsilon^{A_q}/2$。作为全体 $rD$ 个自由变量的多项式，其次数 $j$ 的全部绝对系数之和至多 $e^{C(j+q)H}$。因为至多 $j$ 个未替换列使用非常数项，选择这些列的代价至多 $(D+1)^j$，其余恒等列消去，只剩至多 $j+q$ 阶的子式，逐列应用绝对系数和界及行列式展开即可。

故取固定整数 $b_1>2A_q+2q+4$ 后，高于 $b_1$ 次的总尾项在半径 $\epsilon$ 内小于 $\epsilon^{A_q}/4$，只需 $K_1$ 充分大。次数至多 $b_1$ 的单项式至多 $e^{C_q H}$ 个，所以每个 $F_{M,J}$ 都有一个次数至多 $b_1$ 的系数绝对值至少 $e^{-C_2H}$。

再把所有格点同时作更小的独立扰动 $z=\delta Z$，$Z$ 各坐标均匀于 $[-1,1]$，$\delta=e^{-K_2H}$。截断到 $b_1$ 次的多项式有系数至少 $a=e^{-C_2H}\delta^{b_1}$。对所有 $M,J$ 用 (2)，其总数至多 $(D+1)^q 2^q$，故有正概率使所有截断式绝对值至少 $a e^{-C_3H}$。这里 $C_3$ 与 $K_2$ 无关，故最后可取 $K_2$ 足够大使全部截断余项 $e^{C_4H}\delta^{b_1+1}$ 小于该下界一半。

由此同一套点上，$\widetilde E$ 的所有不超过 $q$ 阶的方子式绝对值同时至少 $e^{-C_5H}$。对 $[I\mid\widetilde E]$ 任取 $D$ 列，消去恒等列后只需逆其中一个不超过 $q$ 阶的小矩阵，伴随矩阵和系数上界保证整个逆的一范数至多 $e^{C_6 H}$。再复合 $W^{-1}$ 和原来的计数到 $L$ 坐标变换，证毕。

此推导的常数对 $m$ 很不友好，也没有表明对所有读数可共用一套扰动点。若只需证实起始区间有新现象，先用 $q=1$ 的短证足够。一般下界最值得复核的是 (3) 的取点、(4) 的行列式估计和最后两次缩小扰动半径的先后顺序。

## 新推导　给定基准分布，究竟需要多少次独立运行？

这个版本直接给记录协议一个可检验的后果。**除非另有说明，以下充分性和必要性都以能独立重复运行同一固定表为前提。** 它适用于离线可重放的表。它没有给自然人再次被推荐时的响应模型。

先选共同字典，再由对手选目标报告表 $x$ 及两条在每张表上匹配报告的策略。审计者知道 $x$、字典、基准末位身份分布 $\mu_0$，只通过另一个黑箱策略独立运行所得的完整报告与末位 $T$ 个标签观察该策略。目标一是检验其末位身份分布 $\mu$ 是否等于 $\mu_0$，备择为 $\operatorname{TV}(\mu,\mu_0)\ge\varepsilon$。目标二是在 TV 中以精度 $\varepsilon$ 估计 $\mu$。每个情形都要求失败概率至多 $1/3$。令 $B_{\rm test},B_{\rm est}$ 为各自最优设计的最坏样本数。每个样本是一次完整运行。设 $0<\varepsilon\le c_m$，$u=d^2/T$，下表列出样本数乘 $\varepsilon^2$ 后的量级。指数中的 $\Theta_m$ 表示上下可用不同正系数，允许额外只依赖 $m$ 的常数倍。

| 读数 | $B_{\rm test}\varepsilon^2$ | $B_{\rm est}\varepsilon^2$ |
| --- | --- | --- |
| $T<d_0$ | 无穷 | 无穷 |
| $d_0\le T<d$ | $\sqrt n\exp(\Theta_m(d+\log n))$ | $\exp(\Theta_m(d+\log n))$ |
| $d\le T\le c_m S$ | $\sqrt n\exp(\Theta_m(u))$ | $n\exp(\Theta_m(u))$ |
| $T\ge C S$ | $\Theta_m(\sqrt n)$ | $\Theta_m(n)$ |

第二行检验栏刻意保留 $\sqrt n$，以表明即使 $d$ 有界也比直接身份观测多一个多项式因子。估计栏包含直接观测本来就要付的 $n$，未在该行证明相对 $n$ 还有多项式损失。$T\ge d$ 中间未列的区段只能由单调性和单边界夹住，不主张已知哪一个常数倍的 $S$ 附近发生转变。第二行的充分性依赖前节新下界，其他三行独立于那段长证明。

### 一个左逆同时服务所有方向

[Guo 等，ICLR 2024，定义 2、命题 3 和定理 9](https://proceedings.iclr.cc/paper_files/paper/2024/file/4958a8ad01f524de2ec5274678ffa5a4-Paper-Conference.pdf#page=5) 已考虑逐列独立重复相同的发射分布并要求存在 $1\to1$ 范数受控的共同左逆。对给定的 $S'$ 个状态、$O$ 个观测、两列间一范数距离至少 $\alpha$ 的模型，定理 9 用 $C\sqrt O\log(S'O)/\alpha^2$ 次观测保证左逆范数至多二。他们不优化字典，应用是 POMDP 回看，策略能用首个发射。这一先例比仅比较两点更接近本稿。对给定矩阵，逐方向下界并不自动提供同样常数、作用在整个输出空间的左逆，需另证。也不能将上述充分次数当作必要次数。已知字典时，最大似然把 $i$ 错判为 $j$ 的概率至多 $(\sum_l\sqrt{p_{il}p_{jl}})^T\le(1-\alpha^2/8)^T$，由似然比取平方根和 Cauchy 不等式即得。故 $O(\log S'/\alpha^2)$ 次已能得到最大错误率至多 $1/4$，进而由下段给出范数至多二的左逆。

记计数矩阵为 $P$。在 $T\ge d$ 的所有构造区间内，可以同时给出 $A P=I_n$，$\|A\|_{1\to1}\le L$。格点情形直接用插值系数，$L\le4^d$。球面卷积情形，输入任意 $v\in[-1,1]^n$，在各最近中心区域填 $v_i$，按固定规则处理等距点。卷积后取 Bernstein 系数，这是线性映射 $Fv$，$\|F\|_{\infty\to\infty}\le e^{Cr+C'u}$。矩阵 $P^\top F$ 是行随机的，每个对角项至少 $3/4$，故离恒等阵的 $\infty\to\infty$ 范数至多 $1/2$，逆范数至多二。取 $A=(F(P^\top F)^{-1})^\top$ 即可。解码误差至多 $1/4$ 时以解码矩阵代替 $F^\top$ 同理。由此 $d\le T\le S$ 可取 $L\le e^{Cu}$，$T\ge CS$ 可取 $L\le2$。只忽略一些读数时先经随机后处理再接左逆，范数不增。

$d_0\le T<d$ 时，报告齐全则每类至多 $N$ 件，按末位报告和已知表选用 (1) 所证的对应列的左逆，再补零到整个目录。此时 $L\le e^{C_m(d+\log n)}$。缺报告值时 $\mu=\mu_0$ 已知。这里的支撑是由表给出的，未假定可从同样数量的标签中找回未知支撑。

每次输出对应左逆的一列 $Y$，满足 $\mathbb EY=\mu$，$\|Y\|_1\le L$。平均 $B$ 次的二范数均方误差至多 $L^2/B$，先在欧氏范数下投影回概率单纯形，再以 $\sqrt n$ 从二范数转为一范数，用 Markov 不等式即得估计上界。检验时把 $Y$ 转成 $2n+1$ 种符号的一次随机输出。以概率 $|Y_i|/L$ 报 $(i,\operatorname{sgn}Y_i)$，剩余报空。给定真实身份后，标签律和后处理都已知，故给定 $\mu_0$ 可算新零假设。把每个正负对相减得到 $\mu/L$，所以两分布 TV 至少保留 $1/L$。用 [Diakonikolas、Gouleakis、Peebles、Price 的已知分布检验](https://arxiv.org/pdf/1708.02728#page=1) 得 $O(\sqrt n L^2/\varepsilon^2)$ 次。若只有另一批未知基准样本，不能照搬这个界。

### 确认完整前缀也无助于一整族困难实例

固定一类 $C$ 有 $N$ 件，报告为零，其他 $m-1$ 件是各报告的唯一锚点。在 $C$ 上选 $z\in[-1,1]^N$、$\mathbf1^\top z=0$ 及 $0\le\theta\le1/2$。把

$$
 \pi_z=(\mathbf1+\theta z)/N,\qquad \lambda=2/(m+1)
$$

作为待实现的条件末位分布和该类末位概率。以下构造让所有策略逐表匹配同一基准，且在指定表上有

1. 以概率 $\lambda$，末位报告为零，此时 $m!$ 个互异有序前缀等概率。给定任一前缀后，末位身份都是 $\pi_z$，全部标签分布为 $P_C\pi_z$。
2. 其余记录与 $z$ 无关。故能观察 $B$ 个独立 $P_C\pi_z$ 样本的实验足以模拟全部 $B$ 次黑箱记录。身份分布间的 TV 则恰为条件分布间 TV 的 $\lambda$ 倍。

为证，先在 $C$ 上均匀抽有序不同的 $(i,j)$。在 $m-1$ 个锚点按报告顺序排好后附上 $j,i$，记这个单形从 $j$ 移到 $i$ 的有向边界为 $c_{ij}$，定向按[单表定理](../matched/marginal.tex)。基准是在这 $m+1$ 件上均匀无放回选有序 $m$ 件。强制报告前缀 $h$ 时，把路径权重从 $1/((m+1)m!)$ 改为

$$
 \frac{1+\epsilon_h\,[2\theta(N-1)/N] z_i\, c_{ij}(\mathrm{path})}{(m+1)m!}.
$$

这里 $\epsilon_h$ 是[原定义](../matched/onset.tex)的符号，重复时为零。非负性与零边界使这可实现，且逐表匹配基准。目标表上末位为零的每个互异前缀恰有两条可能路径，共同质量 $2/((m+1)m!)$。每行有符号变化在平均前正比于 $z_i(e_i-e_j)$，平均后为 $z/(N-1)$ 乘原比例因子。因此条件身份律正是 $\pi_z$。末位为锚点时报告已经固定身份，分布保持。一般存在一对策略只给一个方向的结论不足以替代这里的共同基准构造。

### 使得困难子空间上的卡方散度小

以下用 $P=P_C$，$b=P\mathbf1/N$，去掉全零行。记 $G=P^\top\operatorname{diag}(1/b)P$。任意 $T$ 有 $G\preceq NI$，对每行用加权 Cauchy 即得。若 $d_0\le T\le c_m S$，则存在 $\mathbf1^\perp$ 中维数至少 $N/4$ 的子空间 $V$，使其正交投影 $\Pi$ 满足

$$
 \|\Pi G\Pi\|_2\le N e^{-c'_m u}. \tag{5}
$$

关键是原稿的 $\nu$ 不一定是目录能产生的零假设。原稿分块已在 $\operatorname{rank}Q\ge N/2$ 上给出 $\sum_s\|Qv_s\|_2^2/\nu_s\le N^2 e^{-2a u}$，调小 $a>0$ 即可。对 $b_s\ge e^{-a u}\nu_s$ 的行，把分母换成 $b_s$ 至多损失 $e^{a u}$。其余行用 $\|Qv_s\|_2^2\le\|v_s\|_1^2=N^2 b_s^2$，贡献至多 $N^2 e^{-a u}$。故 $\operatorname{tr}(QGQ)\le2N^2 e^{-a u}$。在 $Q$ 的像内删去大于 $8Ne^{-a u}$ 的特征方向即可，取 $c_m$ 充分小吸收八。其余读数用 $V=\mathbf1^\perp$ 及平凡界。以下统一记 $\|\Pi G\Pi\|_2\le N\kappa$。

### 估计和检验的下界

[Acharya、Canonne、Tyagi，第三、四节](https://arxiv.org/pdf/1812.11476#page=16) 已把信道后的分布学习和检验下界归结为卡方散度及混合似然的二阶矩。为说明 (5) 如何带来额外指数，下面直接在 $V$ 中构造有界扰动。

记 $K=V\cap[-1,1]^N$，$l=\dim V\ge N/4$。它在 $V$ 内的体积至少 $e^{-CN}$。立方体到 $V^\perp$ 的投影在半径 $\sqrt N$ 的球内，故该投影体积至多 $e^{CN}$，由切片积分有一片体积至少 $e^{-C'N}$。以其中一点为原点平移并缩小一半即落在 $K$ 中。因此 $K$ 含 $e^{4N}$ 个彼此二范数相距至少 $c\sqrt N$ 的点，只需用半径 $c\sqrt N$ 的球体积比较并取足够小的 $c$。它们的一范数距离至少 $c^2N/2$，因为每项差的绝对值至多二。

估计时用这些点的均匀先验。每个 $P\pi_z$ 对 $b$ 的 KL 散度至多卡方散度 $\theta^2 z^\top Gz/N^2\le\kappa\theta^2$。取 $\theta=C_m\varepsilon\le1/2$ 使最终身份 TV 间隔大于 $2\varepsilon$，Fano 不等式给出 $B\gtrsim_m N/(\kappa\varepsilon^2)$。

检验时令 $Z$ 是 $V$ 上标准高斯条件于 $K$。其在 $K$ 内的未归一化概率质量至少 $e^{-CN}$，故 $\Pr(\|Z\|_2<c\sqrt N)\le0.01$，同样用小球体积并取小的 $c$。在该事件的补集上 $\|Z\|_1\ge\|Z\|_2^2\ge c^2N$。对 $w\in V$ 有

$$
 \mathbb E\exp(w^\top Z)\le \exp(\|w\|_2^2/2).
$$

配方后只须证球对称高斯对平移后的 $K$ 赋予的概率不超过中心处的值。对密度各超水平球逐层积分即可。固定半径的球分别平移 $w,-w$ 与 $K$ 交成的两集等体积，两者的 Minkowski 平均落在未平移球与 $K$ 的交中，再用 Brunn–Minkowski 不等式。这也给出所需的 Anderson 不等式特例。

用独立副本 $Z'$，对 $B$ 个独立计数样本，混合似然相对 $b^{\otimes B}$ 的二阶矩为

$$
 \mathbb E\left(1+\frac{\theta^2}{N^2}Z^\top GZ'\right)^B
 \le\mathbb E\exp\left(\frac{B\theta^2}{N^2}Z^\top\Pi G\Pi Z'\right)
 \le \exp\left(\frac{B^2\theta^4\kappa^2}{2N}\right).
$$

最后条件于 $Z'$，用 $\|Z'\|_2^2\le N$。取 $\theta=C_m\varepsilon\le1/2$ 使先验至少 $99\%$ 落在备择上。若 $B\le c_m\sqrt N/(\kappa\varepsilon^2)$，混合律与零假设的 TV 可令小于 $1/4$，与两类错误均至多 $1/3$ 矛盾。注意未按大范数事件再条件化，否则上面的矩母函数界需要重算。

### 最初几次可辨读数的下界

当 $T<d_0$，取逐表匹配的一对策略在指定表达到身份 TV 为 $\lambda$、记录完全相同，以其中一条作基准即可。当 $d_0\le T<d$，对任意字典取达到最差方向的两条策略，其记录律 $Q_+,Q_-$ 满足 $\operatorname{TV}(Q_+,Q_-)=\lambda\beta_T(p)$。基准用等权混合，备择用权重 $(1\pm\delta)/2$，$\delta=C_m\varepsilon\le1$ 使身份 TV 间隔大于 $2\varepsilon$。备择对基准的记录卡方散度至多

$$
 \frac{\delta^2}{2}\sum_s\frac{(Q_+(s)-Q_-(s))^2}{Q_+(s)+Q_-(s)}
 \le \delta^2\lambda\beta_T(p).
$$

因此两个问题均至少需要 $c_m/(\varepsilon^2\beta_T)$ 次独立运行。结合 (1) 的上界和 $\beta_T=O_m(1/n)$，得到下界因子 $\max\{n,e^{c_m(d+\log n)}\}$。该最大值至少是两项的几何平均，足以推出表中第二行的检验栏。此部分仅需 (1) 的短上界。

**审稿取舍。** 若再推进一项独立贡献，我会先复核 (5)、共同基准以及条件高斯证明。它们把字典的代数性质转成可操作的运行次数，常数门槛之下可辨但样本需求随 $d^2/T$ 指数放大。该解释的代价是必须能重放固定表、得到独立黑箱运行并知道基准身份律。若这些资料权限不足，应保留原稿的概率律陈述，不能把此表换称自然用户样本复杂度。

## 新推导　若保护 KL、平方 Hellinger 或卡方散度会怎样？

这里改变的是比较准则，保留同一表和同一条记录协议。以下与前节有限样本实验相互独立。**当标签有 $R=2k$ 个可能值而目录有 $n=\binom{2k}k$ 件时，TV 稳定只需 $\Theta_m(k)$ 次，平方 Hellinger 等准则需要 $k\log k+O_m(k)$ 次。再多一件，后三种准则的最坏比就永远为零。** 本节的 $k=\lfloor R/2\rfloor$ 有别于被审稿的 $\min(r,d)$，且 $R=r+1$。对极罕见的身份差异，改变准则会改变可行性。

### 任意两种混合物都能实现

上节的单形还给出一个不要求共同基准的归约。指定 $C$ 上任意两种身份混合物 $\pi,\pi'$，$|C|=N$。两臂各自在内部按相同耦合抽一对 $(i,j)$，边际为 $\pi,\pi'$。当 $i\ne j$，在上节的路径权重中把 $[2\theta(N-1)/N] z_i$ 在两臂分别替换成 $+1,-1$。条件于末位报告为零和任一互异前缀，末件分别必为 $i,j$。当 $i=j$，再取同类另一件作辅助，两臂都用确定给出 $i$ 的同一个符号。条件于抽签，策略逐表匹配，故平均后仍成立。目标表上前缀概率不依赖抽签，锚点部分也不依赖。因而最终身份律是公共锚点部分加 $\lambda\pi,\lambda\pi'$，其中 $\lambda=2/(m+1)$。记录律同样分解，信息部分是均匀前缀乘 $P_C\pi,P_C\pi'$。这里**耦合描述的是两套策略各自的内部随机分布**，两臂实际运行无需共享随机性。

这还有一个统计后果。若两臂均只给黑箱运行，没有基准身份律，则每臂样本数至少为

$$
 \Omega_m\left(\max\left\{n^{2/3}\varepsilon^{-4/3},\sqrt n\,\varepsilon^{-2}\right\}\right).
$$

因为从两个任意 $N$ 点分布的样本就能分别模拟两臂完整记录，只把身份 TV 缩小 $\lambda$ 倍。用 [Chan 等的双样本定理](https://arxiv.org/pdf/1308.3946#page=1) 即得。上节正负符号的后处理同时适用于两臂，故把式中的 $\varepsilon$ 换为 $\varepsilon/L$ 就是相应上界。尤其 $T\ge CS$ 时上下达到同阶。较小的 $T$ 还可沿用上节检验下界中的已知零假设实例，第二臂样本可在那些实例中免费模拟。未证明这给出全部区间的精确双样本代价。

### 何时能够从一次记录排除所有其他身份？

设 $D_f$ 是有限字母上的 $f$ 散度，零概率项按透视函数的下半连续延拓处理，$f$ 在 $(0,\infty)$ 有限且凸，在 $1$ 处可微，归一化 $f(1)=f'(1)=0$，并非恒零。只取分母正且有限的比较。记 $A_i=\operatorname{supp}p_i$，$U$ 是 $T$ 次读数中出现过的不同符号的集合。则对给定设计有精确式

$$
 \inf_{\text{逐表匹配，两律在同一表比较}}
 \frac{D_f(\text{两记录律})}{D_f(\text{两末位身份律})}
 =
 \min_{\substack{|C|=N\\i\in C}}
 \Pr_{p_i}\{U\not\subseteq A_j\ \text{对每个 }j\in C\setminus\{i\}\}.
 \tag{6}
$$

称右侧事件为在 $C$ 内唯一识别。它只要求能逐一排除其他件，不要求看到支撑的全部符号。$U$ 只用于判定某个记录是否唯一。对任意设计，单独保留 $U$ 未必是混合权重的充分统计量。

证明时把记录投影到末位报告及标签，利用两臂各报告值的概率相同，分解为每个类内散度的共同加权和。每类可扩充到 $N$ 件。保留只有一件能给出的计数向量的项，其总贡献至少为右侧乘身份散度，其余各项非负。反过来取右侧的一类和一件 $i$，令 $\rho$ 在 $C\setminus\{i\}$ 上各点为正。用

$$
 \pi=(1-c\delta)\rho+c\delta e_i,\qquad
 \pi'=(1-\delta)\rho+\delta e_i
$$

其中 $c>0$ 满足 $f(c)>0$。则 $D_f(\pi\Vert\pi')=\delta f(c)+o(\delta)$。在 $P_C\rho$ 正的各输出上，两概率之比为 $1+O(\delta)$，故贡献仅 $o(\delta)$。其他输出要么两者都零，要么是 $i$ 的唯一识别记录，恰贡献 $\delta f(c)$ 乘其总概率。用前段两混合物归约，分子分母共同的 $\lambda$ 消去。由此得 (6)。它适用于 KL、平方 Hellinger、Pearson 卡方，TV 的生成函数在 $1$ 处不可微。若标签处处为正，则每个有限 $T$ 的右端都是零，即使 TV 比已经非常接近一。该反例用的是越来越小的身份差，不能代替上节固定 $\varepsilon$ 的检验结论。

[Hirche 与 Shaya，第 2 页](https://arxiv.org/pdf/2504.16726#page=2) 已明确讨论把散度比取下确界的 expansion coefficient。[Hirche，附录 B](https://arxiv.org/pdf/2405.00105#page=16) 用趋近边界的经典概率构造证明一类加噪信道对卡方及相对熵的比值为零。[Polyanskiy 与 Wu，命题 14–15](https://arxiv.org/pdf/1508.06025#page=18) 给出 KL 比较与擦除信道的关系，命题 15 讨论的方向恰是对比值取上确界。对一个固定类，(6) 的右侧等于仅凭一次记录能在从不误判的前提下以相同概率宣告每个身份、其余时候输出擦除的最大成功率。该等价关系由保留唯一输出并随机稀释立即得出。未排除无错判解码或信道比较文献中已有相同系数公式。

### 字母数限制和完全饱和情形

设 $M=\binom Rk$。存在某个有限 $T$ 使最优比值严格为正，当且仅当 $n\le M$。因为任两件可放进同一个 $C$，一件支撑若包含另一件，则后者永不能唯一识别。所有 $A_i$ 必为反链，而对反链 $\mathcal A$ 有

$$
 \sum_{A\in\mathcal A}\binom R{|A|}^{-1}\le1.
$$

随机排列的前缀集合至多命中反链一次，对各前缀求概率即证，参见 [Lubell 的反链证明](https://doi.org/10.1016/S0021-9800(66)80035-2)。反向取 $n$ 个不同的 $k$ 元集合，各自均匀，看到全体 $k$ 个符号即可。更一般地，若在 $T$ 次时即要求为正，每个固定 $C$ 的每件都需有大小至多 $T$ 的唯一识别子集。这些子集本身也是反链，故必要条件为 $N\le\binom R{\min(k,T)}$。把 $N$ 换作 $n$ 是充分条件，两者的窄差别没有在此判定。

当 $R=2k,\ n=M,\ k\ge m$，反链等号强制全体支撑恰是所有 $k$ 元集。漏一个符号就还有至少 $k$ 个其他候选，其中至多 $m-1$ 个不在 $C$。因此只有看齐全体符号才会成功。每个支撑上均匀分布最佳。对任两坐标保持总概率，条件于抽到这一对的次数 $h$ 和其他读数，当 $h\ge1$ 时两者均出现的概率为 $1-u^h-(1-u)^h$，在 $u=1/2$ 最大。$h=0$ 时该概率恒零。反复平均并取极限即证。故精确最优值是

$$
 \sum_{j=0}^k(-1)^j \binom kj(1-j/k)^T .
$$

这是经典集齐概率。[Sokolovskii 等，式 (8)–(9)](https://arxiv.org/pdf/2406.04141#page=5) 已把它用于只认全套符号的擦除信道，并和保留部分信息的互信息容量比较。[Gorle 与 Weissman，2026，第 25–30 页](https://arxiv.org/pdf/2610.27737#page=26) 进一步研究 Poisson 次读取时固定子集大小的均匀信道与先验选择。这里的额外结论是某些最坏散度比会强制用全套符号，即使保留完整有序数据、允许设计任意非均匀概率也一样。

### 接近最大目录时，少放几件能省多少次读取？

记 $T_f$ 是 (6) 在最佳设计上达到 $1/2$ 的最少次数。令 $h=1+\log(M/n)$。当 $k\to\infty$，$h=o(k)$，设 $L=\log(k/h)$，则

$$
 T_f=k\min\{\log k,\ L+\log(1+L)\}+O_m(k). \tag{7}
$$

例如 $h=k^\gamma$，$0<\gamma<1$ 固定，中心是 $k[(1-\gamma)\log k+\log\log k]$，允许 $O_{m,\gamma}(k)$ 误差。以下证明允许支撑大小、分布和备选集合同时改变。有限 $T$ 的唯一识别概率是有限个项之和，每项是计数概率乘其他候选概率全零的闭条件指示，故上半连续，最优设计可以达到。

**上界。** 取 $u=\max(1,\lfloor c h/(1+L)\rfloor)$。在全部 $k$ 元集上贪心装填，要求任两集相差至少 $u$ 个元素，即交集至多 $k-u$。一次删除至多 $\sum_{j<u}\binom kj\binom{R-k}j$ 个集合。$u=1$ 时该数为一。$u\ge2$ 时其对数至多 $C u\log(e k/u)\le h-1$，由 $x\log(e k/x)$ 递增并取 $c$ 足够小可得。故至少可选 $n$ 件。支撑内均匀时未看到的符号数期望至多 $k e^{-T/k}$，取 $T\ge k\log(2k/u)$ 使其小于 $u$ 的概率至少一半，此时必可唯一识别。这个读数至多为 (7) 右边。

**下界第一步，挑出一件。** 固定 $N$ 件组成的任意 $C$，假设每件成功率至少一半。对每件取最小唯一识别子集 $B_i\subseteq A_i$，记 $\mathcal F_i$ 为所有能在 $C$ 内唯一识别它的子集，含任意大小，须为 $A_i$ 的子集。$A_i$ 组成反链，$B_i$ 也组成反链，不同 $\mathcal F_i$ 互不相交。于是存在同一件同时满足

$$
 k-C_m\sqrt{kh}\le |B_i|\le |A_i|\le k+C_m\sqrt{kh},\qquad
 |\mathcal F_i|\le 4\cdot2^R/N.
$$

确实，对两个反链中倒数二项式系数分别用平均界，每项超过 $4/N$ 的各少于四分之一，再对集合数用同一论证。若 $\binom Rj\ge N/4$，则 $|j-k|\le C_m\sqrt{kh}$。可将 $\binom R{k-a}/M$ 写成 $a$ 项相邻比的乘积，逐项用 $\log(1-x)\le-x$ 得 $\exp(-c a^2/k)$，另一边用对称性。这里用到了 $N\ge n/m$。

**下界第二步，计入非均匀性。** 令这件物品的读取次数服从均值 $\Lambda=T+4\sqrt T+16$ 的 Poisson 分布，独立于每次抽取。因成功事件随样本数递增，且少于 $T$ 次的概率由 Chebyshev 界至多 $1/8$，新成功概率至少 $7/16$。各符号独立缺失，缺失概率 $e^{-\lambda_j}$，$\lambda_j=\Lambda p_{ij}$。若成功，缺失数不能大于 $|A_i|-|B_i|\le C_m'\sqrt{kh}$。其方差至多均值，故均值至多 $O_m(\sqrt{kh})$，否则 Chebyshev 界与成功概率矛盾。删去支撑中 $\lambda_j<2$ 的坐标，至多删去 $O_m(\sqrt{kh})$ 个。剩下 $s=k+O_m(\sqrt{kh})$ 个，令 $a=\Lambda/s\ge2$。

考虑一次结果中满足 $2\le\lambda_j\le2a$ 且未出现的坐标的 $\lambda_j$ 之和 $X$。因 $x e^{-x}$ 在 $[2,\infty)$ 递减且凸，先对所有保留坐标用 Jensen，再删去大于 $2a$ 的尾部，

$$
 D=\mathbb EX\ge s a e^{-a}-2s a e^{-2a}\ge\tfrac12 s a e^{-a},\qquad
 \operatorname{Var}X\le 2aD.
$$

若 $D>64a$，则 $\Pr(X<D/2)\le8a/D<1/8$。但任何指定出现集合若 $X\ge D/2$，其概率单看缺失项就至多 $e^{-D/2}$。成功集合至多有 $4\cdot2^R/N$ 个，故此时 $D\le2\log(C2^R/N)$。连同 $D\le64a$ 的分支及 $M\asymp 2^R/\sqrt k$ 得

$$
 s a e^{-a}\le C_m(a+\log k+h).
$$

**下界第三步，解不等式。** 置 $A=\min\{\log k,L+\log(1+L)\}$，$x=\Lambda/k$。若 $x\ge A$ 已足够。否则 $a=x+O_m(x\sqrt{h/k})=x+O_m(1)$，因为 $A\sqrt{h/k}$ 有界。于是 $kx e^{-x}\le C_m'(\log k+h)$。而 $kAe^{-A}\gtrsim\log k+h$。在 $A=\log k$ 时用 $h\le1+L$，另一支用 $h\ge1+L$ 和 $\log k=L+\log h$ 即得。因 $x\ge1$ 而 $A\to\infty$，$x e^{-x}$ 的单调性给 $x\ge A-O_m(1)$。由 $\Lambda-T=O(\sqrt{k\log k}+1)$ 得证。

远离最大值时，若 $h\ge\delta k$，固定 $\delta>0$ 且 $n\le M$，则 $T_f=\Theta_{m,\delta}(d)$。必要性用唯一输出暗含各 $N$ 列独立。充分性在 $r\ge C_*d$ 时直接用稿中 $4d$ 集合装填，其解码事件已保证唯一。否则有 $k=O(d)$，上面贪心装填取 $u=\lfloor c_\delta k\rfloor\vee1$ 即可。这个结果连同 (7) 解释了为何只把 $r$ 和 $\log n$ 判作同阶，仍会漏掉散度保证的相变。该段近饱和精度是新增推导，尤其需要对照无错判删失解码和集合码文献独立复核，尚无充分的优先权证据。

## 有限反例搜索及复现

使用根 uv 环境，CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1、uv.lock 前缀 `fbc425c3b208`。[策略树](../matched/tree_lp.py) 用基线版本。只用下列人工构造的概率向量和全部有限表，不涉及个人记录、训练、数据切分或对外提交。各测试核对的都是指定设计，未搜索全部可行设计。

* 对 29 组分母格点直接求逆，一范数除以 $\binom{2t-1}{t}$ 的最大值为一。由 Dirichlet 混合矩直接组成算子的有限 Gram 矩阵，逐重数比对特征值，最大绝对差 $4.11\times10^{-15}$。
* 枚举支撑与符号，用线性规划求归一化最小增益。顶点加均匀列的五例都是 $1/D$。三符号分母二格点加两列，$m=3,n=8$ 时，读一、二、三次的增益分别为 $0,0.00676341,0.14579388$。
* 独立对两棵完整策略树约束逐表报告相同。指定目标表只有一个大小为 $N$ 的类，其余单件，枚举大类和所有非平凡符号方向。强制该方向原身份一范数得分达到 $4/(m+1)$，最小化完整报告和**有序**标签的联合一范数差。$(n,m,T)=(4,2,1),(4,2,2),(4,2,4),(5,3,2)$ 分别得到 $0,1/15,0.1536,1/24$ 的增益，与直接计数矩阵规划最大差小于 $10^{-9}$。这里未给策略树施加循环约束。
* 对补点构造用有理数模 $10^9+7$ 消元。每组整点 $\alpha$ 先在变换坐标中扰动，扰动种子 251225。$(r,t,q)=(3,9,2),(2,16,3),(2,19,2)$ 各有 24,531、620,620、22,366 个最大方子式。未扰动时分别有 495、136、0 个模素数为零，扰动后全部非零。模素数非零可证明有理数子式非零，模零不能单独证明有理数为零。有限检查检验删列后的秩，没有验证未知的渐近常数。
* 对统计下界的共同基准族，取 $z=(1,-1,0,\ldots,0)$，用整数权重在 32、243、4,096 张表上验证报告差为零，并在各指定表逐前缀验证末位有符号变化。所取 $z$ 及其置换张成整个零和空间。
* 对 $R=2k$、$k=2,3,4$ 的全部 $k$ 元集，枚举 $T=k-1,\ldots,k+2$ 的计数向量。唯一识别概率与 $D_{\chi^2}$ 比在 $\delta=10^{-10}$ 的值相差小于 $10^{-6}$，并和集齐概率一致。用整数容斥得 $k=2,4,8,16,32,64$ 的集齐概率首次达到一半的读数分别为 $2,7,20,51,123,290$。这项检验只涉及完全饱和情形。

可在仓库根目录重放。

~~~bash
PYTHONPATH=agents/before-learning/matched OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 UV_CACHE_DIR=/tmp/lightgcn-uv-cache taskset --cpu-list 0,1 uv run --offline --locked python -B -W ignore - <<'PY'
import itertools as it, math, sys
import numpy as np
import scipy
from scipy.special import gammaln
from scipy.optimize import linprog
print(sys.version.split()[0],np.__version__,scipy.__version__)
def grid(r,t):
    if r==0:
        yield (t,)
        return
    for i in range(t+1):
        for a in grid(r-1,t-i):
            yield (i,)+a
def channel(X,t):
    H=np.array(list(grid(X.shape[1]-1,t)))
    return (np.prod(X[None,:,:]**H[:,None,:],axis=2)*
            np.exp(gammaln(t+1)-gammaln(H+1).sum(1))[:,None])
inv=0
spec=0
cases=0
for r,t in it.product(range(1,6),range(1,7)):
    G=np.array(list(grid(r,t)))
    if len(G)>260: continue
    W=channel(G/t,t)
    inv=max(inv,np.linalg.norm(np.linalg.inv(W),1)/math.comb(2*t-1,t))
    def moment(H):
        return (gammaln((r+1)/2)-gammaln((r+1)/2+H.sum(-1))+
                (gammaln(H+.5)-gammaln(.5)).sum(-1))
    b=gammaln(t+1)-gammaln(G+1).sum(1)
    c=(b-moment(G))/2
    gram=np.exp(c[:,None]+c[None,:]+moment(G[:,None,:]+G[None,:,:]))
    vals=[]
    val=1.
    for a in range(t+1):
        vals.extend([val]*math.comb(r+a-1,a))
        val *= (t-a)/(t+(r+1)/2+a)
    spec=max(spec,np.max(abs(np.linalg.eigvalsh(gram)-vals[::-1])))
    cases+=1
print("grid, spectrum",cases,inv,spec)
assert inv<1.0000001 and spec<1e-11
def beta(P,N):
    L=P.shape[0]
    B=np.eye(L)
    best=1
    for ids in it.combinations(range(P.shape[1]),N):
        for signs in it.product([-1,1],repeat=N-1):
            s=np.array([1,*signs])
            if min(s)==1: continue
            X=P[:,ids]*s
            A=np.block([[X,-B],[-X,-B]])
            C=np.zeros((2,N+L))
            C[0,:N]=1
            C[1,:N]=s
            res=linprog([0]*N+[1]*L,A,np.zeros(L*2),C,[1,0],method='highs',options={'threads':1})
            assert res.success
            best=min(best,res.fun)
    return best
for u in range(2,7):
    ans=beta(np.c_[np.eye(u),np.ones(u)/u],u)
    print("gap",u,ans)
    assert abs(ans-1/u)<1e-9
X=np.vstack([np.array(list(grid(2,2)))/2,np.array([[.53,.18,.29],[.23,.66,.11]])])
print('extra two',*[beta(channel(X,t),6) for t in (1,2,3)])
from scipy import sparse as sp
from tree_lp import PolicyTree
for n,m,t in [(4,2,1),(4,2,2),(4,2,4),(5,3,2)]:
    p=np.arange(1,n+1)/(n+1)
    X=np.c_[p,1-p]
    N=n-m+1
    target=beta(channel(X,t),N)
    tree=PolicyTree(n,m,m)
    best=1
    for S in it.combinations(range(n),N):
        x=np.zeros(n,dtype=int)
        x[list(sorted(set(range(n))-set(S)))]=np.arange(1,m)
        row={}
        i,j,values=[],[],[]
        for path in it.permutations(range(n),m):
            f=tuple(x[k] for k in path)
            for w in it.product(range(2),repeat=t):
                i.append(row.setdefault((f,w),len(row)))
                j.append(tree.start[-1]+tree.layers[m][f[:-1],path])
                values.append(math.prod(X[path[-1],k] for k in w))
        G=sp.csr_matrix((values,(i,j)),shape=(len(row),tree.size))
        A=sp.vstack([sp.hstack([s*G,-s*G,-sp.eye(len(row))]) for s in (1,-1)])
        for signs in it.product((-1,1),repeat=N-1):
            if min(signs)==1: continue
            y=np.zeros(n)
            y[list(S)]=[1,*signs]
            obj=tree.score([x],[y])
            assert obj.shape==(tree.size,)
            sat=4/(m+1)
            J=sp.vstack([sp.block_diag([tree.flow]*2),sp.hstack([tree.projection,-tree.projection]),
                         sp.csr_matrix(np.r_[obj,-obj])])
            J=sp.hstack([J,sp.csr_matrix((J.shape[0],len(row)))])
            h=np.r_[tree.total,tree.total,np.zeros(tree.projection.shape[0]),sat]
            c=np.r_[np.zeros(tree.size*2),np.ones(len(row))]
            res=linprog(c,A,np.zeros(A.shape[0]),J,h,method='highs',options={'threads':1})
            assert res.success
            best=min(best,res.fun/sat)
    print("tree",n,m,t,target,best)
    assert abs(target-best)<1e-9
import itertools as it
import numpy as np
def grid(r,t):
    if not r:
        yield (t,)
        return
    for i in range(t+1):
        for a in grid(r-1,t-i):
            yield (i,)+a
p=1000000007
def modinverse(u):
    return pow(int(u),-1,p)
def check(r,t,q):
    G=np.array(list(grid(r,t)),dtype=np.int64)
    N=len(G)
    rng=np.random.default_rng(251225)
    Z=rng.integers(-50,51,size=(N,r+1),dtype=np.int64)
    Z[:,0]=-Z[:,1:].sum(1)
    H=G+(Z*modinverse(100000))%p
    E=np.array([[-i,(2*t+r-1)*(q+1)+i]+[-(q+1)]*(r-1) for i in range(1,q+1)],dtype=np.int64)
    E=(E*modinverse(2*q+2))%p
    assert np.all(E.sum(1)%p==t)
    X=np.vstack([H,E])%p
    A=np.ones((N,N+q),dtype=np.int64)
    for j in range(r+1):
        L=[np.ones(N+q,dtype=np.int64)]
        for k in range(t):
            L.append(((L[-1]*(X[:,j]-k))%p*modinverse(k+1))%p)
        A=(A*np.array(L)[G[:,j]])%p
    def minors(B):
        n=1
        bad=0
        for k in range(1,q+1):
            I=np.array(list(it.combinations(range(N),k)))
            for J in it.combinations(range(q),k):
                a=np.zeros(len(I),dtype=np.int64)
                for z in it.permutations(range(k)):
                    b=np.ones(len(I),dtype=np.int64)
                    for l in range(k):
                        b=b*B[I[:,l],J[z[l]]]%p
                    a+=(-1)**sum(x>y for x,y in it.combinations(z,2))*b
                bad+=int(np.sum(a%p==0))
                n+=len(I)
        return (n,bad)
    old=minors(A[:,N:])
    for i in range(N):
        l=i+np.flatnonzero(A[i:,i])[0]
        A[[i,l]]=A[[l,i]]
        A[i]=A[i]*modinverse(A[i,i])%p
        col=A[:,i].copy()
        col[i]=0
        A=(A-col[:,None]*A[i])%p
    assert np.array_equal(A[:,:N],np.eye(N,dtype=np.int64))
    new=minors(A[:,N:])
    print(r,t,q,N,old,new)
    assert new[1]==0
for case in [(3,9,2),(2,16,3),(2,19,2)]:
    check(*case)
from collections import defaultdict
def parity(path):
    return (-1)**sum(a>b for a,b in it.combinations(path,2))
for m,N in [(2,4),(3,3),(4,3)]:
    n=N+m-1
    z=[1,-1]+[0]*(N-2)
    A=tuple(range(m-1,n))
    basis=list(range(1,m))+[0]
    x=tuple(basis[:-1]+[0]*N)
    C=defaultdict(int)
    for i,j in it.permutations(A,2):
        vertices=list(range(m-1))+[j,i]
        for k in range(m+1):
            left=vertices[:k]+vertices[k+1:]
            for order in it.permutations(range(m)):
                path=tuple(left[l] for l in order)
                C[path]+=z[i-m+1]*(-1)**(m+1-k)*parity(order)
    for table in it.product(range(m),repeat=n):
        mass=defaultdict(int)
        signed=defaultdict(int)
        for path,c in C.items():
            f=tuple(table[a] for a in path)
            h=f[:-1]
            if len(set(h))!=m-1: continue
            p=parity(tuple(basis.index(t) for t in h+tuple(set(basis)-set(h))))
            mass[f]+=p*c
            if table==x: signed[f,path[-1]]+=p*c
        assert not any(mass.values())
        if table==x:
            for (f,i),v in signed.items():
                assert v==(N*z[i-m+1] if i in A else 0)
            assert sum(map(abs,signed.values()))==2*N*math.factorial(m)
    print('family',m,N,m**n)
def private_limit(P):
    covered=P[:,0]>0
    rest=P[:,1:].mean(1)
    v=P[:,0]-rest
    def chisq(delta):
        base=rest+delta*v
        valid=base>0
        return delta*(1-delta)*np.sum(v[valid]**2/base[valid])
    mass=P[covered & (rest==0),0].sum()
    assert abs(mass-chisq(1e-10))<1e-6
    return mass
for k in (2,3,4):
    C=np.array(list(it.combinations(range(2*k),k)))
    X=np.eye(2*k)[C].mean(1)
    for T in range(k-1,k+3):
        P=channel(X,T)
        coverage=np.sum(P>0,axis=1)
        assert not np.any((coverage>1)&(coverage<k+1))
        full=sum((-1)**j*math.comb(k,j)*(k-j)**T for j in range(k+1))/k**T
        assert np.max(abs(P[coverage==1,:].sum(0)-full))<1e-10
        assert abs(private_limit(P)-full)<1e-10
def crosses(k,t):
    a=sum((-1)**j*math.comb(k,j)*(k-j)**t for j in range(k+1))
    return 2*a>=k**t
print("coupon",[(k,next(t for t in range(k,1000) if crosses(k,t))) for k in (2,4,8,16,32,64)])
PY
~~~
