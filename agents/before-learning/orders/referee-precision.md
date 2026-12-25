# 高阶重合次数和精度的独立审阅

2026-12-25（UTC+8） · 受审稿 [higher-constructions.md](../intersections/higher-constructions.md) · SHA-256 前缀 8c9e4a128959 · [原任务](../README.md)

**主结论通过，建议补齐先例，压缩精度证明。** 两侧带身份的所有至多 $t$ 阶联合计数一致、同时给出共同且唯一的最优划分（允许两边同时反号）时，最优收益 $\Delta$ 的最坏绝对歧义仍为 $\Theta(1/t)$。两种扰动模型下的量级均成立。这里的最坏情况允许任意大的有限表，不能读成在一种固定尺寸的业务数据上必然有这么大误差。

我重新推导了上下界，另写了整数程序检查合成表的完整联合直方图和最优解。又得到两项可分离审查的延伸。

1. 以每套直方图整体的未归一化 $\ell_p$ 误差为准，写 $\lambda=1-1/p$，$H=\log(1/\delta)$。则给出至多 $R$ 阶直方图的最坏估值误差是
   $$
      \Theta\!\left(\delta+\frac1R+\frac1{\sqrt{RH}}+
                              \frac{\sqrt\lambda}{H}\right).
   $$
   常数可取为绝对常数，允许 $p$ 趋近一。证明中给出一种更短的局部化方法，直接处理原稿的 TV 情形。
2. 如只需两张表有**不同**最优值，则任一边长严格大于 $2^t$，而 $42\cdot 2^t$ 已足够。下文给出分组唯一、边长同阶的平方表。稍多构造工作还能在这个边长量级使收益之差至少为 $c/t^2$。原稿有 $c/t$ 的更大差异和 $\exp(O(t))$ 的边长，两项不可直接合并。

以下审查和新增推导属于委托内研究。新推导尚需他人复核。

## 原稿核查

### 精确观测和有限总体

- **平衡约束。** 固定物品平分标记 $y$，$Z=M^{-1}\sum_j y_j X_{ij}$ 落在 $[-1/2,1/2]$。每一位用户选择标记只能贡献 $\pm(Z-c)$，最佳平分正好等于中位数处的平均绝对离差。并列处可任意填至一半。Chebyshev 余项 $\sum_{j>d}4/[\pi(4j^2-1)]=2/[\pi(2d+1)]$ 正确。对每套 $y$ 先取中位数的极小值再取 $y$ 的极大值，统一误差不放大。二元表保证矩展开中的重复指标降为一次。
- **节点和权重。** 以 $z_i^2$ 插值多项式的最高次系数给出零矩。对 $i=1$ 额外乘积每项至多 $1+1/(15k^2)$。对整数节点 $k$，两个小节点的因子至多 $1/(32\cdot15k^3)$，余下乘积正好是文中的阶乘比乘二。因而负项绝对值和小于 $7/40$，仅此已保证 $\mathbb E\kappa\ge(1-7/40)/(1+7/40)>2/3$。正节点最小值 $g$，且 $\mathbb E S<3g$。$t$ 为奇数时同一组节点仍够。
- **残余和高阶匹配。** 循环移位只需两两独立来消掉不同块的协方差。固定所有移位后，把位置相同的字母成对约去。留下的不同位置服从超几何公式，阶数和奇偶性均正确。正则阵的第 $k$ 个频率把第一坐标的 $-k$ 频率送到 $k$，彼此输入、输出都正交，其余坐标的归一化算子模至多 $2^{-r/2}$。不要求模数为素数。联合分布的检验需先对指定身份固定列方向，再利用跨行平均。去掉列名字只会给出更弱的问题。
- **最优性。** 经由独立的锚列和锚行对比两特殊端点，三项质量系数为 $1/3,1/9,1/3$，推出 $D_{ss}\le D/4$。四个条件块的算子界能加权拼接，因对每端条件二范数取平均均不超过整体二范数。余项居中后由 $2\sqrt{p(1-q)q(1-p)}\le D$ 吸收。于是离开同一个常值标记的严格损失成立。倍增后的半差在单位盒里，可写作两端独立的随机纯标记均值。这里必须用独立性来排除仅仅在两个共同最优解间相关抽签。最终增益有整体 $1/2$ 因子。
- **边长。** 原稿的必要支持数归纳正确。充分构造中，等差数列剔除零项后，对每个奇素数幂多算至多一项，由 $U$ 吸收。偶素数处理 $\ell_i=8$ 时，每个因子恰含 $2^3$，$32^h$ 已覆盖。$U$ 的对数至多线性，所有 $\binom Lk$ 均整除 $U$。两种分母合并即使直接相乘仍是 $\exp(O(t))$。只看每个权重分母位数而忽略共同分母会留下漏洞，稿中已覆盖。
- **102 例。** 下文程序用奇偶变换将特殊块化为整块常数。逐个枚举 27,895 个类型集的所有联合直方图单元，确认五阶及以下完全相同。第六阶指定事件肯定数分别为 8 和 7。另以两端标记和为状态做动态规划，容许七个重复锚点逐个自由选标，原始最大值分别为 1,681、1,609，恰好各两个解。故差距 $72/(2\cdot51^2)=4/289$ 无误。手工证明的第一步同时假设两个锚点标记和的绝对值都不超过 16，此时混合项的柯西上界与其余两项之和确实严格小于 1,609。

### 确定性误差

- **直方图单格。** $Z-c$ 在原始布尔变量中的系数绝对和至多 $3/2$，Chebyshev 递推后至多 $4^j$。已约去重复变量。下界的“固定特殊行”应明确是条件于行**属于特殊部**、所有移位与正则坐标，仍须对行方向、节点、词求平均。一个特殊列足以固定 $\pm\eta\kappa$。多个特殊列只会重复这个条件或互相矛盾。剩余的锚列要求在不同的底词位置上取特定值。位置数 $r\le 2d-1$ 时只有奇项保留，全部消去，其实 $r=2d$ 也可。$r\ge2d$ 时 $S\le1/2$ 的条件概率界为 $(24/31)^{2d}$。整数节点 $k>d/2$ 的阶乘比不超过 $\exp(-d/8)$，乘 $1/(240 k^3)$ 再求和小于 $\exp(-d/8)/120$。这给出逐格、一切阶的**统一**比较。$2d+2$ 阶能分开，因为高阶超几何多项式的最高次系数非零，低阶矩都已消掉。
- **整表 TV。** 重复抽取某个索引时复用其回答、重新抽生成标记用的随机数。给定真实的一行后，独立索引和随机数仍使标记独立。每个抽到的索引序列对应一个确定的随机化通道，故局部 TV 上界可平均，不需跨表独立。式 (5) 在圆周上的指数来自 $-R\nu^2/4+j\nu\le-R\nu^2/8+2j^2/R$。保留系数衰减 $O(j^{-2})$ 很重要。直接对所有项使用最大噪声放大率，会丢失中间区间的保证。
- **TV 下界。** 三角阵的行整表在两个版本之间可平移配对 $n-1$ 行，列也可如此，全阶 TV 界成立。特殊部小于 $1/4$ 时同一锚点不等式仍成立。傅里叶式 (6) 的两个复平移方向正确，$1/(1-e^{-2v})$ 来自几何级数的平方模积分。错误地给每个频率单独取上界一般会多一个随 $R$ 增长的因子。式 (7) 只要对 $f(w,1)-f(w,-1)$ 取奇部。固定词片有放回和无放回之差在 TV 下至多 $\binom R2/L'$，作用到取值在 $[-1,1]$ 的函数再乘二。$d>R/2$ 时 $1/R$ 确实已足够大。全阶 TV 的上界也可直接把最高阶物品直方图视作整行分布，逐项估计 $|Z-c|\le1$ 的均值。
- **可选边长压缩。** 全事件数的因子 $2^{2^R}$ 在对数后是 $O(2^R)$。取全部循环移位可恢复恰好的单点均值，有序位置选取集对移位封闭。二阶协方差逐项变化至多 $2\xi$ 转成归一化算子范数仍至多 $2\xi$。必须对任意固定查询类型先证事件概率界，再限制到缩小后的类型集。这一顺序已在原文第 685–690 行说明。

## 与文献的最近距离

1. [Ghorbani、Kamali、Khosrovshahi 与 Krotov，引理 4](https://arxiv.org/pdf/1810.02296#page=6)给出了 $[t]$-trade 的最小体积 $2^t$ 及等号结构。对两表中相同的行多重集先消去共同部分，余下两份行集构成此类 trade。列亦然。故原稿的单轴最低支持数是经典结论的直接应用。下文额外用另一侧的已知行度数排除等号。
2. [Tian、Kong 与 Valiant，定理 3](https://arxiv.org/pdf/1709.02707#page=6)给出了前 $t$ 阶矩接近时一维 Wasserstein 误差的 $1/t$ 与指数系数上界。[Vinayak、Kong 与 Kakade，命题 3.1](https://arxiv.org/pdf/1911.12568#page=8)已给出了同矩分布的平均绝对离差可相差区间长除以阶数的量级。他们的中心固定，原稿还要求实际优化的划分相同且唯一。
3. [Zhang、Wen 与 Chen，引理 A.1](https://arxiv.org/pdf/2612.08876#page=13)正好给出原稿式 (5)，同样经 Cauchy 系数公式得到更明确的常数四。[同文定理 A.5](https://arxiv.org/pdf/2612.08876#page=16)已给一维二项混合在 TV 误差下估计连续泛函的精确对偶公式。对标量通道的系数估计宜直接引用。可保留本稿自足推导。
4. [Kania、Wasserman 与 Balakrishnan，引理 3](https://arxiv.org/pdf/2504.13977#page=11)给出了二项混合 TV 与加权矩差的联系。下文的局部化估计是中心为 $1/2$ 时对直接有序符号的同一不等式。此处同时要保证取值严格离开零、两端所有带身份的直方图都受控、同一划分在整数二元表上唯一最优。

以这些先例衡量，建议强调把单变量统计难例做成**同一对有限表上的两套完整约束**和最优决策的可计算差距。检索以 binomial mixtures、population of parameters、noisy moments、Bernstein coefficients、minimum volume of trades、dual trade 和 k-way marginals 等词为主，未确定同时覆盖这几条结论的先例。检索范围不支持绝对优先权判断。

## 补充定理一　误差的整段过渡

对每一组至多 $R$ 个物品和每一组至多 $R$ 个用户，给出整个回答直方图。误差为相应概率向量的 $\ell_p$ 范数，按格子求和，不除格子数。设 $1\le p\le\infty$，$2\le R\le\infty$，$0<\delta\le 1/4$。每个向量误差至多 $\delta$，既可要求所有向量由一张二元表产生，也可不给一致性限制。记 $\lambda=1-1/p$，$H=\log(1/\delta)$。沿用原稿对 $\Delta$ 的定义和任意偶数边长的统一准则。则最小的最坏绝对误差为

$$
  \Theta\!\left(\delta+\frac1R+\frac1{\sqrt{RH}}+\frac{\sqrt\lambda}{H}\right).
  \tag{8}
$$

常数与 $p$ 无关。若 $p=1$，$\ell_1$ 误差为 TV 的两倍，不改变量级。若 $R=\infty$，含 $1/R$ 的两项约定为零。上界只需物品侧，所有下界可同时给两侧信息和共同的唯一最优划分。上界不使用给定划分，且只对报告向量取线性组合与决策上的极值。

### 上界按多项式次数分别选择直方图

固定平衡物品向量 $y$ 和中心 $c$。将 $|Z-c|$ 展到 Chebyshev 次数 $J$，余项 $O(1/J)$，非零次数 $j$ 的系数为 $O(1/j^2)$。对每个 $1\le j\le J$，选择可以不同的直方图阶数

$$
 r_j=\min\left(R,\left\lceil\frac{2j}{\sqrt\lambda}\right\rceil\right).
$$

在 $\lambda=0$ 时先取有限 $R$ 并用 $r_j=R$，全阶情形可直接用完整行分布。取 $J\le R/2$，从而 $r_j\ge2j$。按原稿第 479–490 行的随机化生成计数，在真表下得到 $r_j$ 个均值为 $Z_i-c$ 的独立符号的二项混合。若报告分布正确到 $\ell_p$ 误差 $\delta$，则对应的 $\ell_1$ 误差至多

$$
                       \delta\,2^{\lambda r_j}
$$

因为格子数至多 $2^{r_j}$。对任意线性随机化这仍是 $\ell_1$ 误差上界，允许复用原物品的回答。由[引理 A.1](https://arxiv.org/pdf/2612.08876#page=13)，据此估计第 $j$ 个 Chebyshev 多项式均值的误差不超过

$$
 C\delta\exp\{(\log2)\lambda r_j+2j^2/r_j\}
 \le C'\delta\exp\{C'(j\sqrt\lambda+j^2/R)\}.
$$

用 $J=\lfloor c_0\min(R,\sqrt{RH},H/\sqrt\lambda)\rfloor$，常数 $c_0$ 充分小。若为零则目标界已至少为一个绝对正常数。各项指数至多 $H/2$，而对 $j\le J/H$ 至多为常数。低次部分的合计误差为 $O(\delta)$，高次部分至多

$$
 O\!\left(\sqrt\delta\sum_{j>J/H}j^{-2}\right)
       \le O(\sqrt\delta\,H/J)=O(1/J).
$$

对所有 $y,c$ 皆然，极小极大后得到式 (8)。若只对所有次数用同一个阶数再乘统一的格子数因子，在 $p$ 接近一时可能损失这个保证。

### 下界只需一个局部化的词构造

$1/R$ 用无噪声构造。$\delta$ 用原稿三角阵且取 $n=\lceil2/\delta\rceil$，于是每个 $\ell_p$ 误差不超过 $\ell_1$ 误差 $2/n\le\delta$。只需其余两项。若 $\lambda=0,R=\infty$ 它们都为零。其余情形定义

$$
 d=\lceil \log_2(8/\delta)\rceil,\qquad
 R_0=\lceil8H/\lambda\rceil,\qquad M=\min(R,R_0)
$$

其中 $\lambda=0$ 时 $R_0=\infty$。$R_0\ge d$。若 $M<d$ 则 $R<d=O(H)$，由 $1/R$ 吸收。以下设 $M\ge d$。

沿用原稿式 (1) 的节点和权重，**将每个 $S$ 和 $g$ 都除以同一整数** $u=\lceil8\sqrt{M/d}\rceil$，记新值为 $\widetilde S,\widetilde g$。于是

$$
 0<\widetilde g\le\widetilde S\le 1/u\le1/8,\qquad
 \mathbb E\widetilde S<3\widetilde g,\quad
 \widetilde g\asymp (Md)^{-1/2}.
$$

奇次零矩和 $\mathbb E\kappa>2/3$ 保持。取一个均匀固定均值 $\widetilde S$ 的词，长度 $L'$ 是 $64du$ 的倍数，且

$$
 L'\ \ge\ 1+64/\widetilde g^2+16 M^2/\delta.
$$

用这一个长块作所有锚点的位置。正则符号阵也取均值 $\widetilde g$，比如在模 $64du$ 上按原稿公式选足够多的坐标。混合块的残余范数至多 $1/\sqrt{L'-1}\le\widetilde g/8$。原稿唯一性证明全部保留。两张表的收益差为

$$
     \widetilde g (\mathbb E\kappa)^2/16
     \ \gtrsim\ \max\{(RH)^{-1/2},\sqrt\lambda/H\}.
$$

只需控制任意规定的至多 $R$ 列和任意一个报告差向量。对称性给出反向。锚行完全一致。条件于行属于特殊部及其正则坐标，固定列包括 $r$ 个不同的锚位置，还可包括特殊列。若无特殊列没有差异。

**当 $r\le M$ 时。** 用原稿式 (7) 表示任意事件的差，得到 $\mathbb E[\kappa f(W)]$，$f$ 在 $r$ 位符号上为奇函数且 $|f|\le1$。改成同一 $\widetilde S$ 下独立同均值各位，差的改变量至多 $M^2/L'\le\delta/16$。对独立符号均值 $s$，将 $f$ 展开在均匀立方体的正交基 $\prod_{i\in A}W_i$ 上，系数满足 $\sum_A\widehat f(A)^2\le1$。其期望为 $\sum_{|A|\text{ 奇}}\widehat f(A)s^{|A|}$。低于 $2d$ 的项在乘 $\kappa$ 后平均都消去。剩余部分按 Cauchy–Schwarz 至多

$$
 \left(\sum_{j\ge2d}\binom rj u^{-2j}\right)^{1/2}
 \le \left(\sum_{j\ge2d}(e/128)^j\right)^{1/2}
 \le 2\cdot 2^{-d}\le\delta/4 ,
$$

因为 $r/u^2\le d/64$。这一界对每个事件成立，故 $\ell_1$ 误差不超过 $2(\delta/16+\delta/4)<\delta$。

**当 $r>M$ 时。** 必有 $\lambda>0$ 且 $M=R_0$。任意报告格子必规定至少 $M$ 个不同的词位置。固定方向后，逐一满足每个规定字母的概率至多 $(9L'/16)/(L'-M)\le2/3$，因为 $\widetilde S\le1/8$ 且 $L'\ge16 M$。无论其他条件如何，每个版本中该事件概率都不超过 $(2/3)^M$。差向量 $D$ 因此满足

$$
 \|D\|_p\le\|D\|_1^{1-\lambda}\|D\|_\infty^\lambda
       \le 2(2/3)^{\lambda M}\le\delta .
$$

最后对正则坐标和行类型取平均可用凸性。完全一致的直方图报告也可取为正版本的精确直方图，使两种输入同时可行。式 (8) 得证。

**可控制边长。** 这个证明无需拿 $\ell_p$ 范数对一般随机核作收缩。上界使用 $\ell_1$ 收缩，下界的高阶部分只要求固定图样的前 $M$ 个不同位置。由此也可用原稿第 661–695 行的压缩方法使最后这项构造的边长为 $\exp(O(M))$。令 $L'$ 取上面条件的最小倍数，故 $\log L'=O(M)$。将要控制的阶数改为 $M$，每个节点的经验直方图 TV 容差取

$$
          \xi=\min\{\delta/32,\widetilde g^2/256,(2/3)^M/4\}.
$$

有 $\log(1/\xi)=O(M)$。低阶两边比较的 $\ell_1$ 差额外至多 $4\xi$，高阶单格概率至多 $(2/3)^M+\xi$，代入上式仍小于容差。原稿的均值与协方差恢复保证仍成立。即使 $R=\infty$ 且 $p>1$ 也无须控制超过 $M$ 个位置的所有事件。

## 补充定理二　不同最优值首次可能出现的表长

只要求最优值不同，最短边长的量级可从 $\exp(\Theta(t))$ 收紧到 $\Theta(2^t)$。这两种写法允许的指数常数不同。上界仍可取半正则的正方形二元表，并同时给出共同唯一最优划分。以下先给简短的证明，再给一种增大差距的方法。

### 最小体积的等号仍不够

设两张表的两侧 $t$ 阶及以下联合计数一致，但最优值不同。记行数为 $N$。原稿已证明 $N\ge2^t$。若 $N=2^t$，两张表的行模式差的支撑必须是恰好 $2^{t+1}$ 个不同点，且每个点恰好出现一次，两个行多重集没有共同元素。将每位回答变成 $\pm1$。有某个大小为 $t+1$ 的坐标集上的乘积均值不同，否则由原稿支撑下界有 $N\ge2^{t+1}$。

记 $m=t+1$，投影到这 $m$ 位。投影的有符号差测度在立方体上的所有乘积系数中只有最高次可能非零，故等于均匀权重的某个非零倍数乘奇偶符号 $\prod_{i=1}^m z_i$。每个投影点必须有一个原行，点数相同，故每个投影点恰有一个原行。两表各取一种奇偶半部。

任一其余列是这些点上的 $\pm1$ 函数 $f(z)$。低阶相等意味着 $\mathbb E_z[(\prod_i z_i)f(z)\prod_{j\in J}z_j]=0$ 对所有 $|J|\le t-1$ 成立，此处 $z$ 在完整立方体均匀。因此 $f$ 只有常数和一次项。比较 $f^2=1$ 的一次和二次项可知它是常数或单个坐标乘一个符号。这与[最小 trade 的结构](https://arxiv.org/pdf/1810.02296#page=6)一致。

每行的中心化符号和写作 $a_0+\sum_i a_i z_i$，其中 $a_i$ 是该坐标两种符号的列数之差。因为另一侧的一阶观察已经给出每个标签行的肯定数，两种奇偶半部的行和分布相同。于是

$$
 0=\mathbb E_z\!\left[\left(\prod_i z_i\right)
                   \left(a_0+\sum_i a_i z_i\right)^m\right]
   =m!\prod_i a_i .
$$

至少一个 $a_i=0$。将这一位反号并把对应的两种列符号组等量交换，即给出两个表之间的行列置换，故最优值相同，矛盾。转置同理。于是只要任一边长不超过 $2^t$，最优值必然相同。此处不需要半正则。

### 一个边长小于 $42\cdot 2^t$ 的构造

取奇数 $m=2\lfloor t/2\rfloor+1$，$s=2^{m-1}$。先不做方向倍增。两侧各有 $s$ 个特殊点，依次为所有 $\prod_{j=1}^m w_j=1$ 的符号词。锚点包括位置 $j$ 的 $a_j$ 个副本，$A=\sum a_j$。锚点之间取值一，锚点 $j$ 对词 $w$ 取值 $w_j$，两个特殊点之间在两个版本上分别恒取 $+1$ 和 $-1$。最后按原稿倍增行列并转为二元表。

任意偶数阶乘积至多 $t$，若含奇数个特殊点，则锚点个数为奇数且不超过 $m-2$。约去重复位置后，非空真子集的乘积在奇偶半部均值为零。若含偶数个特殊点，乘积不变。奇数阶由方向消去。因此所有所需同侧联合分布完全一致。

令 $a_i=10\cdot2^{i-1}$ 对 $1\le i<m$ 成立，$a_m=10(s-2)$，$A=10(2s-3)$。若两端锚点标记和的绝对值都不超过 $s$，总分至多 $2s^2+2sA$，严格小于 $A^2-s^2$。但把锚点都取正，给词选择与

$$
                          H(w)=\sum_i a_i w_i
$$

同号的标记，已经有至少 $A^2-s^2$。故最优时一端的锚点标记和绝对值超过 $s$，强制另一端全部锚点同号，进而两端锚点全同号。固定为正。

将 $(w_i+1)/2$，$i=1,\ldots,m-1$ 依次作为二进制位，得整数 $k$ 从 $0$ 到 $s-1$ 各一次。若 $w_m=1$ 则 $H/10=2k-1$，若 $w_m=-1$ 则 $H/10=2k-2s+3$。端点 $k=0,s-1$ 都有 $w_m=1$。除 $k=0$ 外，$H$ 的符号都等于 $w_m$。故所有词的初定标记和为 $-2$。每个正奇数值在 $|H|/10$ 中至多出现三次，最小的 $r$ 个绝对值之和至少为 $10r^2/3$。最后一步可把每个奇数看作出现三遍，写 $r=3b+h$，则未乘十的和至少 $3b^2+(2b+1)h\ge r^2/3$。

若两边分别改 $r,l$ 个词的标记，混合块损失至少 $(20/3)(r^2+l^2)$。特殊块的分数变化绝对值至多 $4(r+l)+4rl\le6(r^2+l^2)$。两版都严格偏好原来的词标记。于是两张表有共同的唯一最优分组（允许同时反号）。在倍增之前 $n=A+s=21s-30$，倍增后的边长 $2n<42\cdot2^t$，两张表的收益相差 $4/n^2>0$。这一构造只用于确定边长的量级。

### 在同阶表长上保留至少 $c/t^2$ 的差异

以下取充分大的 $m$，有限小值沿用上一构造并缩小常数。选择最小偶数 $p$ 使得 $B=2^{p-1}\ge4\sqrt m$，故 $B<16\sqrt m$。另有 $q=m-p$ 为奇数且 $q\ge m/2$。仍用相同奇偶词，改变锚点分配。令 $\omega=\lceil C s/m\rceil$，$C$ 是足够大的绝对常数。取

$$
  a_i=B\omega\,2^{i-1}\quad(1\le i<p),\qquad
  a_p=B\omega(B-1),\qquad
  a_i=\omega\quad(i>p).
$$

则 $A=\omega[2B(B-1)+q]$ 介于 $4s$ 和 $C' s$ 之间。和上面相同，两端的锚点都被强制统一取号。取正号后考察 $H(w)$。写 $w=(x,y)$，前 $p$ 位产生

$$
       \frac{H(w)}{\omega}=2Bh+\sum_{i=1}^q y_i,
 \qquad
 h=\tfrac12\left[\sum_{i<p} 2^{i-1}x_i+(B-1)x_p\right].
$$

每个整数 $h$ 至多对应两个 $x$，$h=0$ 对应两个 $x$ 且都满足 $\prod_i x_i=-1$。固定 $x$ 后，$y$ 的奇偶符号等于 $\chi(x)=\prod_i x_i$。

**单点反集中。** 每个奇数值 $l$ 在 $H/\omega$ 中出现的次数至多

$$
  2\sum_{h\in\mathbb Z}\binom q{(q-l)/2+Bh}\ \le\
  2\left(\frac{2^q}{B}+2\binom q{\lfloor q/2\rfloor}\right)
       \lesssim s/m .
$$

约定越界的系数为零。第二步利用二项系数序列先增后减，两侧各去掉最靠近峰的一个取样点后，剩余每个取样点都由朝峰方向一个不交的长度 $B$ 区间的平均值控制。最后用 $s=B2^q$ 与中心二项系数界。因此最小的 $r$ 个 $|H|$ 之和至少 $c_0\omega\,r^2m/s$。又因这些绝对值至少为 $\omega$，和也至少为 $\omega r$。

**初定标记和。** 记 $U=\sum_w\operatorname{sgn} H(w)$。先对每个 $x$ 将尾部奇偶约束写成 $(1+\chi(x)\prod_i y_i)/2$。无奇偶权部分因整体反号而为零。带权部分由交替二项前缀求和得

$$
 U=\sum_x\chi(x)(-1)^{(q-1)/2+Bh}
                      \binom{q-1}{(q-1)/2+Bh}.
$$

$h=0$ 贡献同号的两份中心值。对 $h\ne0$，系数相对中心值至多 $\exp(-B^2h^2/(q-1))$，由阶乘比例的乘积取对数可得。因此其余项相对中心的总绝对值不超过 $4\sum_{j\ge1}e^{-16j^2}<1$。故 $|U|\asymp 2^q/\sqrt q\asymp s/m$。

两端改动 $r,l$ 个词时，特殊块分数变化至多 $2|U|(r+l)+4rl$。混合块的严格损失由上述两个绝对值下界取平均即可压过它，因为 $\omega\ge Cs/m$。这给出共同唯一最优解。倍增后边长 $O(2^t)$ 且两张表的收益之差 $U^2/(A+s)^2\gtrsim1/t^2$。当坚持边长为 $O(2^t)$ 时，能否达到 $\Omega(1/t)$，此处仍未解决。

## 独立合成核查和复现

使用根项目锁文件 SHA-256 前缀 fbc425c3b208，CPython 3.12.16 标准库。下方 Python 源码 SHA-256 前缀 954293d1cb01。受审稿哈希和源代码给出此次运行的版本。没有外部记录、训练、切分或随机抽样。可在仓库根目录直接执行。整数和有理数用于概率、联合直方图、标记组合和分数，指数、圆周取值和对数界用双精度直接比大小，未设容差。

为独立核查原来的 102 例，将每一个特殊词 $z$ 替换为 $w=\kappa(z)z$。$w$ 遍历全部乘积为正的五位词，每个恰一次，因为一对相反词只有一个多数正。把对应的行列方向也各自乘 $\kappa$ 就将两个特殊块变成常数 $+1,-1$。这是对两表做相同的行列重标。下方程序在原始 102 个带方向的行上对 21 类列的所有一至五阶子集建立每个直方图的全部格子。负方向是补事件，重复标签是相同坐标的复制，转置完全对称。最优值用两个混合块在固定锚点和、特殊点和下的最优贡献求得。合并乘上重复锚点组合数，同时验证解的总数。额外一个 78 例是先在五类锚点的正整数数量上做了小规模搜索再选定的，未证明它最小。

- 102 例与 78 例各通过 27,895 套直方图。原始分数分别为 $(1681,1609)$ 与 $(865,857)$，各两解。第六阶所查全肯定计数分别为 $(8,7)$ 与 $(11,10)$。
- 以二的幂分配的锚点的场值检验覆盖 $m=3,5,\ldots,17$。两种尺度的锚点按二项多重数算出 21 个 $m$ 的场值分布，最高为 257，核对标记和、有界点质量以及锚点规模。
- 402 个未放缩超几何切片比较、12 个局部化 TV 比较和 8 个 $\ell_p$ 过渡参数均通过。用三项递推得到多项式再换成二项阶乘矩，核对 2,037 个 Bernstein 系数。另用逐次加入一次抛掷的递推得到每个计数的傅里叶系数，在 648 组阶数和角度上逐频率求原稿式 (6) 的误差，再对各计数取绝对值求和，即在该角度对所有有界测试取极值。有限检查不代替证明。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0,1 uv run --offline --locked python -W error -B - <<'PY'
from itertools import combinations, product
from fractions import Fraction as Q
from collections import defaultdict
from math import comb, prod, exp, isqrt, ceil, lcm, cos, pi, log, sqrt
import sys

if not __debug__:
    raise SystemExit("enable assertions")
print(sys.version.split()[0])


def words(m):
    return [w for w in product((-1, 1), repeat=m) if prod(w) == 1]


def columns(m, a, sign):
    # plus-oriented columns as row bitmasks after relabeling special orientations
    W = words(m)
    n = sum(a) + len(W)
    groups = list(range(m))
    cols = []
    for col in groups + W:
        bits = []
        for j in groups:
            bits += [1 if isinstance(col, int) else col[j]] * a[j]
        bits += [(w[col] if isinstance(col, int) else sign) for w in W]
        mask = sum(1 << j for j, x in enumerate(bits) if x == 1)
        cols.append(mask | ((((1 << n) - 1) ^ mask) << n))
    return 2 * n, cols


def histogram(n, cols, I):
    full = (1 << n) - 1
    parts = [full]
    for i in I:
        parts = [mask & piece for mask in (cols[i], full ^ cols[i]) for piece in parts]
    return tuple(x.bit_count() for x in parts)


def checks(a):
    m = len(a)
    n, A = columns(m, a, 1)
    _, B = columns(m, a, -1)
    tests = 0
    for j in range(1, m + 1):
        for I in combinations(range(len(A)), j):
            assert histogram(n, A, I) == histogram(n, B, I)
            tests += 1
    G = [histogram(n, C, range(m + 1)) for C in (A, B)]
    print("side, histograms, separating all-ones counts", n, tests, G[0][0], G[1][0])
    assert G[0][0] != G[1][0]


checks([7] * 5)


def optimum(a):
    W = words(len(a))
    s = len(W)
    # For given total anchor sum h and special sum u, opposite mixed block
    # has best value R[h,u]. Keep count of maximizers including all twins.
    R = {}
    for p in product(*(range(k + 1) for k in a)):
        h = [2 * i - j for i, j in zip(p, a)]
        n = prod(comb(k, r) for k, r in zip(a, p))
        F = sorted((sum(x * y for x, y in zip(w, h)) for w in W), reverse=True)
        val = -sum(F)
        for r in range(s + 1):
            if r:
                val += 2 * F[r - 1]
            ways = n
            if 0 < r < s and F[r] == F[r - 1]:
                ways *= comb(F.count(F[r]), r - F.index(F[r]))
            key = sum(h), 2 * r - s
            if key not in R or R[key][0] < val:
                R[key] = val, ways
            elif R[key][0] == val:
                R[key] = val, R[key][1] + ways
    for sign in (1, -1):
        best = ways = 0
        for (h, u), (v, c) in R.items():
            for (k, w), (z, e) in R.items():
                val = h * k + v + z + sign * u * w
                if val > best:
                    best = val
                    ways = 0
                if val == best:
                    ways += c * e
                    arg = h, u, k, w
        print("sign, raw maximum, multiplicity, sums", sign, best, ways, arg)
        assert ways == 2
        yield best


assert list(optimum([7] * 5)) == [1681, 1609]
assert list(optimum([3, 3, 3, 4, 10])) == [865, 857]
checks([3, 3, 3, 4, 10])

# Independent checks of the dyadic anchor construction, exact integer fields
for m in range(3, 18, 2):
    s = 1 << (m - 1)
    a = [10 * (1 << j) for j in range(m - 1)] + [10 * (s - 2)]
    H = [sum(x * y for x, y in zip(a, w)) for w in words(m)]
    assert sum((1 if h > 0 else -1) for h in H) == -2
    cum = 0
    for r, h in enumerate(sorted(map(abs, H)), start=1):
        cum += h
        assert 3 * cum >= 10 * r * r
    if m <= 5:
        n = sum(a) + s
        checks(a)
    print("dyadic", m, sum(a) + s, "undoubled, least absolute field", min(map(abs, H)))


# Direct rational checks of all-order error over observed anchor position counts
# up to a fixed r. No binomial iid approximation in these comparisons.
def source(d):
    z = [1, 8] + [32 * k for k in range(1, d)]
    denominators = [i * prod(i * i - j * j for j in z if j != i) for i in z]
    c = lcm(*denominators)
    w = [(-1) ** d * (c // h) for h in denominators]
    assert w[0] > 0 and 3 * sum(w) > 2 * sum(map(abs, w))
    assert sum(abs(h) * x for x, h in zip(z, w)) < 3 * sum(map(abs, w))
    return z, w


def slice_diff(d, u, L, r):
    # Probability difference for a fixed sign-pattern with j positive letters
    # and last special signal fixed +. Condition on the row being special.
    z, w = source(d)
    V = sum(map(abs, w))
    U = L // (64 * d * u)
    assert U * (64 * d * u) == L
    # mean S_i = z_i/(32du)
    P = [L // 2 + U * y for y in z]
    q = []
    for j in range(r + 1):
        num = sum(h * comb(p, j) * comb(L - p, r - j) for h, p in zip(w, P))
        q.append(Q(num, V * comb(L, r) * comb(r, j)))
    # The two last signs give equal and opposite differences. TV = half l1.
    q = [(x - y) / 2 for x, y in zip(q, reversed(q))]
    return max(map(abs, q)), sum(comb(r, j) * abs(x) for j, x in enumerate(q))


tests = 0
for d in range(1, 13):
    for r in range(5 * d + 1):
        gap, tv = slice_diff(d, 1, 64 * d, r)
        assert (gap == 0) == (r <= 2 * d)
        assert 0 <= gap <= tv <= 1
        assert float(gap) <= exp(-d / 8)
        tests += 1
print("pattern cases", tests)
tvchecks = 0
for d in (5, 7, 9, 11):
    delta = Q(8, 1 << d)
    for R in (2 * d + 1, 4 * d, 8 * d):
        u = 1 + isqrt((64 * R) // d)
        L = 64 * d * u * (3 + 65536 * d * d * u * u + 8 * R * R * (1 << d))
        gap, tv = slice_diff(d, u, L, R)
        assert 0 < gap <= tv < delta
        tvchecks += 1
print("localized TVs", tvchecks)

# Verify exact Bernstein elevation by direct recurrence and test the
# smoothed Fourier cutoff on the worst bounded test at selected angles.
B = F = 0
for R in (2, 3, 5, 10, 16, 32, 48):
    T0 = [1]
    T1 = [-1, 2]
    for j in range(R // 2 + 1):
        for k in range(R + 1):
            b = sum(T0[z] * Q(comb(k, z), comb(R, z)) for z in range(len(T0)))
            assert abs(b) <= 4 * exp(2 * j * j / R)
            B += 1
        extra = [0] * (len(T1) + 1)
        for h, w in enumerate(T1):
            extra[h + 1] += 4 * w
            extra[h] -= 2 * w
        for h, w in enumerate(T0):
            extra[h] -= w
        T0, T1 = T1, extra
    # Fourier coefficients of each Bin(R,(1+cos u)/2) point mass by recurrence
    coeff = {(0, 0): 1}
    for _ in range(R):
        update = defaultdict(int)
        for (j, k), c in coeff.items():
            for l in (0, 1):
                update[j + l, k] += 2 * c
                for e in (-1, 1):
                    update[j + l, k + e] += (2 * l - 1) * c
        coeff = update
    for d in range(isqrt(R - 1) + 1, R // 2 + 1):
        for b in range(18):
            angle = pi * b / 17
            value = sum(
                abs(
                    2
                    * sum(
                        coeff[j, k] * min(1, (k - d) / d) * cos(k * angle)
                        for k in range(d + 1, R + 1)
                    )
                )
                / 4**R
                for j in range(R + 1)
            )
            assert value < 4 * exp(-d * d / (2 * R))
            F += 1
print("Bernstein coefficients", B, "cutoff worst test angles", F)
# Interpolating norm checks. Specified powers of two for delta. r=M and M+1
# give direct checks of the two proof branches on exact hypergeometric counts.
cases = 0
for d in (5, 7):
    delta = Q(8, 1 << d)
    H = log(1 / delta)
    for lam in (1, 0.5, 0.25, 0.125):
        M = ceil(8 * H / lam)
        u = ceil(8 * sqrt(M / d))
        l = 64 * d * u
        L = l * (1 + ceil((1 + 64 * (32 * d * u) ** 2 + 16 * M**2 / delta) / l))
        gap, tv = slice_diff(d, u, L, M)
        assert 0 < 2 * tv < delta
        gap, tv = slice_diff(d, u, L, M + 1)
        assert gap <= Q(2, 3) ** M and 2 * float(gap) ** lam < delta
        cases += 1
print("norm transitions", cases)
# Heavy and light anchors. Enumerate the signed field histogram using binomial
# multiplicities on the constrained tail, then check the field bounds.
tested = 0
for m in list(range(17, 52, 2)) + [65, 129, 257]:
    p = 2
    while (1 << (p - 1)) ** 2 < 16 * m:
        p += 2
    q = m - p
    M = 1 << (p - 1)
    assert q >= m / 2 and M < 16 * sqrt(m)
    cnt = defaultdict(int)
    for x in product((-1, 1), repeat=p):
        h = (sum(v << i for i, v in enumerate(x[:-1])) + (M - 1) * x[-1]) // 2
        for j in range(int(prod(x) < 0), q + 1, 2):
            cnt[2 * M * h + q - 2 * j] += comb(q, j)
    s = 1 << (m - 1)
    assert sum(cnt.values()) == s and not cnt[0]
    U = abs(sum((1 if x > 0 else -1) * n for x, n in cnt.items()))
    assert comb(q - 1, (q - 1) // 2) <= U <= 3 * comb(q - 1, (q - 1) // 2)
    c = 1000
    omega = (c * s + m - 1) // m
    assert max(cnt.values()) * m <= 10 * s and U * m <= 10 * s
    assert 2 * M * (M - 1) * omega > 4 * s
    tested += 1
print("two-scale exact fields", tested)
PY
~~~
