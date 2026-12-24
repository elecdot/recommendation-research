# 一次随机标记的中间幅度

2026-12-25 · 委托内数学审阅与新推导 · 基线 6e66108 · [第一稿](referee-tags.md) SHA-256 前缀 e5f020a04e6c · [第二稿](referee-tags2.md) b69bda843b22 · [原模型](onset.tex) · [单表定理](marginal.tex)

## 对第二稿的独立审查

(A)–(E) 成立。需要保留两个最大值各自取遍所有反应表、标记不反馈、无放回和 $T=m$ 的条件。以下为我认为最容易导致误用的细节。

- **(A)** 固定互异报告前缀 $h$ 时，末位差 $q^h$ 对整表换色变号的规则由指示列对常数列取商给出。这里仍是同一个 $h$，不随表换色。在标记较早位置 $s$ 时，末位重复 $h_s$ 的联合差恰为 $-v_{h,h_s}$，缺色为其相反数。重复其他颜色时交换两位置不动标签。重复前缀本身即使有联合标签差也只会增加 TV。换色平均后再取最大值给 $2/m$，在固定表上不能省去平均。重实现时 $c$ 的预算按无序集合计，$m!$ 个互异前缀各贡献整族 $q$ 的 $1/m!$，可以同时取等。
- **(B)、(C)** 投影到末位报告和标签已迫使类内核混合相等。给定抽象路径且表是目标表时，各代表仍独立，正负支撑不交保证无放回，同类正负标签边际相同保证任意路径的标签乘积律只按报告变化。在其他表上只能先给定代表，再用逐表报告匹配。两种条件化次序有别。每个相关类至少能容纳一条带正负号的真依赖，由单表预算可同时等幅搬移。对归一化 Vandermonde 核，相关类至少占 $r+2$ 件，计数要扣除每个类本来就需要的一件。该阈值只针对特定表上的完全不可见。
- **(D)** 禁区的乘积求和界用 $4r2^{-\lambda}\le k/16$，最后常数余量为 $(1/3-2/100)\log 2-6/100-1/16>0$。对数凹性给 $\log(1+\tau^2 v^2/8)\ge(\tau^2/8)\log(1+v^2)$。导数界、行一范数至多二和整数格点处的精确消去分别处理主项、余项与 $\tau>1$ 分支。三者均不要求逐表精确匹配。
- **(E)** 同桶内减去公共向量只改变标量乘法项。三对角分层时末端以一次性尾投影封口。对于收缩 $A$，$\||A|\|_{2\to2}\le\|A\|_{\rm F}$，因而归一化确实只损失 $B(r,p-1)^{(m-1)/2}$ 和固定常数。次数 $p$ 要随 $\gamma$ 变小。式 (E) 不能直接取随 $n$ 趋零的 $\gamma$。

## 新结果

保持第一稿的 $m\ge2,n\ge m+1,r\ge1$，$K_i\in\Delta^r$ 及固定的标记位置。记 $\eta$ 为报告串连标签的最大总变差，$R$ 为末位身份的最大总变差，$R_*=2b_*/[2+(m-1)b_*]$，$b_*=\min(m,n-m)$。记

$$
 B(r,u)=\binom{r+u}u,\quad d=\min\{u\ge1:B(r,u)\ge n\},
 \quad k=\min(r,d),\quad \delta=\sqrt k/d,
$$
$$
 J=d\log(1+r/d),\qquad D=\log(1+r/k),\qquad p=\log(2/\rho).
$$

$J\asymp kD$。设 $0<\rho\le R_*$，$\mathcal V(\rho)=\sup_K\inf_{R\ge\rho}\eta/R$。下确界可取任意两臂，也可要求逐表精确匹配报告。对于每个固定 $C$，有

$$
 \boxed{\quad r\le C d\quad\Longrightarrow\quad
 \mathcal V(\rho)\asymp_{m,C}
 \max\{1/d,\delta/\sqrt p\}.\quad} \tag{1}
$$

特别地，$r\asymp\log n$ 且 $\rho=1/\log n$ 时，结果是 $1/\sqrt{\log n\log\log n}$ 量级。第二稿 (D) 已给出统一下界。这里的新内容是**对任意核**给出带幅度保证的反例。对不限制 $r$ 的问题，结合第 6 步与后文 (12) 有

$$
 \max\{1/d,\delta/\sqrt p\}
 \ \lesssim_m\ \mathcal V(\rho)
 \ \lesssim_m
 \max\left\{\frac1d,\ \min\left\{
       \frac{\delta}{\sqrt{\log(2+p)}},\frac{\delta D}{\sqrt p},\frac{kD}{dp}\right\}\right\}. \tag{2}
$$

常数不随 $n,r,\rho$ 变化。因此当 $k\to\infty$ 且 $\rho\to0$ 时总有 $\mathcal V(\rho)=o(\delta)$。下文直接构造满足幅度要求的策略对。单纯把未缩放的张量范数做大不能保证 $R\ge\rho$。

### 1. 找到同时控制所有线性检验的集合

先设 $k$ 足够大。和第一稿一样，在前 $r$ 个坐标以 $q=\lfloor(d-1)/16\rfloor$ 的分母向下取整分桶，取最大桶 $S_0$。由第二稿 (E)，$\log|S_0|\ge J/2$。将每行 $K_i$ 前 $r$ 坐标减去共同量化下端点，除以 $c=\min(1,r/q)$，最后一项补足到一，记为 $u_i$。于是 $K_i-K_j=c(u_i-u_j)$。对 $\nu=(1/(2r),\ldots,1/(2r),1/2)$ 有 $\mathrm{KL}(u_i\|\nu)\le H=\log(2\max(1,r/q))$。

在非空 $S\subset S_0$ 上最大化
$$
 \mathrm{KL}(\bar u_S\|\nu)+\lambda\log|S|,
 \qquad \lambda=4H/J.
$$
其中横杠为等权平均。与 $S_0$ 比较知 $N=|S|\ge e^{J/4}$。对任意非空真子集 $T\subset S$，把 $T$ 和 $S\setminus T$ 的最优性不等式按大小加权，令 $w=|T|/N$。相对熵链式分解给出
$$
 w\,\mathrm{KL}(\bar u_T\|\bar u_S)
 \le \lambda[-w\log w-(1-w)\log(1-w)]\le\lambda w\log(e/w).
$$
这样消掉了相对熵差中的一次项。用 Pinsker 不等式于正、负两个尾集，注意 $c^2\lambda\lesssim \delta^2$，得到对每个 $\|z\|_\infty\le1$，
$$
 X_i=(K_i-\bar K_S)\cdot z,\quad
 \frac1N\#\{i\in S:|X_i|>v\}\le 2e\exp(-c_0v^2/\delta^2),
 \qquad |X_i|\lesssim k/d. \tag{3}
$$
此处 $c_0>0$ 为绝对常数。特别地，对任意非负数 $a_i$，若 $\sum_i a_i\le1$ 且 $\max_i a_i\le M/N$，$M\ge1$，积分 (3) 得
$$
 \sum_i a_i X_i^2\lesssim\min\{(k/d)^2,\delta^2\log(2M)\}. \tag{4}
$$
权重可依赖 $z$。这是下面把矩阵估计改为依赖幅度估计的关键。

### 2. 同时缩放两个次数的求值矩阵

取充分小的绝对常数 $a>0$，令 $l=\lfloor ak\rfloor$。取整数 $1\le h\le l$。记
$$
 t=B(r,l),\qquad u=B(r,l+h),\qquad b=u/t.
$$
如第二稿 (E) 的二项式上界，可以固定 $a$ 使 $u\le e^{J/100}$。并且
$$
 b=\prod_{j=1}^h(1+r/(l+j))\le \exp(C_0 hD). \tag{5}
$$

可先假定核处于一般位置，使次数 $l,l+h$ 的多项式求值矩阵任取与列数相同的行都线性独立。确实，在单形内点上逐行选取时，单项式独立性保证每个指定子式是非零多项式。有限多个非零多项式的共同非零集合稠密。先扰动全体核再做第 1 步。最后取趋于原核的序列和一对策略的收敛子列即可。有限的树上可以用各历史处的概率单形参数化策略，最大值只取遍有限张表，匹配条件和结论都对极限封闭。

对 $j\ge0$，令 $V_j$ 是前 $r$ 个坐标的总次数不超过 $j$ 的多项式求值空间，全部空间都再乘同一个正对角矩阵 $\operatorname{diag}(e^{y_i/2})$。记相应正交投影为 $Q_j$。可以选 $y$ 使
$$
 P=Q_l,\qquad w_i=P_{ii}>0,\qquad
 w_i\le 2t/N,\qquad (Q_{l+h})_{ii}\le 2u/N . \tag{6}
$$
为证明这一点，令 $F_j$ 是未缩放的单项式矩阵，$t_j=B(r,j)$。在 $\sum y_i=0$ 上最小化
$$
 \sum_{j\in\{l,l+h\}}\frac1{t_j}\log\det
       (F_j^\top\operatorname{diag}(e^y)F_j).
$$
由 Cauchy–Binet，每一项的行列式都是全部 $t_j$ 元子集的 $\exp(\sum_{i\in T}y_i)$ 的严格正权和。$1\le t_j<N$ 时，零和单位球面上最大的这样的子集和有严格正的最小值，所以最小值达到。逐坐标求导得 $w_i/t+(Q_{l+h})_{ii}/u=2/N$，从而 (6) 成立。

### 3. 用两个投影的逐项积控制总质量

在 $\mathbb R^N$ 上令
$$
 A=\frac1h\sum_{j=l}^{l+h-1}Q_j,\quad W=\operatorname{diag}(w_i),
 \quad B=W^{-1}(P\circ A),
$$
其中 $\circ$ 是矩阵逐项积。以下向量空间的内积为 $\langle f,g\rangle_w=t^{-1}\sum_i w_i f_i g_i$。用 $F_f=\operatorname{diag}(f)P$，有
$$
 \langle f,Bg\rangle_w=t^{-1}\operatorname{tr}(F_f^\top A F_g),
 \qquad t^{-1}\|F_f\|_{\rm F}^2=\|f\|_w^2.
$$
故 $B$ 是此内积下的自伴收缩。因 $AP=P$，$B\mathbf1=\mathbf1$。取 $\xi>0$ 为仅依赖 $m$ 的小常数，保留 $G=\{i:w_i\ge\xi t/N\}$。在 $G$ 上取 $B$ 的子矩阵 $C$，也可理解为在两侧把 $G$ 外的行列置零。对 $i\in G$ 由逐行 Cauchy 不等式，
$$
 \sum_{j\in G}|C_{ij}|\le
 \sqrt{(A^2)_{ii}/w_i}\le\sqrt{2b/\xi}=H_1. \tag{7}
$$
第一稿只用 $A$ 时同样的计算会依赖整个大秩。这里归一化代价只依赖两层的秩比。$C$ 仍是收缩，$\|C\mathbf1-\mathbf1\|_w\le2\sqrt\xi$，因为舍弃的 $w/t$ 质量至多 $\xi$。

### 4. 交换子只在链条需要的输入上估计

令 $X=\operatorname{diag}(X_i)$。若 $f,g$ 支撑在 $G$ 上，$\|f\|_w,\|g\|_w\le1$ 且 $\|f\|_\infty,\|g\|_\infty\le H_1^m$，则
$$
 |\langle f,[C,X]g\rangle_w|
 \lesssim_m h^{-1}\min\{k/d,\delta\sqrt{1+\log b}\}. \tag{8}
$$
确实，左侧等于 $t^{-1}|\operatorname{tr}(F_f^\top [A,X] F_g)|$。令 $E_j=Q_j-Q_{j-1}$，对 $l\le j<l+h$，
$$
 [Q_j,X]=E_j X E_{j+1}-E_{j+1} X E_j .
$$
因为 $X$ 和共同缩放交换，又是坐标的仿射乘法，所以该恒等式不受缩放影响。对一条偏对角线求和再用 Cauchy 得
$$
 \frac1t\left|\sum_{j=l}^{l+h-1}
   \operatorname{tr}(F_f^\top E_j X E_{j+1}F_g)\right|
 \le \left(\sum_i a_i X_i^2\right)^{1/2},\qquad
 a_i=\frac1t\sum_{j=l}^{l+h-1}\|e_i^\top E_{j+1}F_g\|_2^2.
$$
这里 $e_i$ 为坐标向量。正交性给 $\sum_i a_i\le1$，而 $\|F_g\|_{2\to2}\le H_1^m$ 给
$$
 a_i\le H_1^{2m}(Q_{l+h})_{ii}/t\le 2b H_1^{2m}/N .
$$
用 (4)，再交换 $f,g$ 控制另一条偏对角线，最后除以 $h$ 得 (8)。这是针对输入的双线性估计，没有断言交换子的整个谱范数有同样改进。

### 5. 做成可执行策略并检查幅度

以下把 $C$ 当作 $G$ 上的矩阵。在 $G$ 上令 $\mathcal U=\operatorname{span}(\mathbf1,\operatorname{im} C)$。逐项积的秩至多两矩阵秩的积，故 $\dim\mathcal U\le 1+tu$。选出 $m$ 个 $[-1,1]^G$ 内的向量 $\sigma_j$。要求每个 $v=\sigma_j$ 或 $v=\sigma_j\sigma_s$（$s<j$，逐项相乘）满足
$$
 \langle v,ab\rangle_w=0\quad (a,b\in\mathcal U).
$$
依次选立方体与线性约束相交后的一个顶点。第 $j$ 次最多 $j(1+tu)^2$ 个坐标未饱和。由 (6) 这些坐标在 $w/t$ 下的总质量至多 $2m(1+tu)^2/N=o(1)$，对充分大的 $k$ 可取为至多 $\xi$。自伴性给 $Cv=0$ 和 $C\operatorname{diag}(v)C=0$。

对 $m$ 个输入向量取多线性型
$$
 H(f_1,\ldots,f_m)=
 \langle \sigma_1 f_1,
 C\operatorname{diag}(\sigma_2 f_2)C\cdots
 \operatorname{diag}(\sigma_{m-1} f_{m-1})C(\sigma_m f_m)\rangle_w .
$$
当 $m=2$ 时只有两个端点和中间一个 $C$。令 $T$ 是全部输入排列按奇偶符号求和，扩张到 $G$ 之外时系数为零。各位置常数输入都给零，交替保证无重复。代入 $f_j=\sigma_j$，只有恒等置换能贡献。把 $C$ 扩为舍弃处为零的矩阵，把各 $\sigma_j$ 在舍弃处补零。每个 $\sigma_j^2$ 的乘法算子和 $C$ 都是收缩，作用于 $\mathbf1$ 后与 $\mathbf1$ 的距离分别至多 $\sqrt{2\xi}$ 和 $2\sqrt\xi$。由逐项替换与三角不等式，恒等置换的值至少为 $1-m\sqrt{2\xi}-2(m-1)\sqrt\xi\ge1/2$，只需开始时固定足够小的 $\xi=\xi_m$。因此 $\|T\|_\square\ge1/2$。

对同一排列把 $M_z$ 从一个位置移往另一个位置。共同标量项相消。每跨一个 $C$ 用一次 (8)，两端是其余收缩对模长至多一的输入做乘法或施加 $C$，故 $w$ 范数至多一，且由 (7) 最大模长至多 $H_1^m$。截到 $G$ 上不改变缩并。固定 $m$ 后得到
$$
 \sup_{a,b,z}\|T(M_z^{(a)}-M_z^{(b)})\|_\square
 \lesssim_m h^{-1}\min\{k/d,\delta\sqrt{1+\log b}\}.
$$
沿 $H$ 展开全部系数的绝对值，按行反复使用 (7)，$T$ 的有序一范数至多 $m! H_1^{m-1}$。故用[第一稿 (2)](referee-tags.md) 把 $T$ 缩放为有序一范数二，实施为只改一行的逐表匹配策略对，得到
$$
 R\ge c_m e^{-C_m hD},\qquad
 \frac{\eta}{R}\lesssim_m
 \min\left\{\frac{k}{dh},\delta\sqrt{D/h}\right\}. \tag{9}
$$
这里已代入 (5)。缩放不改变比值。

### 6. 选取次数

若 $k$ 有界，用第一稿 $R_*$ 的反例即可。否则，当 $p$ 小于仅依赖 $m$ 的充分大常数乘 $D$ 时，也用该反例。其余取 $h=\min\{l,\lfloor c'_m p/D\rfloor\}$，$c'_m$ 足够小，使 (9) 的第一式至少为 $\rho=2e^{-p}$。当 $h=l$ 时 (9) 的第二式给 $O_m(1/d)$，否则给 $O_m(\min\{k D/(dp),\delta D/\sqrt p\})$。总可以另取 $R_*$ 的反例，所以得到 (2) 中把 $\delta/\sqrt{\log(2+p)}$ 换成 $\delta$ 的版本。当 $r\le C d$，$D$ 有仅依赖 $C$ 的上下界，遂得 (1)。

## 大字母表的一类可精确求阶的核

(2) 中 $D$ 无界时还不能给一般的等价式。这里再验证一个容易拿来尝试超出 (1) 的候选设计。让 $r/k$ 很大，把标签分成 $8k$ 个大组。每件物品在每组独立随机选一个符号，只在这些选中的符号上等分质量。这种设计允许任意复杂的组内标签检验。**以趋于一的概率，它在所有幅度上仍只有 $\max\{1/d,\delta/\sqrt p\}$ 量级的保证。** 这既是达到第二稿 (D) 量级的一个设计，也是对该设计本身的反例，不提供任意大字母表核的上界。

以下令 $k=d$，$L=8k$，$q=\lfloor(r+1)/L\rfloor$，$\log q\ge 16$，$k\to\infty$。剩余标签不使用。抽取独立均匀字 $a_i\in[q]^L$，令每个 $K_i$ 在 $(s,a_{is})$ 上各放 $1/L$。这里 $L$ 只表示字长。由 $B(r,k-1)<n\le B(r,k)$ 有 $q^{k-1}\le n\le (32q)^k$。任意两字相同至少一半位置的概率至多 $2^L q^{-L/2}$，乘 $n^2$ 仍趋零。在最小距离大于 $L/2$ 时，取分母 $L$ 用第二稿 (D) 的一次随机相位，整数差向量中至少有 $L$ 个 $\pm1$，就得全幅度下界。

### 小次数下的近似正交

在均匀积空间 $[q]^L$ 中，按坐标将函数分解为常数与零均值空间的张量积。一个分量的次数为零均值坐标的个数。设 $l=\lfloor k/32\rfloor$，$U$ 把次数至多 $l+1$ 的函数在 $n$ 个字上求值，值域使用均匀概率内积。定义域的维数
$$
 b_0=\sum_{j=0}^{l+1}\binom Lj(q-1)^j\le q^{k/8}
$$
对充分大的 $k$ 成立，用 $\binom Lj\le(eL/j)^j$ 即可。在任意正交归一基中，单字的求值向量平方范数都是 $b_0$，由字母置换对称性和取平均可知。独立性于是给
$$
 \mathbb E\|U^*U-I\|_{\rm F}^2= b_0(b_0-1)/n .
$$
故以趋于一的概率，$\|U^*U-I\|_{2\to2}\le \varepsilon=q^{-k/8}$。以下只需满足此条件的确定字集，特别是所用阶数内完全正交的情形。对 $|S|\le l$ 和任意给定的坐标模式，作用在该模式指示函数上可知，相符的经验比例在 $(1\pm\varepsilon)q^{-|S|}$ 之间。

### 低次投影的有符号插值

在积空间中令 $Q_S$ 为只保留 $S$ 内坐标的条件期望。对 $0\le\theta\le\theta_0$ 定义
$$
 T_\theta=\sum_{|S|\le l}\theta^{|S|}(1-\theta)^{L-|S|} Q_S .
$$
这里 $\theta_0>0$ 取足够小的绝对常数。每项在字集上的矩阵 $(UQ_SU^*)_{ij}=q^{|S|}\mathbf1_{a_{i,S}=a_{j,S}}/n$ 都非负，行和至多 $1+\varepsilon$。因此 $UT_\theta U^*$ 也有这一界。在次数 $j$ 上，若不截断，特征值就是 $\theta^j$，因为要保留所有 $j$ 个活跃坐标。截断造成的特征值误差统一不超过
$$
 \mathbb P\{\operatorname{Bin}(L,\theta)>l\}
 \le \binom L{l+1}\theta_0^{l+1}\le e^{-c_1 k}
$$
其中 $c_1>0$。对 $j>l$ 取特征值零。

对整数 $1\le h\le c_2 k$ 构造支撑在 $[0,\theta_0]$ 的有符号测度 $\alpha$，满足
$$
 \int \theta^j\,d\alpha=(1-j/h)_+,\qquad 0\le j\le2h,\qquad
 \|\alpha\|_{\rm TV,abs}\le (C_1/\theta_0)^h .
$$
此处 TV,abs 表示总绝对质量。具体地在 $x_s=s/(2h)$，$s=0,\ldots,2h$，作 Lagrange 插值。第 $s$ 个基多项式的系数绝对值之和至多 $2^{2h}(2h)^{2h}/[s!(2h-s)!]$，再对 $s$ 求和至多 $(4e)^{2h}$。把线性泛函 $x^j\mapsto (1-j/h)_+\theta_0^{-j}$ 作用到基多项式，所得数放为 $\theta_0 x_s$ 的权重即成。可取 $C_1=(4e)^2$。

取 $T=\int T_\theta\,d\alpha$，特征值为 $w_j$。令 $C_1\theta_0<1/4$，再缩小 $c_2$ 使 $2h\le l$ 且 $(C_1/\theta_0)^h e^{-c_1 k}\le e^{-c_1 k/2}$。在 $j\le2h$ 时 $w_j$ 与 $(1-j/h)_+$ 的误差至多 $e^{-c_1 k/2}$。在 $j>2h$ 时 $|w_j|\le4^{-h}\theta_0^{j-2h}$，此处直接用截断前的非负特征值上界。因此
$$
 \|T\|\le1+e^{-c_1 k/2},\qquad
 \sup_{0\le j\le l}\sqrt{j+1}|w_j-w_{j+1}|\lesssim h^{-1/2}.
$$

### 乘法与实现

把 $M_z$ 提升为积空间上的乘法 $M$，乘数为 $L^{-1}\sum_s z_{s,a_s}$。一次乘法使次数至多升降一阶。从第 $j$ 次到第 $j+1$ 次的块的范数至多 $\sqrt{(j+1)/L}$。确实，固定输出坐标集 $B$，只有 $B\setminus\{s\}$，$s\in B$，这些来源可贡献，每个映射范数至多 $1/L$。Cauchy 不等式付出 $j+1$ 的平方范数因子后，每个输入集又被计至多 $L$ 次。反向块由自伴性控制。于是 $\|[T,M]\|\lesssim 1/\sqrt{Lh}$。

令 $A=UTU^*$。由于 $T$ 的像只到 $l$ 次，乘一次后仍在 $U$ 的定义域内，故 $[A,M_z]=U[T,M]U^*$ 精确成立。$A$ 的谱范数至多 $1+o(1)$，$\|A\mathbf1-\mathbf1\|_2=o(1)$（均匀概率内积），绝对行和至多 $(1+\varepsilon)(C_1/\theta_0)^h$。最后一个界使用插值测度，直接用秩会多出大字母表代价。

用第 5 步的构造，把 $C$ 换为 $A$，使用全部物品与均匀内积。$m$ 固定，$m(1+b_0)^2/n=o(1)$，故顶点的未饱和比例趋零。收缩的范数界放宽为 $1+o(1)$ 只给固定长度的链多乘 $1+o(1)$。得到 $R\ge c_m e^{-C_m h}$ 和 $\eta/R\lesssim_m 1/\sqrt{kh}$。按 $h\asymp_m\min(k,p)$ 取足够小的常数，$p$ 有界时另用第一稿的固定幅度构造，结论成立。近似正交和最小距离两个事件与 $h$ 无关，所以对所有 $\rho$ 同时成立。

### 去掉预先分组的要求

还可令每件物品独立从 $r+1$ 个标签中无放回均匀选 $L$ 个，所选标签等权。为缩短估计取 $\log q\ge64$。固定第一件的支撑，其任意指定的 $L/2$ 个标签同时出现在第二件支撑中的概率不超过 $(L/(r+1))^{L/2}\le q^{-L/2}$。故所有物品对的交集小于一半仍以高概率成立，给出同一下界。

反向只需找到足够多件可按上节分析的物品。事先固定 $L$ 个互不相交的 $q$ 元组。某件在每组恰有一个标签的概率为
$$
 \frac{q^L}{\binom{r+1}L}\ge
 \left(\frac{q}{e(q+1)}\right)^L\ge e^{-2L}.
$$
保留下来的件数以趋于一的概率至少为 $n e^{-2L}/2\ge q^{k/2}$，用独立性和方差界即得。条件在保留索引上，留下的字独立均匀。将上节求值算子的样本量换为保留件数，误差阈值改为 $q^{-k/16}$ 即可。次数和策略幅度完全不变，未留下的物品不用查询。这表明即使取消预先的乘积结构，通常的等权稀疏随机选择仍不能超过 (1) 的量级。

## 不要求正交投影的另一条检验途径

下面给出一般剩余问题的有限维对偶形式。它允许任意有符号系数，尤其适合尝试绕过 (5)。对**固定**核，记 $\mathcal V_K(\rho)$ 为不对核取上确界的比值。对 $t\in\{m,m+1\}$，在所有有序、互异 $t$ 元组上取下面这些函数的凸包 $\mathcal F_t$，
$$
 i\longmapsto ((K_{i_a}-K_{i_b})\cdot z)\prod_{j=1}^t f_j(i_j),
 \qquad a\ne b,\quad z,f_j\text{ 逐坐标取 }\pm1 .
$$
对 $M\ge1$ 定义
$$
 E_t(M)=\min_{\sum_i A(i)=1,\ \sum_i|A(i)|\le M}
             \max_{F\in\mathcal F_t}\sum_i A(i)F(i).
$$
这里 $A$ 也只在互异元组上定义，无交替或零边界要求。有限博弈的极小极大定理立即给出
$$
 E_t(M)=\max_{F\in\mathcal F_t}
 \left[\min_i F(i)-\frac{M-1}2\big(\max_i F(i)-\min_i F(i)\big)\right]. \tag{10}
$$
因为在固定 $F$ 下，可以把正质量 $(M+1)/2$ 放在最小处，负质量 $(M-1)/2$ 放在最大处。$E_t$ 随 $t$ 不减，把一个元组的末项求和即可。两种策略范围都满足，对 $0<\rho\le c_m$，
$$
 E_m(C_m/\rho)\ \lesssim_m\ \mathcal V_K(\rho)
 \ \lesssim_m\ E_{m+1}(c_m/\rho). \tag{11}
$$

**左边。** 若 $\eta/R$ 已是正常数量级，用 $E_m\le2$。否则由第一稿 (1) 有一行 $D_h$ 和符号输入使得 $D_h(f_1,\ldots,f_m)\ge c'_m R$。把该行逐项乘上 $\prod_j f_j(i_j)$，再除以这个正缩并值，就得到一范数至多 $2/(c'_m R)$ 的 $A$。与 $\mathcal F_m$ 的配对按第一稿 (1) 至多 $C'_m\eta/R$。

**右边。** 取达到 $E_{m+1}(M)$ 的 $A$。独立均匀地给每件分配 $m+1$ 个角色之一，只保留第 $j$ 件恰是角色 $j$ 的元组。保留的有符号总质量期望为 $(m+1)^{-(m+1)}$，固定一次达到至少该值的分配。给每个保留元组按 $A(i)$ 加入其有向单形边界，记所得交替零边界张量为 $T$。其有序一范数至多 $(m+1)!M$。按顺序测试前 $m$ 个角色的指示函数，只有删去最后角色的面能贡献，故 $\|T\|_\square\ge(m+1)^{-(m+1)}$。每个面每种排列上的标签差检验，都只是给原 $m+1$ 个输入乘角色指示函数，删去的位置单用该指示函数。逐坐标在 $[-1,1]$ 内的输入是符号输入的凸组合。所以各项至多 $E_{m+1}(M)$，总和只多一个仅依赖 $m$ 的因子。用第一稿 (2) 实施，得到 $R\ge c_m/M$ 与 $\eta/R\lesssim_m E_{m+1}(M)$，取 $M=c_m/\rho$ 即可。

因此，大字母表剩余问题有一个不涉及策略可实施性的充分条件。对每个核取 $t=m+1$，只需证明在 (10) 的 $M\asymp_m 1/\rho$ 下，接近常数的这类凸组合其目标值都不大于 $O_m(\max\{1/d,\delta/\sqrt p\})$。若要反驳猜测，可以尝试反向构造一个核和 $t=m$ 的凸组合，使得 (10) 的目标值高出该上界任意固定倍数。这里两个方向用的元组长度不同，(11) 并未证明它们总在同一量级。

## 不依赖字母表大小的另一条一般上界

下面补证 (2) 中只依赖 $k,d,p$ 的上界，尤其适合 $D$ 很大或 $p\ll D$ 的情形。它意味着只要 $k\to\infty$ 且 $\rho\to0$，对任意核都能把 $\eta/R$ 做到 $o(\delta)$。无需假定二者趋近的相对速度。有
$$
 \mathcal V(\rho)\lesssim_m
 \max\{1/d,\delta/\sqrt{\log(2+p)}\}. \tag{12}
$$
这里 $p=\log(2/\rho)$。本节的额外样本只用于定义矩阵，不要求策略多观察一次。

### 几何停止与相对交换子

沿用第 1 步中 $S_0,u_i,c$，只在最大桶的 $N_0\ge e^{J/2}$ 件上工作。设 $k$ 充分大，$L=\lfloor a k\rfloor$，$a>0$ 足够小使 $B(r,L)\le e^{J/100}$。在下述辅助实验中，$I$ 在桶内均匀，给定 $I=i$ 后 $Y_1,\ldots,Y_L$ 独立服从 $u_i$。写 $f_j=\mathbb E[f(I)\mid Y_1,\ldots,Y_j]$，$f_0=\mathbb E f(I)$。矩阵 $T_j$ 由均匀概率内积下的
$$
 \langle f,T_j g\rangle=\mathbb E\overline{f_j} g_j
$$
定义。它是先读 $j$ 个辅助标签再按后验重抽一次索引的转移矩阵。因而非负、行和为一、自伴。条件期望正交性给 $0\preceq T_0\preceq\cdots\preceq T_L\preceq I_{N_0}$。各 $T_j$ 的像在 $u_i$ 上次数至多 $j$ 的多项式求值空间里，因为给定索引的样本串概率是这种多项式。

取整数 $1\le h\le L$，置 $s=e^{-4h/L}$，$\gamma=s^L=e^{-4h}$，令
$$
 A=(1-s)\sum_{j=0}^{L-1}s^j T_j+\gamma I_{N_0}.
$$
这是按几何分布停止的后验转移，到上限时保留原索引。$\gamma I_{N_0}\preceq A\preceq I_{N_0}$，$A\mathbf1=\mathbf1$。关键是
$$
 \big\|A^{-1/2}[A,M_z]A^{-1/2}\big\|_{2\to2}
 \le 2c\sqrt{(1-s)/s}\lesssim c\sqrt{h/k}. \tag{13}
$$
确实，$M_z$ 减去标量后是 $c$ 乘以 $\mathbb E[z(Y_{j+1})\mid I]$ 的对角矩阵，$z$ 实且逐项绝对值至多一。于是对复向量 $f$，
$$
 \Im\langle f,T_j M_z f\rangle
 = c\,\Im\mathbb E\big[\overline{f_j}(f_{j+1}-f_j)z(Y_{j+1})\big].
$$
用权重 $(1-s)s^j$ 求和后用 Cauchy 不等式。第一个平方和至多 $\langle f,Af\rangle$。第二个平方和由鞅差正交性和望远镜求和得到
$$
 (1-s)\sum_{j=0}^{L-1}s^j\mathbb E|f_{j+1}-f_j|^2
 \le \frac{1-s}{s}\langle f,(A-T_0)f\rangle .
$$
这里末端用 $T_L\preceq I_{N_0}$。交换子的二次型是两倍虚部乘虚数单位，乘 $i$ 后为自伴，遂得 (13)。

### 一个有界次数的对数近似

取 $b=\lfloor e^h\rfloor$，定义
$$
 g(x)=\sum_{j=1}^b\frac{1-(1-x)^j}{j},\qquad
 C=\frac{g(A)-g(\gamma)I_{N_0}}{g(1)-g(\gamma)} .
$$
因 $g$ 递增且 $g(1)\ge\log(b+1)\ge h$，$g(\gamma)\le b\gamma\le e^{-3h}$，故 $C$ 是自伴收缩且 $C\mathbf1=\mathbf1$。$g(A)-g(\gamma)I_{N_0}$ 含因子 $A-\gamma I_{N_0}$，所以 $\operatorname{rank} C\le B(r,L)$。$A$ 是非负行随机矩阵，故 $I_{N_0}-A$ 的最大绝对行和至多二。由多项式展开，$C$ 的最大绝对行和至多 $\exp(C_0 b)$。

交换子估计却不需付出这个指数。写 $V=I_{N_0}-A$，则
$$
 [g(A),M_z]=
 \sum_{a',b'\ge0,\ a'+b'<b}
 \frac{V^{a'}[A,M_z]V^{b'}}{a'+b'+1}.
$$
令 $x_j=\|A^{1/2}V^j f\|_2$，$y_j=\|A^{1/2}V^j g_0\|_2$。谱分解与 $\sum_{j\ge0}\lambda(1-\lambda)^{2j}=1/(2-\lambda)\le1$ 给 $\|x\|_{\ell_2}\le\|f\|_2$，$\|y\|_{\ell_2}\le\|g_0\|_2$。对 (13) 逐项取界，余下是 $\sum_{i,j}x_i y_j/(i+j+1)\lesssim\|x\|_2\|y\|_2$。这个 Hilbert 矩阵界可直接令 $v_j=(j+1)^{-1/2}$，在 $j=i$ 前后分段求和得 $\sum_j v_j/(i+j+1)\lesssim v_i$，再给两因子分别乘 $\sqrt{v_j/v_i}$ 和其倒数用 Cauchy。除以 $g(1)-g(\gamma)$ 得
$$
 \|[C,M_z]\|_{2\to2}\lesssim \frac{c}{\sqrt{kh}}\lesssim \frac{\delta}{\sqrt h} .
$$

对全桶和均匀内积用第 5 步。$m(1+B(r,L))^2/N_0=o(1)$，故可取顶点向量并保留大缩并。这里有整个谱范数的交换子界，链内向量只需二范数不增。由绝对行和估计及第一稿 (2) 得
$$
 R\ge c_m\exp(-C_m e^h),\qquad \eta/R\lesssim_m\delta/\sqrt h .
$$
对足够大的 $p$，令 $h=\min\{L,\lfloor\tfrac12\log p\rfloor\}$ 即可。$p$ 或 $k$ 有界时用固定幅度反例。这证明 (12)。若 $D\gg e^{C k}$，本界甚至在 $p$ 远小于 $J$ 时就能达到 $1/d$。

### 为什么不能直接换成矩阵对数

把 $g(A)-g(\gamma)I_{N_0}$ 换成 $\log(A/\gamma)$，同一 Hilbert 矩阵计算延伸到无穷级数，谱范数的交换子仍合格。但**不能对所有这些后验停止矩阵给出只依赖 $h$ 的对数平均绝对行和上界**。即使只考虑前文已达到下界的随机分组设计，这样的统一上界也不成立。以下是对这条证明途径的障碍，主猜测在该设计下已由插值法证明。

令 $k\to\infty$，取 $b=8k$，$q=2k$，$r+1=bq$，$n=B(r,k)$。目录用大字母表构造中同时满足最小距离和近似正交条件的字集，每件在每个位置选定的符号上各放 $1/b$。于是 $d=k$，所有物品在同一桶且 $u_i=K_i$。固定 $h\ge1$，取 $L=\lfloor\beta b\rfloor$，其中 $\beta>0$ 是充分小的常数。这样 $L\asymp k$ 且 $B(r,L)\le e^{J/100}$，也可取 $L\le l/2$，这里 $l=\lfloor k/32\rfloor$。照 (13) 定义 $A$。每个辅助标签揭示独立均匀挑选的一个位置及该位置的符号。

给每个坐标的字母表均分正负号，写物品 $i$ 第 $s$ 个位置的符号为 $\epsilon_{is}$。任取固定个数 $j$ 的位置 $S$，$\phi_S(i)=\prod_{s\in S}\epsilon_{is}$。对 $v<L$，有
$$
 \|T_v\phi_S-\pi_{v,j}\phi_S\|_\infty\le 2\varepsilon/(1-\varepsilon),
$$
其中 $\pi_{v,j}$ 是在 $v$ 次辅助读取中覆盖指定 $j$ 个位置的概率，$\varepsilon=q^{-k/8}$。确实，给定观测到的不同位置及其符号，若 $S$ 全已覆盖则乘积已确定。否则至少剩一个未观测的均衡符号，均匀积空间下的条件均值为零。由于已观测位置与 $S$ 合计至多 $l$ 个位置，近似正交给出每个相关模式的相对频率误差至多 $\varepsilon$，经验条件均值的绝对值至多 $2\varepsilon/(1-\varepsilon)$。

对每个固定 $j$，以上估计给 $\|(A-\lambda_j I_{N_0})\phi_S\|_2=o(1)$，一致适用于所有 $j$ 元 $S$，其中
$$
 \lambda_j=\gamma+\int_0^1 4h e^{-4ht}(1-e^{-\beta t})^j\,dt,\qquad \gamma=e^{-4h}.
$$
确实，覆盖概率按容斥为 $\sum_{a=0}^j(-1)^a\binom ja(1-a/b)^v$，再对 $v/L$ 作 Riemann 求和。令 $Z=\log(A/\gamma)$，则
$$
 \|Z\phi_S-\log(\lambda_j/\gamma)\phi_S\|_2
 \le\gamma^{-1}\|(A-\lambda_j I_{N_0})\phi_S\|_2=o(1),
$$
因为谱分解后只用到对数在 $[\gamma,1]$ 上的标量 Lipschitz 界，且此处 $h$ 固定。

若 $n^{-1}\sum_{i,j}|Z_{ij}|$ 沿某个无限子列有界，把 $Z_{ij}/n$ 的有符号质量按照 $(b^{-1}\sum_s\epsilon_{is}\epsilon_{js})^2$ 推至 $[0,1]$，再取弱收敛子列，极限为有限有符号测度 $\mu$。对每个整数 $j\ge1$，
$$
 \int u^j\,d\mu(u)=\log(\lambda_{2j}/\gamma).
$$
这是因为平均符号乘积的 $2j$ 次幂是有放回抽位置的乘积均值，换为无放回时误差 $O_j(1/b)$，乘以有界平均绝对行和仍趋零。无放回时所得矩正是所有 $2j$ 元 $S$ 的 $\langle\phi_S,Z\phi_S\rangle$ 之平均。

函数 $G(z)=\int u^z\,d\mu(u)$ 在 $\Re z>0$ 有界全纯，约定 $0^z=0$。因此对该半平面必有
$$
 \exp G(z)=1+\gamma^{-1}\int_0^1 4h e^{-4ht}(1-e^{-\beta t})^{2z}\,dt .
$$
两边都是有界全纯函数，在全部正整数上相同。为见唯一性，将差映到单位圆盘，零点包含 $(j-1)/(j+1)$。逐个除去前 $N$ 个相应的圆盘自同构因子后上界不变（最大模原理）。在任意固定内点，这些因子的模之积趋零，因为每一因子的模与一之差至少为该点所定正常数乘 $1/(j+1)$。

然而将右侧乘 $\gamma$，代入 $z=w/(2\log(1/\beta))$，令 $\beta\downarrow0$，在 $\Re w>0$ 的紧集上一致趋于
$$
 \gamma+(1-\gamma)e^{-w}.
$$
可先在 $t\ge\varepsilon$ 上用对数一致收敛，再用被积幂的模至多一控制 $t<\varepsilon$。极限在 $w=\log((1-\gamma)/\gamma)+i\pi$ 处有简单零点。由 Rouché 定理，对充分小而固定的 $\beta$ 原右侧也在该半平面有零点，与指数函数不取零矛盾。

该例排除了对所有固定 $h$ 和所列短截断直接取对数、再用平均绝对行和控制归一化的方法。不妨碍别的停止规则、改换算子，或为特定核选取长一些的截断。

## 先例与局限

- [Belovs，式 (13) 和 Claim 13](https://drops.dagstuhl.de/storage/00lipics/lipics-vol310-tqc2024/LIPIcs.TQC.2024.11/LIPIcs.TQC.2024.11.pdf#page=8) 的嵌套投影求和、[Xu，第 12 页](https://arxiv.org/pdf/math/0401418#page=12) 的多元离散三对角乘法，分别直接对应这里的 $A$ 和相邻次数关系。第一稿和第二稿已使用这些工具。新论证从正次数 $l$ 开始平均，再与底层投影 $P$ 逐项相乘，用秩比得到 (7)，用分层的逐行二次质量和尾界得到 (8)。这两项缺一项就不能从这里的证明推出 (1)。
- [Hardt 和 Moitra，Lemma 24](https://proceedings.mlr.press/v30/Hardt13.pdf#page=17) 展开了 Barthe 的对数行列式目标及其梯度条件。[Jambulapati、Li、Tian，第 4 页](https://arxiv.org/pdf/2504.05687#page=4) 直接以行缩放和杠杆分数讨论该问题。本文把两个归一化目标相加，分别得两组杠杆分数的上界。第 2 步只证明存在性，不需要可计算的条件数。
- [Iyer 等，定理 7 及紧接的构造](https://arxiv.org/pdf/2107.06309#page=5) 已用有符号矩条件配合乘积核过滤布尔次数。[Pisier，式 (1.7) 后](https://archive.intlpress.com/site/pub/files/_fulltext/journals/mrl/2017/0024/0003/MRL-2017-0024-0003-a013.pdf#page=6) 的高斯例子以有界一范数的算子近似提取低阶项。大字母表构造在非负且较小的保留率上插值，还须截掉保留坐标过多的项，才能控制随机字集上的绝对行和。
- [Hobert、Roy、Robert，第 7–8 页](https://arxiv.org/pdf/0911.4546#page=7) 已给出先读辅助变量、再按后验重抽的转移算子的条件期望分解。这里另用几何分布混合样本量，鞅差控制 (13)，再同时限制近似对数的交换子和绝对行和。

这里只做了工具和近邻问题的检索，不能由此断言优先权。一般问题剩在 $r/d\to\infty$。例如 $r=d^2$，$n=B(r,d)$，$\rho=1/d$ 时，(2) 和 (12) 合并后仍只给出 $1/\sqrt{d\log d}$ 至 $1/\sqrt{d\log\log d}$ 的区间。式 (5) 的一般位置求值空间每加一次都可能增加约 $r/k$ 倍的秩，$h\asymp p$ 时不能把 (7) 的上界写成 $e^{O(p)}$。反过来，积空间论证依赖低次函数的经验二范数上界。即使每件在每组只用一个标签，所有件在同一组固定同一符号就能使该组一个模式指示函数的经验平方范数相对均匀分布变大 $q$ 倍。可以删除这种公共组，但这一个例子已说明按行稀疏本身没有给出近似正交。下一步需对任意大字母表核另证一个低次表示，或给出真正超过 (1) 的设计。这里只涉及最坏表的分布差，不涉及实际记录、采样或部署效果。

## 合成核验

在仓库根目录运行。基线 6e66108，uv.lock SHA-256 前缀 fbc425c3b208，CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1。随机种子 251225，合成标签行，无训练和切分。$N=768,r=2,l=1,h=2,m=3$。本例最小相对杠杆分数为 0.22635，取 $\xi=10^{-4}$ 未删行。最大绝对行和 1.276525。八个标签符号向量的分层恒等式和迹恒等式均通过。三个顶点向量的恒等排列缩并为 0.867340，其余绝对值小于 $10^{-6}$。另用有理数精确核验 $h=1,\ldots,8$ 时的所有插值矩。这里只核验构造中的代数步骤，不把小例当作渐近证明。代码中的 $Z$ 直接利用本例 $B$ 的列空间包含于 $\operatorname{diag}(e^y/w)$ 乘以**未缩放**的三次多项式求值空间，所以乘积约束只需到六次。

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 0,1 uv run --offline --locked python -B - <<'PY'
from itertools import combinations_with_replacement, permutations, product
from math import comb
from fractions import Fraction as F
import sys
import numpy as np
import scipy
from scipy.optimize import linprog
print(sys.version.split()[0],np.__version__,scipy.__version__)
rng=np.random.default_rng(251225)
n,r,l,h,m=768,2,1,2,3
K=rng.dirichlet(np.ones(r+1),n)
X=(r+1)*K[:,:r]-1
V=np.column_stack([X[:,S].prod(axis=1) for d in range(7)
                   for S in combinations_with_replacement(range(r),d)])
t,u=comb(l+r,r),comb(l+h+r,r)
y=np.zeros(n)
for _ in range(1000):
    U=np.linalg.qr(np.exp(y[:,None]/2)*V[:,:u])[0]
    w=np.sum(U[:,:t]**2,axis=1)
    bias=(w/t+np.sum(U**2,axis=1)/u)*(n/2)
    if np.max(abs(bias-1))<1e-11:break
    y-=np.log(bias)
else:raise AssertionError
Q=[U[:,:comb(j+r,r)]@U[:,:comb(j+r,r)].T for j in range(l+h+1)]
P=Q[l]
A=sum(Q[l:l+h])/h
B=P*A/w[:,None]
assert np.max(abs(B.sum(axis=1)-1))<1e-10
assert np.max(np.sum(abs(B),axis=1)**2*w*n/u)<=2+1e-8
for z in product([-1.,1.],repeat=r+1):
    x=K@z
    dx=x[None,:]-x[:,None]
    E=[Q[j]-Q[j-1] for j in range(1,len(Q))]
    D=sum((E[j-1]*x)@E[j] for j in range(l,l+h))
    assert np.max(abs(h*A*dx-D+D.T))<1e-9
    f,g=rng.uniform(-1,1,(2,n))
    assert abs((w*f)@(B*dx)@g-np.sum((f[:,None]*P)*((A*dx)@(g[:,None]*P))))<1e-9
M=np.exp(2*y)/w
Z=np.linalg.qr(M[:,None]*V)[0]
s=[]
for i in range(m):
    T=np.column_stack([Z]+[v[:,None]*Z for v in s]).T
    sol=linprog(rng.normal(size=n),A_eq=T,b_eq=np.zeros(len(T)),
                bounds=(-1,1),method='highs-ds')
    assert sol.success
    s.append(sol.x)
    for a in [s[i]]+[s[i]*a for a in s[:i]]:
        assert np.max(abs(B@a))<1e-6
        assert np.max(abs((B*a)@B))<1e-6
v=[]
for a,b,c in permutations(range(m)):
    v.append(((w*s[0]*s[a])@B * s[1]*s[b])@B@(s[2]*s[c])/t)
assert v[0]>.5 and max(abs(np.array(v[1:])))<1e-6
print(round(v[0],6),round(np.max(np.sum(abs(B),axis=1)),6),np.min(w)*n/t)
for h in range(1,9):
    nodes=[F(j,2*h*4096) for j in range(2*h+1)]
    weights=[]
    for x in nodes:
        a=[F(1)]
        for z in nodes:
            if x==z:continue
            a=[(b-z*c)/(x-z) for b,c in zip([0]+a,a+[0])]
        weights.append(sum((1-F(j,h))*a[j] for j in range(h)))
    for j in range(2*h+1):
        assert sum(w*x**j for w,x in zip(weights,nodes))==max(0,1-F(j,h))
print("interpolation OK")
PY
~~~

另在同一环境用 $N=128,r=2,L=6$ 的合成核直接枚举全部辅助标签串。取 $c=1$。$h=1,2,3$ 时，八个标签符号向量中 (13) 左边除以右边显式上界的最大比值分别为 0.599277、0.715478、0.767641。另查行和、秩上限和有限对数多项式交换子估计。代码中用 $\pi$ 检查这三例的数值，证明只需某个绝对常数。

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 0,1 uv run --offline --locked python -B - <<'PY'
from itertools import product
import numpy as np
rng=np.random.default_rng(251225)
n,r,L=128,2,6
K=rng.dirichlet(np.ones(r+1),n)
T=[]
for j in range(L+1):
    Y=np.array(list(product(range(r+1),repeat=j)),dtype=int)
    F=K[:,Y].prod(axis=-1)
    T.append((F/F.sum(axis=0))@F.T)
I=np.eye(n)
for h in (1,2,3):
    s=np.exp(-4*h/L)
    gamma=s**L
    A=(1-s)*sum(s**j*T[j] for j in range(L))+gamma*I
    lam,V=np.linalg.eigh(A)
    B=(V/np.sqrt(lam))@V.T
    b=int(np.exp(h))
    def g(x):
        return sum((1-(1-x)**j)/j for j in range(1,b+1))
    C=(V*((g(lam)-g(gamma))/(g(1)-g(gamma))))@V.T
    assert np.max(abs(C.sum(axis=1)-1))<1e-10
    assert np.linalg.matrix_rank(C,tol=1e-8)<=L*(L+1)//2
    best=0.
    for z in product([-1,1],repeat=r+1):
        x=K@z
        dx=x[None,:]-x[:,None]
        v=np.linalg.norm(B@(A*dx)@B,2)
        assert v<=2*np.sqrt((1-s)/s)+1e-10
        assert np.linalg.norm(C*dx,2)*(g(1)-g(gamma))<=np.pi*v+1e-10
        best=max(best,v/(2*np.sqrt((1-s)/s)))
    print(h,round(best,6),round(np.max(np.sum(abs(C),axis=1)),6))
PY
~~~
