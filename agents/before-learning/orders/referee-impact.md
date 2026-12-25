# 终审判断与论文定位

2026-12-25 · 委托内独立审阅 · [主稿](paper.tex) · [一般边际的归约](backward.tex) · [决策稿](precision.tex) · [双投影稿](../intersections/paper.tex)

**建议把四阶结果作为本轮直接回答交互矩阵问题的第一项理论贡献。** 我认为它有足够的独立数学分量冲击理论计算机科学或离散数学的高水平会刊。主要依据是给定两套具名统计后，一个具体优化问题的**最坏相对歧义**有三个可区分的量级，第四阶以后任一固定阶数都无法再改变这个渐近阶。高阶构造仍可同时要求正谱单重、同一唯一最优策略和精确指定的有理数目标。经典谱范数比较、同谱反例和同一阶矩的标量分布例子，各自都没有给出这一组结论。

这个判断以理论贡献为标准。若面向推荐领域，我会以[决策稿中的问卷检验](survey.tex)和[知道最优值仍可能选错](decision.tex)开场，再解释四阶结果限定了同一项决策可能值的跨度。若面向图和算子理论，我会以三步分解和加权预解式开场。若以改进在线指标、一般个性化能力或真实用户福利为目标，我不会建议按现有证据投稿。这里的静态二元表、平衡分组、事后分配用户标签和给定哪些统计量都要说清。

## 一般边际归约

核对版本为主稿 SHA-256 前缀 d8810ddb530e、第二节 a7c7d775cbf0、附录 A f656ab1c257a、附录 B cbe9561b5895。我优先核查了归约及跨稿引用，另读了预解式估计和正谱扰动。其他构造与实证证书有各自的独立审阅。本次没有碰触个人记录。

1. 取概率加权空间中的原始 $X,Y$。由两套 Gram 相等，$U(Xh)=Yh$ 在共同的像空间上是满射等距变换。列和相等给出 $\langle\mathbf1,UXh\rangle=\langle\mathbf1,Xh\rangle$。在正交补上取恒等延拓，故 $U^*\mathbf1=\mathbf1$，于是 $U\mathbf1=\mathbf1$。这里不要求常数向量属于像空间。
2. 令 $P,Q$ 为两侧去均值投影，$A=PXQ/2,B=PYQ/2$。因 $PU=UP$，$B=UA$。双中心化的条目是原值加总均值，再减行均值和列均值，除二后绝对值不超过一。$4AA^*=P(XX^*-(X\mathbf1)(X\mathbf1)^*)P$，右侧各项已知。列侧同理。故 $U$ 也与 $AA^*$ 交换。
3. 若原表正奇异值互异，则 $U$ 在每个实一维正谱子空间上都只能乘以正负一，从而 $U^{-1}=U$。没有用到双中心化后的谱仍单重。若给到物品四阶，任意 $Xh$ 与 $Yh$ 的一至四阶矩逐一相等，带重复坐标的积由二元性消去。满射性保证反向也成立。对 $X$ 的列 $v$，$w=U^{-1}v$ 满足 $\mathbb E w^2(1-w)^2=0$，故 $w$ 逐点是零或一。两条路径都给出有界的 $C=U^{-1}A$ 和 $AC^*A=AA^*UA=AA^*B$。
4. 平衡符号消掉两个投影中的常数，$D_0(A)=\Delta(X)/2$。任意符号中心化后除以二都在平衡符号的凸包里，因而 $D(A)\le2\Delta(X)$，$D(B)\ge\Delta(Y)/2$。用 $u=v e^{-s}$ 比较 $u^2\log^3(e/u)$ 与 $v^2\log^3(e/v)$ 的常数倍足够，无需错误地假设这个函数在整个单位区间单调。

**一处建议修改。** 摘要的 “remain a sign matrix” 和引言的 “after centering” 易与实际双中心化混淆。可直接写 “The inverse orthogonal action sends each original binary column to a binary column. After removing both margins we still have an entrywise bound.” 双中心化本身一般不保留二元性。正文的归约正确。附录 C 讨论近似计数时仍按文中限定的半正则二元情形解读。

## 先例与两个低阶对照

- 只有物品 Gram 时，固定 $Y$ 的最优物品符号 $y$，取 $c$ 为 $Xy$ 的中位数。因 $|Xy-c|\le1$，$\Delta(X)\ge\E|Xy-c|\ge\E(Xy-c)^2=\E(Yy-c)^2\ge b^2$。这是正文首个对照的一种直接核验。[一侧构造](../intersections/lift.tex)给出对应量级。
- 两侧二阶时，[原先的实核不等式](../intersections/inequality.tex)应用于 $A,B$ 即可。原来的定量常数针对半正则，推广后只取量级。三阶也不能改进该阶，因为[成对加入相反朝向](../intersections/lift.tex)会同时消去两个方向上的所有一阶和三阶符号积，二阶已经匹配。这里的“第四阶转折”只指无限制正谱重数下的小收益最坏情形。若预先给定正谱单重，二阶已经能达到三次对数下界。
- [Kim 与 Kirkland 命题 3.1、3.6](https://arxiv.org/pdf/2304.07868#page=4)给出 Gram 相同的正交结构和符号变动条件，[Aksoy 等 §4.2.3](https://arxiv.org/pdf/2306.17825#page=18)有下游统计量区分双投影碰撞的实例，[LaRock 与 Lambiotte 定义 1.3](https://arxiv.org/pdf/2506.01479#page=3)区分单侧投影和两套投影。更高阶的具名交集已有直接表示。[Bischof 定理 1.3 前的定义](https://arxiv.org/pdf/2002.06285#page=3)给出二元关联矩阵的高阶共现张量，包括重复下标如何包含低阶量。
- 一个实际的训练目标可帮助说明为何第四阶自然出现。[Steck 与 Liang，RecSys 2021，§§3.1–3.2 和式 (3)](https://dawenl.github.io/publications/SteckL21-higher.pdf#page=2)使用物品对的同时肯定特征和带约束的平方损失。以下是我的归约。若选用的物品对集合、约束和正则参数固定，令 $Z_{u,(i,j)}=X_{ui}X_{uj}$。展开损失只需 $X^\top X,X^\top Z,Z^\top Z$，各项最多依赖物品二、三、四阶计数。因此硬例甚至能让这组训练目标逐参数相等。该文在为具体用户打分时还使用这个人的记录，且我们的三次对数保证还需要用户 Gram。不能据此对该模型的测试排序准确率给出上限。
- [Nikiforov 定理 3](https://arxiv.org/pdf/0912.0336#page=3)比较单表的谱和割范数。[Janas 等式 (3.7)–(3.10)](https://arxiv.org/pdf/1905.04688#page=8)已有按局部块大小调整共轭权重的预解式论证。本稿的关键在于用两侧密度构造块间距离、限制平坦区总长以及把共轭估计转成增长次数多项式的端点范数界。在这个解释下，公开先例和本稿的增量可以区分。

### 对三个直接研究的排序

**第一位给四阶相对歧义。** 第三阶不改善量级、第四阶改善两个对数、第五阶以后任何固定阶数不再改善，这一组进退都要靠两边的证明，最能抵御“把已知非唯一性再举一次例子”的质疑。它与[图着色问题](../coloring/README.md)的价值来源不同。后者有可查的公开猜想，面向一般理论计算机科学读者的先验重要性较容易交代。前者直接回答本次委托，也需要向审稿人论证为何这一决策值得用作衡量信息损失的标准。

**第二位给估值与行动。** [绝对误差稿](precision.tex)把两种错误分开。已知同一唯一动作，仍可能估错价值。反过来，知道最优值和最优用户划分仍可能为具名物品选错组。这里更要正面应对[绝对离差的标量矩匹配](https://arxiv.org/pdf/1911.12568#page=8)和[二项混合下的逼近对偶](https://arxiv.org/pdf/2612.08876#page=16)等先例。值得突出的是同一对有限表上的双向约束、真正改变动作的构造、整段精度依赖和有限资料上的决策证书。资料上“一问足够”特指给定那组四阶约束后再获取一个五件交集数，用户分组仍可事后择优。

**第三位给双投影。** [前稿](../intersections/paper.pdf)的尖锐单对数及反向例子是第一位的必要对照。建议把它作为独立可读的数学依据随主稿一并提供。两个估值稿应互相明确说明有何先后依赖，避免重复主张二阶结果。三篇均应保留“最坏情况可任意增大表长”“允许重复行列”“单重正谱并不要求满秩”“固定阶数不等于联合最优”和“问卷未验证反事实结果”。这些判断是委托内审阅，检索覆盖 Gram mates、common neighbors、adjacency square、cut norm、co-occurrence tensors、higher-order collaborative filtering 和部分交叉术语，不能确立首发地位或预言录用。

## 小型反向检验

刻意让常数向量不在原表列空间内，且正交变换不是自身的逆。以下六行四列表有零行，第一至三行的循环轮换也可用列置换实现，故所有阶的双向观察都相同。直接计算双中心化、未去均值的最优值和三步分解。用整数核 $D=24PXQ$ 消去分母，误取正向变换时有六个条目错误，反向全部相等。此例只查归约及方向，不产生最优值差。根项目 CPython 3.12.16、NumPy 2.5.5，锁文件 SHA-256 前缀 fbc425c3b208。合成全穷举，无抽样或训练。

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 7 uv run --locked --offline python -W error -B - <<'PY'
from itertools import product
from fractions import Fraction
import numpy as np

def bal(n):
    return np.array([q for q in product((1,-1),repeat=n) if sum(q)==0],dtype=np.int64)
def gram(X):
    return X@X.T,X.T@X
def double(X):
    n,m=X.shape
    return n*m*X-m*X.sum(0)[None,:]-n*X.sum(1)[:,None]+X.sum()
def act(X):
    return int((bal(len(X))@X@bal(X.shape[1]).T).max())

X=np.array([[1,0,0,1],[0,1,0,1],[0,0,1,1],[1,1,1,1],[0,0,0,1],[0,0,0,0]],dtype=np.int64)
p=[1,2,0,3,4,5]
Y=X[p]; W=X[[2,0,1,3,4,5]]
assert (Y==X[:,[2,0,1,3]]).all()
assert Y.sum(0).tolist()==[2,2,2,5]
assert Y.sum(1).tolist()==[2,2,2,4,1,0]
A,B,C=map(double,(X,Y,W))
assert (A.sum(0)==0).all() and (A.sum(1)==0).all()
assert (A[p]==B).all() and (C[p]==A).all()
for D in (A,B,C):
    assert np.max(abs(D))<=48
    assert all((x==y).all() for x,y in zip(gram(A),gram(D)))
for M,D in zip((X,Y,W),(A,B,C)):
    assert act(D)==24*act(M)
    assert act(D) <= max(int(np.abs(D@z).sum()) for z in product((1,-1),repeat=4)) <= 4*act(D)
D=A@A.T@B
assert (D==A@C.T@A).all()
assert (D!=A@B.T@A).any()
print(Fraction(act(X),24),np.max(abs(A)),np.count_nonzero(D-A@B.T@A), np.max(abs(D-A@B.T@A)))
PY
~~~

输出为 `1/8 15 6 13824`，依次为两表的最优收益、放大后中心化整数核的最大绝对条目、方向替错时的错格数和最大绝对残差。
