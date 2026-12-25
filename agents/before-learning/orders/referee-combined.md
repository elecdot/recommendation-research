# 四阶以后，能否同时保留全部观察、简单正谱和同一唯一最优分组？

2026-12-25（UTC+8） · 委托内独立终审 · [主结论](paper.tex) · [合并证明](simple.tex) · [签名层](layers.tex) · [二元实现](binary.tex)

**结论为通过，建议三处澄清。** 固定任意 $t\ge4$，任意充分小的正有理数 $b$ 都有一对同样大小的半正则方表。两侧每套带身份的至多 $t$ 阶联合计数都相同，正奇异值均为单重，最优分组相同且只允许共同变号。两项收益分别为 $b$ 和 $\Theta_t(b^2\log^3(e/b))$。我核对的是这些性质出现在**同一对表**中的证明。允许复制行列、任意多零奇异值、任意大的有限尺寸。没有把单项性质各自可行当作同时可行的证据。

本次核读的 SHA-256 前缀为 [simple.tex](simple.tex) d6e1954c063f、[layers.tex](layers.tex) ffdb1d7d71fb、[binary.tex](binary.tex) cad041ba367e、[backward.tex](backward.tex) 83b0b6c93ad5 和 [resolvent.tex](resolvent.tex) e2cbaf46efc4。主稿的其他附录、优先权、通信及实现成本不在本次范围内。下面还给出独立有限检验，采用小型奇偶词例。

## 最值得补明的三件事

1. 在[合并稿第 115 行](simple.tex)把“定向”明确为**对测试符号作坐标替换**。不能在生成记录前给整行、整列乘以 $s(x),s(y)$。这两个符号未必是低次多项式。真正参与记录的是 $\beta(x),\beta(y)$，各自只需三次。当前后文实现已经使用了正确的对象。
2. 在第 253–263 行说明 $F,G$ 的定义域 $\mathbb R^{N_0}$ 取普通欧氏内积，两个值域用概率加权内积。于是 $FG^*$ 正好是核算子。若定义域也用均匀概率而保持基向量像的写法，伴随包含多余的 $N_0$ 因子。
3. 在第 248 行后交代，改变公开权重或乘附加符号后，不必再保持原来每一对粗原子的条件边际。此时靠的是相对损失的直接界。最后张量积的条件边际是相对**已经扰动完的整张符号表**取得，尺度按扰动后的 $D(S_+)$ 重算。按这个次序，任意小的正目标间距都无妨。

## 从层修正到共同的符号解

设 $a=1/4$。在第 $k$ 步，旧点在坐标 $j=d+1-k$ 及之前都满足等比关系。新尾为 $(z,v)$。第一张矩表中 $z$ 次数为零或一的待消项、第二张矩表中没有 $z$ 的待消项，分别被前一步两个奇偶性不变量消掉。其余绝对和按 $C_T z^2$ 计，这是把单项式总和压在 $\sum_{\ell\le T}\|x\|_1^\ell$ 下的结果。插值只需在每个非零项的支撑内做，且第一坐标必在其中。选 $[1/2,1]$ 有理格点保证每个新尾第一项至少为 $1/2$，最后对称化后取绝对值仍然成立。第二张表的非零系数借第一行的正权原子实现，故负权原子头部为零。能量递推中新点付 $a^2\tau_k\sum |h_w|$。用 $\tau_k=1/(4r_k)$ 后仍有 $\sum_k \tau_k=O(1)$，这一步没有随链长增长的指数因子。

记 $i=d-k$。若 $0<i<d$，头尾交界满足 $|D_i|\ge a(1/2-1/4)=1/16$。$i=d$ 时除零点外有 $|D_d|=a$。$i=0$ 时应该取 $j=1$，这时 $|D_1|\ge1/4$，$W_1/W_0\ge1/8$。当 $x_1\ne0$ 时，前两个情形下 $r_i a^{-i}|x_1|\ge1/4$，最后一个情形下 $r_1 a^{-1}|x_1|\ge4$。因此非零首项时 $|8192H|\ge8W_i$，严格大于 $G$ 的 $4W_i$ 上界，方向正确。首项为零时 $\beta$ 仍为正。常数 $C_1$ 可与 $d,t$ 无关。

对低层对 $k+\ell<d$，在非零差分范围内写 $y_j=a^{d+1-j-\ell}u'$，代入即有 $K=a^{1-\ell}u'x_1=a^{d+1-k-\ell}uu'$。高层对在每一行的质量至多为 $C_t W_{d-k}$。这正是同时控制高层不利符号所需的量。权重 $\gamma_t$ 可以只依赖 $t$。经过两个锚点的路径不等式把不利贡献分成三项，每项至多为对应锚边代价的一半。任何锚边上的不同号都有严格代价，故共同解只有两种相反定向。这不要求普通块非负。

## 条件乘积与两次使用精确边际

先把 $J_\pm$ 变为符号阵。给定一列的公开索引，包括其角色、名字和位置，普通列的隐藏原子仍服从原来的签名律。固定若干行，只有普通因子中取值 $P_{ij}=1$ 的项数为奇数时才会出现差别。按同一词块中的位置消去偶数次重复，剩余乘积的条件期望是该词均值的多项式。普通块取一次线性形式，锚点块取三次。剩余表达式是 $\sigma$ 乘至多 $j_o+3j_a\le3t$ 次多项式，期望为零。这个等式对每一列公开索引成立。交换行列也一样。锚点间的正则坐标按公开索引固定，在这一块本来就没有差别。

固定任一对粗原子，逐行对另一侧的词、位置和名字取平均，得到精确的粗块均值。对称的列结论同样成立。混合块中，以中心化词作用于任一单位二范数测试向量，输出的均方最多 $2/(hJ)$，不依赖另一个词，常数沿用 [binary.tex 的协方差检验](binary.tex)。因此细化后的标签均值 $p,q$ 满足残差贡献界 $\|E\|\sqrt{(1-\|p\|_2^2)(1-\|q\|_2^2)}$。共同最优纯符号对的最小正损失 $\zeta$ 可在粗核这一步取定。由独立纯符号混合，损失至少 $\zeta(2-\|p\|_2^2-\|q\|_2^2)/4$。选 $\|E\|<\zeta/2$，除非两侧条件方差都为零，否则不可能最优。方差都为零时回到原来的两种纯符号对。

## 稀疏翻转对每个标签方案都有效

容易出错的步骤在于赋极低概率的额外行也能自己改符号。只让修改条目在全表上的总频率很小，不能推出唯一性。这里按每一行、每一列控制了改变的质量。

令 $\zeta$ 重新取为两张**细化后而尚未复制公开索引**的符号表在非最优纯标签上的最小正损失，已固定且严格为正。在同一比较中，复制后的参考表与扰动表使用完全相同的私有翻转向量分布。参考表仍用原始公开质量的均分副本，忽略向量且条目不翻转。对任意新标签比较它与原最优标签的相对符号。两侧独立，在参考表相对符号不一致的概率为 $D$。将新标签条件平均到复制前的点上，用纯符号混合，损失至少 $\zeta D$。这同时覆盖依赖私有翻转向量、专门针对极小概率事件的标签。

具体可取 $0<\eta<\min(1/8,\zeta/40)$，并进一步缩小以保持两个数值尺度。每个公开索引复制至少 $\lceil 8/\eta\rceil$ 份，每份公开质量允许在相对 $\eta$ 内变化。所有至多翻转两位的向量都取正概率，翻转至少一位的总概率小于 $\eta/2$。那么不论固定哪一个完整的新行，其翻转条目比例至多
$$
          2\max_s q_s+\Pr(\chi\ne{\bf1})
               \le (1+\eta)\eta/4+\eta/2<\eta .
$$
每一列同理。先改公开质量，乘积密度比相差至多 $3\eta$，损失改变至多 $6\eta D$，新不一致率 $D'\le(1+3\eta)D$。将两边同时反号后可要求两侧偏离最优符号的概率 $u,v$ 满足 $u+v\le1$。于是 $D'=u+v-2uv\ge(u+v)/2$。任何既被翻转、又影响损失的条目都至少有一端偏离，故其总质量至多 $\eta(u+v)\le2\eta D'$。每条改变最多四单位损失，最终损失至少
$$
        \big[\zeta-6\eta-8\eta(1+3\eta)\big]D.
$$
括号严格为正。有正质量的任意一个相对符号不同的配对都强制严格损失。只剩同一最优对及共同反号。这个论证在选取副本数之前固定了旧间距，不会用随复制趋零的新间距反过来要求更多副本。

修改不会泄露指定的乘积差别。对固定行串，给定列公开索引及列私有翻转向量后，所有乘积附加因子都是常数，独立于原来的列隐藏变量。新增副本仍然只是允许旧索引重现。之前逐公开索引的恒等式即可应用。此处若只有在均匀平均公开索引后才相等，则不能随意改权。

## 正谱与有理数精确选点

记 $M_S$ 为在集合 $S$ 上翻转全一向量后的外积。共有 $n$ 个位置时，同一个稀疏支撑足以给出代数检验点
$$
 M_\varnothing-\frac14\sum_{i<j}
   (M_{\{i,j\}}-M_{\{i\}}-M_{\{j\}}+M_\varnothing)=I_n .
$$
系数和为一。它可含负系数，只用于证明多项式不为零。因每个公开块条目分解成两端各一个符号，$F^*F$ 在不同公开行索引间为零，同一行而不同公开列时又被上式的非对角零项消去。对角恰为 $p_r$，与原来隐藏的均值无关。$G^*G$ 对称地给出 $q_s$。两侧的稀疏向量分布和公开质量都可独立变化。因而让两侧权重分别与 $2^i$ 和 $3^j$ 成比例即可让全部 $p_r q_s$ 不同。

用欧氏内积在中间的公开配对空间，$FG^*$ 的非零平方奇异值即 $(F^*F)(G^*G)$ 的非零特征值，含重数。在上述仿射参数空间中，行列式和特征多项式判别式的乘积是一个不恒零多项式。实际要求的严格正权和小扰动条件给出非空的相对开集，故可在其中取有理参数避开零集。对实际权重，这两个 Gram 因子均正定，乘积与实正定矩阵相似。另一张符号表的相同单谱由二阶等式得到。

这一阶段后最优符号值可变化至多 $5\eta$。在每个 $d$ 上把 $\eta$ 取得足够小，保住统一的较大端下界 $c_t a^{d+1}$ 和较小端上界 $C_t d^3 a^{2d}$。然后按本次有限构造的实际值计算 $\theta=2b/D(S_+)$。最大值在有限个有理加权方案中取得，故 $\theta$ 有理。可先定统一减小后的 $c_t$，再选满足 $c_t a^{d+1}\ge2b$ 的最大 $d$，无单调性前提。这里不要求跨 $d$ 存在统一的最小正损失。

## 最后缩放及二元化

当 $\theta=1$ 可以省略张量。否则任意大偶数 $h$ 中有无穷多个使正负字母数量都是整数且各至少两个。可取 $|\tau|<1/\sum_{i<j}|D_{ij}|$ 保证每个词权重严格为正。均匀切片的二点积均值为 $\rho_2=(h\theta^2-1)/(h-1)$。扰动前中心化列 Gram 在常数的正交补上为 $(1-\theta^2)/(h-1)$ 倍的恒等阵，已包括概率尺度 $1/h$。零行和同时保证归一化、各列均值不变。每个词本身的均值一直是 $\theta$。扰动系数 $\tau(1-2\rho_2+\rho_4)/h$ 乘给定配对矩阵，在该补空间上获得非零互异斜率。路径上的每个特征向量由第一个坐标确定，故路径谱简单。边权 $2,4,\ldots$ 给出互异正度数，配对差空间的负特征值也互异。对于每个旧平方奇异值，斜率各异。对于不同的旧平方奇异值，同一类变量项在 $\tau=0$ 的截距各异。与常数项碰撞的参数也只有有限多个。

此时再取 $\zeta'$ 为 $\theta S_+,\theta S_-$ 两个核的纯符号正损失间距中的较小者。选 $h$ 充分大、$\tau$ 充分小且避开那些碰撞，保证 $\|J-\theta\|<\zeta'/2$。相对 $S_e$ 的每对完整索引 $i,j$，张量阵在相应子块有精确行列均值 $\theta S_e(i,j)$，残差范数至多 $\|S_e\|\|J-\theta\|\le\|J-\theta\|$。于是第二次条件方差论证给出零额外增益且强制保留唯一最优解。

把有理权重按同一公倍数展开，两侧都能得相同的有限尺寸。常值延拓是等距嵌入，新算子只在正交补添零。再把每个坐标配上两种相反方向，编码成二元回答。两个方向上的符号半差在单位盒中，取最优值时由相同的纯支持论证必为纯符号，故所有副本按配对方向取标。最终平衡收益是符号值的一半。二元表的常数奇异值 $1/2$ 不会与其余正谱相撞，因为此前的符号阵 Hilbert–Schmidt 范数一且秩至少二。

## 下界核读

[逆算子](backward.tex)中特征空间是一维时须限定实数，稿中已满足。对符号核，$U$ 在像空间上满射且保留四阶范数，逆向同样成立。列向量的二阶与四阶矩都为一，其平方的方差为零。由 $C=U^{-1}A$ 得 $AA^*B=AC^*A$，从而 $MB$ 的 $\infty\to1$ 范数至多 $\alpha$。有理逼近中的 $R$ 在 $w=1$ 的因子恰好整除，$m^{-3/2}$ 的幂来自一次 $m^{-1}$ 和一次变量缩放 $m^{-1/2}$。

[共轭估计](resolvent.tex)中两个原始块界的比值为 $\exp(a_i-h_j)$，重新分组时可由组内最大原编号向后作几何求和。平坦区之外的净指数是 $-1/2+1/20+2/5=-1/20$。分块逆用到的是扰动算子范数为两个非对角块范数的最大值。端点 $\alpha^{-1/5}$ 来自截断和 $1/2-2/5=1/10$。代入 $m=\lfloor\log(1/\alpha)/(10C)\rfloor$，第二项至多 $\alpha^{7/10}$，可在小 $\alpha$ 时吸收。核读未发现影响结论的问题。

## 独立有限合并检验

为同时检验稀疏向量、条件块、共同唯一的最优符号、谱分离、正则缩放及最终码表，我采用[五位奇偶词例](../intersections/higher-constructions.md)的变式。采用整个有限均匀总体的压缩表示。以下构造验证这些条件可以一起出现。它自身没有模拟 $b$ 趋零的长链。

每一侧有 26 个公开角色，前 25 个是五组锚点，每组五个。第 26 个角色独立均匀携带一个五位、正号过半的符号词 $z$，记 $\kappa(z)$ 为全词乘积。锚点间条目取一，锚点与词角色的条目取对应组号的字母，两词间条目取 $e\kappa(z)\kappa(z')$。公开角色的质量取下方两组不同的有理数。附加向量以 $1-1/1024$ 的概率取全一，其余均匀分给翻转恰一位或两位的 351 个向量。两表同时乘以两端附加符号，再同时张量上 $h=16,\theta=3/4,\tau=1/65536$ 的切片符号阵，最后复制并按相反方向展开为二元表。

- 条件于被平均的角色为词，长度至多五的乘积只需检查零、二、四次。奇次由最后的方向展开消去。对偶次，若 $\kappa$ 个数为奇，其余至多三项是字母，正号过半的 16 个词上该乘积和为零。脚本遍历 148 个容许重复的类型多重集。其余附加符号可以条件固定，仍须对原来的词逐一平均。
- 称没有翻转的锚点角色为核心。两个核心质量 $a,b$ 都大于 $0.99$。相对全正标签，设两边核心中负标签比例为 $u,v$，同向翻转后 $u+v\le1$。核心间的条目正是切片矩阵，任一行或列的负条目比例都是 $1/8$。核心内不一致质量至少 $(u+v)/2$，其中负条目至多 $(u+v)/8$，故核心内损失至少 $ab(u+v)/2$。把核心符号改回正号时，核心外两条带合计至多损失 $2a(1-b)u+2(1-a)bv$，严格小于前者，除非 $u=v=0$。所以任一最优解核心标签相同。给定核心全正，其余每个个体的正向响应均严格大于对侧全部非核心质量。脚本在每个方向检查 $17\times352=5984$ 种组合，对两个输入同时成立。这就排除了所有非核心偏离，不需要逐一枚举指数多个完整标签方案。
- 在词角色下，锚点的条件特征内积按组相同或不同分别取一或零，词的奇偶积作为第六种正交特征。因此 $F^*F,G^*G$ 可按公开索引精确计算。用模 $1000003$ 的整数检查 $676$ 维乘积的循环基，得特征多项式与各阶幂和。切片阵的 120 个词均逐个检查权重与行列均值。张量乘积的正平方奇异值幂和为两表幂和的乘积，Newton 恒等式给出 $10816$ 次特征因子。常数项非零且与导数互素。所有分母在该素数上均可逆，次数低于模数。脚本中每个模乘累加块由 $10816\times1000003^2<2^{63}$ 控制。故有理特征因子的判别式不为零，无需浮点奇异值阈值。最终的二元化再添常数方向，共有 10,817 个简单正奇异值。
- 两个有理增益分别为 $89964745135875701/240734238294933504$ 和 $44982291969696163/120367119147466752$。分子与分母均直接由精确符号均值和主分组计算。数值近似没有参与判定。

使用根项目锁文件 SHA-256 前缀 fbc425c3b208、CPython 3.12.16、NumPy 2.5.5。全程合成、确定性枚举，无训练或划分。以下程序在仓库根目录执行，已复跑，未存储巨型复制表。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 6,7 uv run --locked --offline python -B -W error - <<'PY'
"""Compressed finite test of simultaneous labeled histograms, simplicity and a fixed optimizer."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, isqrt, lcm, prod
import numpy as np

n = 26
m = n * n
eps = Q(1, 1024)
all_neg = [s for i in range(3) for s in combinations(range(n), i)]
L = len(all_neg) - 1
prob = [1 - eps] + [eps / L] * L
vec = [[-1 if j in s else 1 for j in range(n)] for s in all_neg]
p = [100000 + i + i * i for i in range(1, n)] + [6000]
q = [75000 + 2 * i for i in range(1, n)] + [5000]
p, q = ([Q(x, sum(u)) for x in u] for u in (p, q))
assert len(set(x * y for x in p for y in q)) == m
assert min(prob) > 0 and sum(prob) == 1
masks = np.array(vec, dtype=np.int64)
den = 1024 * L
weights = np.array([int(den * x) for x in prob], dtype=np.int64)
cov = masks.T @ (weights[:, None] * masks)
mu = Q(int((weights @ masks)[0]), den)
assert (weights @ masks == int(mu * den)).all()
# Signed test point witnessing nonzero polynomial.
sw = np.array([4 - comb(n, 2)] + [n - 1] * n + [-1] * comb(n, 2), dtype=np.int64)
assert sw.sum() == 4 and np.array_equal(masks.T @ (sw[:, None] * masks), 4 * np.eye(n))
# Ordinary public type r<25 selects position r//5, special r=25 has a private word.
Z = [z for z in product((-1, 1), repeat=5) if sum(z) > 0]
B = np.array([z + (prod(z),) for z in Z], dtype=np.int64)
assert np.array_equal(B.T @ B, 16 * np.eye(6))
tests = 0
for j in (0, 2, 4):
    for t in combinations_with_replacement(range(6), j):
        if t.count(5) % 2:
            assert sum(prod(row[i] for i in t) for row in B) == 0
        tests += 1
# h=16 slice, mean 3/4. Use integral positive masses, recheck all means and covariance.
h = 16
g = h // 2
C = np.zeros((g, g), dtype=np.int64)
for i in range(g - 1):
    v = 2 ** (i + 1)
    C[i, i] += v
    C[i + 1, i + 1] += v
    C[i, i + 1] = C[i + 1, i] = -v
D = np.array(
    [
        [
            0 if i == j else C[i // 2, j // 2] // (1 if i // 2 == j // 2 else 2)
            for j in range(h)
        ]
        for i in range(h)
    ],
    dtype=np.int64,
)
assert not D.sum(axis=0).any()
J = np.array(
    [[-1 if j in s else 1 for j in range(h)] for s in combinations(range(h), 2)],
    dtype=np.int64,
)
u = 65536
w = u + np.sum((J @ D) * J, 1) // 2
assert w.min() > 0 and sum(w) == u * len(J)
assert (J.sum(1) == 12).all() and (w @ J == 3 * u * len(J) // 4).all()
A = J.T @ (w[:, None] * J)
assert (A.sum(axis=0) == 9 * u * len(J)).all()
factor = sum((1 - z[0] * z[1]) * (1 - z[2] * z[3]) for z in J)
assert factor > 0 and np.array_equal(A - u * J.T @ J, factor * D)
# Core anchor rows and columns have no private flips. Check all possible
# responses against the core, including those of every rare defect vector.
raw = np.array(
    [[1] * 25] + [[int(z[i // 5]) for i in range(25)] for z in Z], dtype=np.int64
)
responses = (raw[:, None, :] * masks[None, :, :25]).reshape(-1, 25)
theta = Q(3, 4)
for mass in (p, q):
    den0 = lcm(*(r.denominator for r in mass))
    a = np.array([int(den0 * x) for x in mass[:-1]], dtype=np.int64)
    core = (1 - mass[-1]) * (1 - eps)
    worst = (1 - eps) * Q(int((responses @ a).min()), den0) * theta
    assert worst > 1 - core and core > Q(99, 100)
    print(
        "responses",
        len(responses),
        "core",
        float(core),
        "margin",
        float(worst - (1 - core)),
    )
kmean = Q(int(B[:, 5].sum()), 16)
zmean = [Q(int(x), 16) for x in B[:, :5].sum(0)]
base = (1 - p[-1]) * (1 - q[-1])
base += sum((p[-1] * q[i] + q[-1] * p[i]) * zmean[i // 5] for i in range(25))
v = p[-1] * q[-1] * kmean**2
gains = [theta * mu**2 * (base + e * v) / 2 for e in (1, -1)]
assert gains[0] > gains[1] > 0
print("conditional lists", tests, "exact gains", *gains)

# Work modulo a prime only for exact polynomial identity checks over the rationals.
P = 1000003
assert all(P % i for i in range(2, isqrt(P) + 1)) and P > m * h


def mod(x):
    return (x.numerator % P) * pow(x.denominator, -1, P) % P


# Conditional public Gram blocks, sorted by the common public name.
a = np.array([mod(x) for x in p], dtype=np.int64)
b = np.array([mod(x) for x in q], dtype=np.int64)
K = np.tile((cov * pow(den, -1, P)) % P, (n, 1, 1))
for i, j in product(range(n), repeat=2):
    if i // 5 != j // 5:
        K[-1, i, j] = 0


def apply(z):
    # First G*G, then F*F.
    y = (K @ z.reshape(n, n).T[:, :, None])[:, :, 0] % P
    y = ((b[:, None] * y) % P).T
    y = (K @ y[:, :, None])[:, :, 0] % P
    return ((a[:, None] * y) % P).reshape(-1)


x = (np.arange(m, dtype=np.int64) + 3) ** 2 % P
krylov = []
for _ in range(m + 1):
    krylov.append(x)
    x = apply(x)
T = np.array(krylov).T.copy()
for j in range(m):
    ix = j + np.flatnonzero(T[j:, j])[0]
    T[[j, ix]] = T[[ix, j]]
    T[j, j:] = (T[j, j:] * pow(int(T[j, j]), -1, P)) % P
    T[j + 1 :, j:] = (T[j + 1 :, j:] - T[j + 1 :, j, None] * T[j, j:]) % P
z = np.zeros(m, dtype=np.int64)
for j in range(m - 1, -1, -1):
    z[j] = (T[j, m] - T[j, j + 1 : m] @ z[j + 1 :]) % P
assert np.array_equal(np.array(krylov[:-1]).T @ z % P, krylov[-1])
assert z[0]
old = np.concatenate(([1], (-z[::-1]) % P))
print("old positive rank", m)
mask = A * pow(h * int(sum(w)), -1, P) % P
shifts = np.eye(h, dtype=np.int64)
N = m * h
assert N * P**2 < 2**63
prev = np.zeros(N + 1, dtype=np.int64)
tot = np.zeros_like(prev)
full = np.zeros_like(prev)
full[0] = 1
for k in range(1, N + 1):
    # old eigenvalue power sums, tensor power sums, then full coefficients.
    prev[k] = (
        -old[1 : min(m, k - 1) + 1] @ prev[k - 1 :: -1][: min(m, k - 1)]
        - (k * old[k] if k <= m else 0)
    ) % P
    shifts = shifts @ mask % P
    tot[k] = prev[k] * np.trace(shifts) % P
    full[k] = -(full[:k] @ tot[k:0:-1] % P) * pow(k, -1, P) % P
assert full[N] and full[1] == P - 1
der = full[:-1] * np.arange(N, 0, -1, dtype=np.int64) % P
g1, g2 = full, der
while g2.size:
    while g1.size >= g2.size:
        factor = int(g1[0]) * pow(int(g2[0]), -1, P) % P
        g1[: g2.size] = (g1[: g2.size] - factor * g2) % P
        g1 = g1[1:]
    g1, g2 = g2, np.trim_zeros(g1, "f")
print("tensor rank", N, "gcd degree", g1.size - 1)
assert g1.size == 1
PY
~~~
