# 完整损失可以读几次，最高阶影响还会藏多久？

2026-12-25（UTC+8） · 内部独立审阅 · [原推导](../orders/loss-queries.md) SHA-256 前缀 199dda66c116 · [决策定义](../orders/setting.tex) · [全体真子集已知的精确损失](omission.tex)

**审阅通过。** 在允许查询任意有界权重、每次返回指定目标的**精确实数**平均逻辑损失、其余计算不限、已知每行大小直方图时，我没有发现改变原推导任一阶数的漏洞。把查询上限固定为 $q$，先对算法的私有随机性取期望，再对所有有限偶数尺寸、所有二元表取最坏值，有以下两行。每项下界都包括自适应算法。

| 计费为一次返回一个指定目标的全部遗漏坐标边际，也可以换成精确损失 | 最优值的最小最坏绝对误差 | 预先提交物品分组的最小最坏遗憾 |
|---|---:|---:|
| 确定性，$q\ge 4$ | $\Theta(q^{-3/2})$ | $\Theta(q^{-3/2})$ |
| 随机化，$q\ge 4$ | $\Theta(q^{-2})$ | $\Theta(q^{-2})$ |

“遗漏坐标边际”指一次选择一个目标 $j$，获得其他 $M-1$ 列在全体用户上的**完整联合直方图**，不附行姓名。此时把行的肯定数总和为偶数的比例给算法，已足以支撑表中两行的上界。物品遗憾还允许真实人群揭示后再给用户最优分组。其下界即使公布用户侧任意阶精确联合计数仍成立。估值下界没有这个额外条件。知道用户侧所有阶时，可获得整套无序列多重集，当然也知道最优值。

**投稿建议。** 有独立成篇的数学内容，中心宜为这种指定一列、每次获得其余列分布的观察模型及随机化分离。若主要读者是推荐研究者，建议作为[有限精度分析](lattice.tex)的独立伴随证明。单个精确回答的位数可能远超真实数据库的编码长度。如果把“只要一次损失评估就能读出一个边际”作为主贡献，我会建议大改。下面的直接先例已覆盖关键的标量识别现象。有限精度下的查询上界保留了意义，但和目前下界还很远，不适合主张实际可行的提问次数或最优测量成本。

## 最接近的先例

- [Amir 等，NeurIPS 2023，定理 3.3、3.4](https://arxiv.org/pdf/2306.06529#page=5)已明确给出可数域上多重集的单标量解析神经矩单射以及一般的有限见证定理。就本题而言，取有限表为输入集合，其维数参数 $D=0$。一旦对任意两张应区分的表都找到一组参数可区分它们，定理 3.4 直接给出几乎处处只需一次参数取值。其带偏置神经矩结论不宜原封不动套到无截距逻辑损失。这里有目标线性项，允许零行。原稿的正射线极限证明或[有限差分](../orders/loss-queries.md#1-a-stable-finite-difference-on-every-proper-set)都足以给出所需的分离。几乎处处结论还可对可数多个 $N$ 同时成立。需要实际选取一个有理参数时，知道 $N$ 后按文中有限候选办法即可。
- [Barak 等定理 5](https://www.boazbarak.org/Papers/privacy.pdf#page=5)给出二元边际的一般傅里叶可见性条件。[Nakamura，§5.1 定理 5](https://www.mdpi.com/2571-905x/9/5/105)直接陈述给定全部真子集边际仅余一维奇偶自由度的经典事实，也区分一个决策标准在整段相容类上是否确定。因此删一列会在全体边际中留下奇偶自由度，或在查询部分目标时留下逐子立方体常数，都有直接线性代数来源。真正要证明的是这些未知量对**所有**带名字分组及阈值的联合影响。
- [Feldman，定义 2.1](https://arxiv.org/pdf/1608.02198#page=12)的统计查询允许任意有界函数和给定正容差。这里每次只能读一类固定逻辑目标，零容差是特别强的理想化。[Abbe 等，§1](https://arxiv.org/pdf/2108.04190#page=2)已明确区分梯度精度及其与样本量的关系。后者研究训练模型的学习能力，没有给出这类具名边际下的两种决策损失。
- 查过 finite witness theorem、analytic neural moments、exact statistical queries、binary contingency margins、omitted-coordinate marginals、parity、conditional sampling、random restriction 和相关词的交叉。未查到直接给出上述两行的先例。这是有时点和检索范围限制的判断，不能保证优先权。

## 逐项挑战

### 一次回答到底能看到什么？

对固定 $j$，若至少一个非目标变量的联合模式频数不同，就有某个非空集合 $S\subseteq[M]\setminus\{j\}$ 的全一概率不同，因为包含排除可以恢复各格。原稿的混合差分给出某个允许参数使逻辑目标不同。若要求在严格内点上取值，连续性足够。也可以把各个权重都先减半，混合差分仍非零。于是有限个解析差函数的零集之并不能覆盖任何开球。

更精确地，固定目标的完整无截距损失所给的统计量等同于其余列的联合边际和所有 $\mathbb E[X_j X_i]$（$i\ne j$）。前一部分给出非线性项，后者由剩余线性项决定。对带截距的目标还可给出 $\mathbb E X_j$。由此两个观察模型在单次调用层次未必相同，但精确查询数的两行上下界各自都适用。所有下界构造已经保持一次和二次项。原稿说三个目标足以涵盖全部二次项是对的，任意一对名字之外至少有一个被查询的目标。

若只给完整损失的最优参数或只给最终训练值，上述分析不适用。一次查询所有目标的总和并允许对每个目标挑不同参数的模型也不同。若目标索引不计费，允许所有目标参数独立变化，一个精确标量甚至可沿同样的有限见证论证同时区分所有需要的边际。原推导必须保留“一个指定目标”的单位。

### 有限尺寸必须交代

有一个可直接检验的尺寸界。设已经从精确回答获得 $k$ 个不同目标的删一列联合边际，并知道全局行奇偶平均。如果 $N<2^k$，行模式的整套频数已经唯一确定。

确实，两套相容整数频数之差在已查坐标的每条边上和为零，所以在每个自由坐标为已查集合的子立方体上形如 $\chi c$，$c$ 为整数。全局奇偶平均相同意味着这些 $c$ 的和为零。若不全为零，至少两个子立方体非零，每个至少需要 $2^{k-1}$ 份正差额，共需 $N\ge2^k$。因此在固定规模下，$\min\{M,\lfloor\log_2 N\rfloor+1\}$ 次已经足够精确解决两个问题。行大小支持集最长连续段给出的另一上界也应保留。只给奇偶平均时前一种成立，后一种需要知道支持集。

这个整数门槛对确定整套行频数已不能再提高。取 $N=2^k$、$k\ge2$，自由的 $k$ 列遍历全部字串，另两列分别为这个串的奇偶位与其反位，其余列可补零以保证偶数维数。交换最后这对列得到另一版本。两个版本的逐行大小相同，双边一次及二次频率不变，删去任何一个自由坐标得到的边际完全相同。这个例子仅检验行模式的可识别性，不能直接用作非零估值损失的证据。

这一尺寸界解释了为何对数目有限的一份资料不能照抄最坏阶数。原下界可以在 $N=\exp(O(q))$ 的表上实现。确定性时取 $N=2^{2k}\binom{k-2}{(k-2)/2}$，随机化时取 $N=32\cdot2^M$ 即可，必要时把 $M$ 取为四的倍数并比 $q$ 大固定倍数。表的位数对幂次分离很重要。

### 原稿的上界

1. 已知 $\chi p$ 在每个子立方体上的相对值。只在 $\chi=+1$ 那半边取最小值，减去的便是一个非负的、与已查坐标无关的函数 $m_Q$。其均值上界为二。由全局奇偶平均恢复 $\overline m_Q$，便可计算有符号估计。不能在两种奇偶上一起对 $\chi p$ 取最小，后者未必非负。
2. 估计不必是概率分布。最小化时保留偶数阈值网格，在其上有统一误差，故先极小再极大合法。严谨写法是 $\min_{|c|\le1/2}\mathbb E|X_i^\top y/M-c|=(2M)^{-1}\min_{r\in\{-M,-M+2,\ldots,M\}}\mathbb E|S_y-r|$ 对真实表成立，估计表仅照此优化网格分数。
3. 对已查坐标中的两位先做二阶差分，其余位的总和恰好等于 $r$ 时只余一。所有剩余符号的乘积由这一个总和决定，给出式 (1) 的方向和尺度。$k=2$ 时剩余和为零的点质量要保留。变动一位未查坐标时需要的是相邻两个二项概率之差，最大阶 $1/k$，比概率本身小一个平方根因子。
4. 式 (3) 的系数 $1/4$ 来自二元鞅增量。$m_{Q\cup\{i\}}$ 逐点取两个原小立方体的较小最小值，故式 (4) 是精确恒等式。给定实际 $Q$ 后，用同一个边差总和对所有 $y,r$ 生效。先取上确界再对 $Q$ 平均，式 (5) 仍成立。随机所用目标数也属于算法的随机性。下界没有把随机抽取后再挑最难表作为对手的权利。

### 两个自适应下界

- 在确定性实验，模拟均匀基准截至算法停止，然后补齐已查目标集合为 $Q$。此选择依赖算法，但得到的两个完整表在模拟路径每一步都提供相同回答，故给出固定输入。$T,T'$ 在交换时同分布，原稿的平方差除以 $4 M g(0)$ 正确。令 $k$ 是四的倍数，令 $T=U_1+U_2,T'=U_1-U_2$，左右各有 $k/2$ 个独立公平位。两项除以 $\sqrt{k}$ 联合收敛到独立标准正态。给出的两个范围在极限中有严格正概率。局部二项比可由 $\log(g(2r)/g(0))=\sum_{s=1}^{|r|}\log((k/2-s)/(k/2+s-1))=-2r^2/k+o(1)$ 核对，余项在 $|r|\le\sqrt k$ 上一致。两个替代输入在特定分法的正向和负向变化相反，因此各自较基准都至少有一处改善。估值应比较基准和其一，遗憾则只比较两个替代输入。
- 若公布完整用户侧联合直方图，物品可以在所有行里同时置换且不改变此观察。确定性实验可公布某一固定替代版本的用户侧观察，并在运行中模拟基准的损失。最后选到的替代输入都可以通过列置换从该版本得到。这里需要**同一行编号**，只保证两表拥有相同行大小直方图并不足够。若算法在承诺外没有定义，可以先延拓。事实上每个模拟前缀都可补成某个替代输入。估值下界不可使用这个办法，因为这项额外信息直接固定最优值。
- 随机实验可用一个更短的条件式核对尾和与增益。设 $z$ 是普通行，$M$ 为四的倍数。对任何平衡 $y$，给定 $S_y=r$ 时，吸收 $y$ 后各位可交换，乘积为 $(-1)^{(M-r)/2}$。因而在替代世界普通行的分数分布恰为
  $$
     2^{-M}\binom M{(M-r)/2}
          \left[1+\theta\eta(y_a-y_b)(-1)^{(M-r)/2}r/M\right].
  $$
  一方面，按上尾求和得到原稿两个交错二项前缀。严格尾和弱尾各至多产生 $2\eta$ 倍于原普通中心格的偏移，半格余量足够保持中位数。另一方面按 $|r-u|$ 加总，在 $d=M/2$ 端选择有利的 $y_a-y_b=\pm2$，增益变化的绝对值为
  $$
           \frac{u\,\Pr(S_{M-2}=u)}{32M(M-2)}
  $$
  其中右端的 $S_{M-2}$ 是 $M-2$ 个独立公平符号的和。常数同时计入 $\lambda=1/4,\eta=1/8$ 和二元化。这个有利的组合只用于给最优值定下界，算法自己的输出可能有别的中位数。因此平均分数与基准的比较要用输入分布上的凹性，原稿正是如此。
- 隐藏对在集合 $B$ 中均匀产生且先于算法的私有随机带确定。直到首次问到其中一个名字前，算法沿基准路径行动。故即使在自适应实验中，命中概率上界 $2q/|B|$ 也合法。与其直接把估值的随机下界解读成固定成功概率结论，宜保持原文的期望损失要求。尤其遗憾的平均下界本身没有给所有置信度的最优阶。

### 正容差和归一化的区别

原稿有限差分、单侧抽样及统一单项式抽样的上界通过。单侧抽样可允许同一物品重复并作不同选择，因为这部分仅估计最优值。要交付真实物品分组则须改用原来的 $M$ 个物品。输出长度下界依赖选取一个允许的舍入答复机制。保证对所有有界误差时这合法。知道误差独立同分布是另一模型。

若采用 $T\ge1$ 的归一化非线性项 $\Phi_T(x)=T^{-1}\log(2\cosh(Tx))$，可保留同一有限差分而无需把精度阈值再除以 $T$。以下是我对原稿第 1 节的直接核查和补充。仍以 $1/K$ 为步长，正负各半，$K$ 为偶数。用[双曲余弦的经典乘积公式](https://dlmf.nist.gov/4.36#E2)，逐项用原稿的积分表示。差分后各项同号，单调求和得
$$
     \frac{|d_{K,T}|}{2^K}
       =\frac{1}{T}\int_0^\infty
        \frac{\sin^K(s/(2K))}{s\sinh(\pi s/(2T))}\,ds.
$$
在 $s\in[\pi K-\sqrt K,\pi K]$，正弦的 $K$ 次幂至少 $7/8$，且 $\sinh x\le x e^x$。因而
$$
   \frac{|d_{K,T}|}{2^K}
           \ge\frac{7}{4\pi^3 K^{3/2}} e^{-\pi^2 K/(2T)}.
$$
反过来，$s<K$ 的积分用 $\sin(s/(2K))\le s/(2K)$ 和 $\sinh x\ge x$，至多为 $2^{1-K}/(\pi K(K-1))$。在 $s\ge K$ 用 $x/\sinh x\le C e^{-x/2}$ 可提出 $C e^{-\pi K/(4T)}$。剩余积分是
$$
   \frac{2}{\pi}\int_0^\infty\frac{\sin^K(s/(2K))}{s^2}\,ds
      =\frac{2^{-K+2}}{2K}\binom{K-2}{(K-2)/2}\asymp K^{-3/2}.
$$
等式由令 $T$ 趋于无穷得到，此时对 $|x|$ 取中心差分，先做两项便得到格点质量。因此对 $T\ge1$，这套差分的最坏误差放大至多 $C K^{3/2}e^{C K/T}$。原文无截距逻辑损失的偶部等于 $\Phi_{1/2}/2$。上述推导只估算同一套差分代价，不声称所有方法都必须放大这么多。原决策上界还需支付多项式逼近的系数和与统一逼近的样本成本。

## 独立合成复核

受审程序 SHA-256 前缀 69ab6c27b862，按原环境重放得到全部原结果。下列独立程序前缀 c93e829ef3c4，包含一个结尾换行。根项目 CPython 3.12.16、NumPy 2.5.5，锁文件 SHA-256 前缀 fbc425c3b208。全部为合成穷举或二项系数计算，无个人数据、训练、抽样或留出。采用整数与有理数作比较，最后的差分检验用 220 位十进制精度和显式松界。仓库根执行。

- 4 位表上，遍历 $k=2,3$ 和 $N<2^k$ 的 246,124 个行多重集，已给行大小与所查删列边际的组合均唯一。另对 $k=2,\ldots,10$ 在 $N=2^k$ 显式检验不同输入有相同观察。最小尺寸试验允许奇数行，因为这一组只检查行模式分布。
- 8 位、三种包含零概率的合成总体、247 个至少两个自由位的子立方体族、70 套分组和 9 个阈值，共 466,830 种组合。根据每条边的量重建相对值，再直接检验有符号估计误差与协方差界。每个大小的平均边差和均和最小值递推一致。
- 确定性构造检查 $k=4$ 至 256 的八个大小，输出 $k^3$ 乘见证差距平方。随机构造通过上方条件分布直接对全部可行锚点总和及方向差的外包枚举，检查 $M=8$ 至 256 的十一个大小。输出 $M^2$ 乘最优值差，约从 0.01953 到 0.01525。另对 40 个偶数阶、四种温度选法核对归一化差分尺度。这些有限数字都不能代替渐近证明。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 2,3 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as Q
from math import comb, isqrt
from itertools import combinations_with_replacement, product
from collections import Counter
import numpy as np

def parity(x):
    return (-1)**x.bit_count()

def signature(rows,k):
    edges=tuple(tuple(sorted(x&~(1<<j) for x in rows)) for j in range(k))
    return tuple(sorted(map(int.bit_count,rows))),edges

# For k=2 the first collision is at N=4. For k=3 there is none until N>=8.
cases=0
for n in range(1,8):
    for k in range(2,4):
        if n>=2**k: continue
        seen=set()
        for rows in combinations_with_replacement(range(16),n):
            sig=signature(rows,k)
            assert sig not in seen
            seen.add(sig)
        cases+=len(seen)
print('singleton tests',cases)
for k in range(2,11):
    rows=[[x+((1 if parity(x)==s else 2)<<k) for x in range(1<<k)] for s in (1,-1)]
    assert signature(rows[0],k)==signature(rows[1],k)
    assert set(rows[0]).isdisjoint(rows[1])
    for i,j in product(range(k+2),repeat=2):
        v=[sum((x>>i)&(x>>j)&1 for x in r) for r in rows]
        assert v[0]==v[1]
print('boundary pairs',9)

# Direct reconstruction of each signed estimate by row sums on omitted-coordinate edges.
m=8
X=np.arange(1<<m,dtype='int64')
chi=np.array([parity(int(x)) for x in X])
signs=1-2*((X[:,None]>>np.arange(m))&1)
Y=signs[signs.sum(1)==0]
thresholds=np.arange(-m,m+1,2)
tests=abs((signs@Y.T)[:,:,None]-thresholds).reshape(1<<m,-1)
tot=0
for t in (11,29,71):
    p=1+((X+2)*(X+13)*(X+17)%t)
    p[(X*t)%37 < 4]=0
    p+= ((X>>5)&1)*(t//2) * ((chi+1)//2)
    M=int(p.sum())
    target=int(chi@p)
    means={}
    worst={}
    boundary={}
    for mask in range(1,1<<m):
        k=mask.bit_count()
        if k<2:continue
        names=[1<<j for j in range(m) if (mask>>j)&1]
        block_ids=np.unique(X&~mask,return_inverse=True)[1]
        visible=np.zeros(1<<m,dtype='int64')
        for j in names:
            idx=X[X&j==0]
            L=p[idx]+p[idx+j]
            visible[idx+j]=visible[idx]-chi[idx]*L
        z=np.full(1<<(m-k),10**6,dtype='int64')
        active=chi==1
        np.minimum.at(z,block_ids[active],visible[active])
        known=visible-z[block_ids]
        mins=chi*p-known
        assert min(mins)>=0 and mins.sum()<=2*M
        assert int(mins.sum())==target-int(known.sum())
        for j in names:
            assert np.all(mins==mins[X^j])
        est=(1<<m)*chi*known+chi*(target-known.sum())
        dif=((1<<m)*p-est)@tests
        G=np.zeros((len(z),tests.shape[1]),dtype='int64')
        np.add.at(G,block_ids,chi[:,None]*tests)
        assert np.max(abs(G))<=4*comb(k-2,(k-2)//2)
        const=0
        edge=0
        for j in range(m):
            h=1<<j
            if mask&h:continue
            const=max(const,int(abs(G[block_ids]-G[block_ids[X^h]]).max()))
            edge+=int(abs(mins-mins[X^h]).sum())
        assert 4*2**k*int(abs(dif).max())<=(1<<m)*const*edge
        means[mask]=int(mins.sum())
        worst[mask]=int(abs(dif).max())
        boundary[mask]=edge
        tot+=tests.shape[1]
    for k in range(2,m):
        family=[s for s in means if s.bit_count()==k]
        e=0
        for s in family:
            for j in range(m):
                if (s>>j)&1: continue
                e+=2*(means[s]-means[s|(1<<j)])
        assert e==sum(boundary[s] for s in family)
        assert k*sum(worst[s] for s in family)<=(1<<m)*2*e
    assert worst[(1<<m)-1]==0
print('thresholds, actions, subcubes and laws',tot)

# Synthetic lower bounds. Multiply every probability by a common denominator.
def C(n,t):
    if abs(t)>n or (n-t)%2:return 0
    return comb(n,(n-t)//2)
for k in (4,8,12,16,32,64,128,256):
    u={i:C(k//2,i) for i in range(-k//2,k//2+1,2)}
    w={i:C(k-2,i) for i in range(-k,k+1,2)}
    sq=sum(a*b*(w[i+j]-w[i-j])**2 for i,a in u.items() for j,b in u.items())
    cross=sum(a*b*w[i+j]*(w[i+j]-w[i-j]) for i,a in u.items() for j,b in u.items())
    assert 2*cross==sq and sq>0
    gap=Q(sq,2**(2*k-2)*8*k*w[0])
    print('fixed',k,round(float(k**3*gap**2),10))
def score(masses):
    mid=sum(masses.values())//2
    below=0
    for v,n in sorted(masses.items()):
        if below+n>=mid:break
        below+=n
    return sum(n*abs(v-u) for u,n in masses.items())
for m in (8,12,16,20,32,36,64,68,100,128,256):
    u=2*((isqrt(m)+1)//2)
    assert (u-1)**2<=m<=(u+1)**2 and u<m//2
    B=m*2**m
    v={i:C(m,i) for i in range(-m,m+1,2)}
    ht=m*(2*sum(v[i] for i in v if i<u)+v[u])
    scores={}
    for z in (-2,0,2):
        vals={i:n*(8*m+z*((-1)**((m-i)//2))*i) for i,n in v.items()}
        assert sum(vals.values())==8*B
        for d in range(-m//2,m//2+1,4):
            counts=Counter(vals)
            counts[-d]+=16*B-4*ht
            counts[d]+=8*B+4*ht
            assert sum(counts.values())==32*B
            scores[z,d]=score(counts)
            if d==m//2:
                assert 2*sum(counts[i] for i in counts if i<u)<=32*B
                assert 2*sum(counts[i] for i in counts if i>u)<=32*B
    base=max(v for (s,d),v in scores.items() if s==0)
    assert max(scores[2,d]+scores[-2,d] for d in range(-m//2,m//2+1,4))<=2*base
    observed=Q(max(scores.values())-base,32*B*2*m)
    assert observed==Q(u*C(m-2,u),32*m*(m-2)*2**(m-2))
    print('random',m,round(float(observed*m*m),10))

# Arithmetic check of the centered differences. Floating exponential comparisons
# use decimal precision well beyond the cancellation loss in these examples.
from decimal import Decimal as D, getcontext
getcontext().prec=220
trials=0
for k in range(2,82,2):
    for t in (1,2,k,10*k):
        raw=D(0)
        for i in range(k+1):
            x=abs(D(t)*(i-k//2)/k)
            raw+=D((1-2*((i+k//2)%2))*comb(k,i))*(x+(1+(-2*x).exp()).ln())/t
        normalized=-raw*D(k)*D(k).sqrt()/D(2**k)
        assert D(1)/20*(-D(5*k)/t).exp() <= normalized <= D(4)*(-D(k)/(2*t)).exp()
        trials+=1
print('scale tests',trials)
PY
~~~
