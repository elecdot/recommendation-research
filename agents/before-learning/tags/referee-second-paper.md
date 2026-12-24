# 同表重复标签论文终审

2026-12-25 · 本地基线 `147127f` · 18 页 PDF 的 SHA-256 前缀 `8cb485ee56de`。[主文](repeated.tex)和输入按 `repeated,model,channel,trace,design,runs,single,divergences,repeat-prior,onset` 顺序连接十个 TeX 文件，SHA-256 前缀为 `626f50afab82`。下列行号指这一版。只用论文、公开文献、独立推导和合成穷举。

**结论为小修。** 按第 3 节的量词，引理 3、定理 4–5、命题 9、定理 10 的结论通过。没有找到改变所列阶数或推翻同表实现的反例。附录 A.1 的一个一般推论需要限定区间或修改证明，实际用处已经满足所需限定。建议在摘要明确全表匹配的限制，补充最接近的先例。最有说服力的部分是随符号数增长、同一字典同时保护所有方向时的指数界和重放代价，以及少一个或两个符号时精确到乘法常数的不同样本阶。

## 需要修订或消除歧义的地方

1. [附录 A.1 第 42–66 行](onset.tex)的相对导数不等式成立。随后从见证点到采样点的 Taylor 推论，只写了见证点到采样盒的距离上界，区间长度却只有下界。若距离按通常的到集合的最短距离解释，**仅凭所列事件推不出该断言**。固定 $H$，取区间 $[0,L]$ 和 $F(x)=x/L$，见证点为 $L$。在 $1\le x\le2$ 上点点满足相对导数界，也远离根的排除区间，却有 $|F(x)|\le 2/L$，可任意小。这个反例针对事件上的确定性推论，不否定可另选高概率事件。最短修法是规定每个区间长度也至多 $e^{CH}$，或者规定见证点到盒内**每一点**各坐标距离都至多 $e^{CH}$。第 89–118 行的区间长至多 $1/4$，见证格点各坐标至多 $t$。第 215 行只用相对导数界。两处用法都安全。
2. [摘要第 31–47 行](repeated.tex)宜说清，对手可选表，策略对在**每张表**上匹配未标记报告，审计时只能固定在其中一张表，同一身份的标签条件独立同分布。若只要求被审表上匹配，取常数表，先抽末件再任选其余查询，任意两种末件分布都可实现。此时满秩门槛变为 $d$。例如 $m=2,n=3,r=1,T=1$ 时弱要求下任何设计都有完全隐形的变动，本文的 $\beta_1$ 却为正。建议摘要把重放的指数结论也限定在 $d\le T\le c_m S$，注明该段可能为空。
3. [定理 5 第 110–138 行](channel.tex)表后对指数常数的保留正确。表前的 “up to factors depending only on $m$” 容易被误读成已知指数内常数。可直接写第二行的两个归一化代价分别在 $c_m e^{a_m v}$ 与 $C_m e^{A_m v}$ 之间，归一化指 $B_{\rm test}\varepsilon^2/\sqrt n$ 和 $B_{\rm est}\varepsilon^2/n$。第一行对估计只给 $\log(B_{\rm est}\varepsilon^2)$ 的尺度，不能另外提出 $n$ 再要求正指数余量。命题 9 的 $q=1$ 已排除这种加强。
4. [第 8 节第 88–96 行](divergences.tex)给出的两个首项属于**类内**输入 $\pi,\pi'$。若指实际末件分布，应同乘 $\lambda$，即 $\varepsilon\log(1/\gamma)$ 及 $\varepsilon^2/(\lambda\gamma)$。建议直接写 “Before the policy simulation, the divergences between the conditional mixtures grow as ...”。比值结论不变。[设计第 58–63 行](design.tex)的球帽计数也宜显式使用 $B(r,d)\le[e(1+d/r)]^r$，这里要交换上一段二项式上界的两个参数。

## 独立复核

**同一张表的实现。** [模型第 44–146 行](model.tex)对缺色和重色的处理依赖两臂在全部表上匹配。每个互异前缀的有符号末件向量在等分构造里为 $q/m!$，故保留前缀不增加投影 TV。具体核对[式 (10)](runs.tex)，固定两个不同候选后，末报零时前缀必互异。若前缀未见零，则末位有两个候选，若已见零，则两条路径交换两个零的位置。取边界定向为先 $j$ 后 $i$，两种情形下 $i$ 的符号均为正。每个前缀给出 $2/((m+1)m!)$ 的质量。末报非零时，末件由该报告唯一确定，整词概率与两候选的名字无关。抽中同一候选时取另一同类件为辅助，因 $N\ge2$ 总能做到。耦合只用于设计，两臂可以独立运行。

这一点足以从任意 $P_C\pi$ 模拟完整记录，模拟器无需知道 $\pi$。对需要**同一条基准策略**的重放下界，均匀有序异件对确实满足 $\mathbb E[z_i(e_i-e_j)]=z/(N-1)$。扰动系数绝对值至多一，所得类内末件律为 $(\mathbf1+\theta z)/N$。窄区间的两点论证允许基准随设计而变，但零假设和备择向审计者公开的 $\mu_0$ 相同。没有保证任一指定平台基准都同样困难。

完整记录同律不能用作原检验的零假设。取 $m=2$、一锚点和两个报零候选，在式 (10) 中仅对前缀零把扰动反号。两臂仍逐表匹配，目标表的两个末报零分支在末件边际上恰好抵消。若标签能区分两候选，保留前缀时记录律仍不同。[第 6 节](runs.tex)投影到末位报告和标签后再检验，避开了这种误拒。

**谱、构造和有限样本。** [引理 6](trace.tex)把整段次数提升到同一球面齐次空间，故对角和只付一次 $B(r,4A)$。先以 $N\ge n/m$ 和 $d\le m d_0$ 确保剩余维数，再以 $d^2/T\ge r/c_m$ 吸收各段增长，未丢掉 $\log d$。以 $\|Qv_s\|_2\le N b_s$ 将 $\nu$ 换为真实均匀目录预测律，得 $\operatorname{tr}(QG)\le N\sqrt{\operatorname{tr}(QK)}$。舍去大特征值方向后余下至少 $N/4$ 维。此处须有许多弱方向，一对难辨分布不够。

[第 5 节](design.tex)格点、球面卷积、解码各自给线性左逆。球面核的内外积分有同阶 $1/r$ 因子。复增长界后以 $w=\sqrt{1-V^2}$ 得 $-Tw^2/8+lw\le 2l^2/T$。去掉零坐标后，Poisson 条件化与 Stirling 比较的开销为 $e^{O(r)}$，在所用中间区间可吸收。忽略后续读数可在计数上无放回抽子样本。构造允许随 $T$ 改变，未证明一个字典跨所有读数都最优。

[第 6 节](runs.tex)中 $Y$ 的分拆只依赖末报和标签，故在零假设下完整的随机化输出律确由 $\mu_0$ 确定。体积装填后的 $\ell_1$ 分隔来自坐标差至多二。条件高斯只在对称凸截面上条件化，允许至多 $1\%$ 先验质量达不到间距，仍有 $0.99(2/3)-1/3>1/4$，避免破坏矩母函数界。$T<d_0$ 的两种情形可固定首臂，令次臂分别为首臂本身和不可区分的对手。$d_0\le T<d$ 时等权基准和偏权备择的身份 TV 为 $\theta\lambda/2$，记录卡方至多 $\theta^2\lambda\beta_T(p)$。结合 $1/\beta_T\gtrsim_m n$ 和 $1/\beta_T\ge e^{a_m(d+\log n)}$，取几何平均正好给第一行检验的 $\sqrt n$ 和一半指数。已知基准与同额双臂调用的[Diakonikolas 等定理 2](https://arxiv.org/pdf/1708.02728#page=3)、[Chan 等定理 1](https://arxiv.org/pdf/1308.3946#page=3)分别适用。未覆盖中间常数倍 $S$ 的过渡区，也未给出不等预算的下界。

**少一、两个符号。** [命题 9](single.tex)的 $q=1,2$ 要求 $q\le m-1$。若 $q=2,m=2$ 则 $T=1<d_0$，不能援引该命题。反演附加列质量只用缺顶点符号的联合频率，每个概率至多 $3/(2D)$，故两种样本上界都是 $O_m(D^{2q-1}/\varepsilon^2)$。下界中选取的是有向短弧，才能保证 $y_J\ge0$。若有零行则允许任意指定方向。正规化质量 $M=\|h_C\|_1+\|y_C\|_1\le2\sqrt2$ 且有常数下界，故 $|w|\le(M+|s|)\pi\le4\pi$。由 $b\ge A/M$ 得 $\sum_{b_j>0}A_j^2/b_j\le M\|A\|_1=O_m(n^{-1})$，再乘短弧给的 $n^{-2}$ 正是卡方的 $n^{-3}$。基准为零的输出在备择下也为零。有限小 $n$ 用两个候选的 Bernoulli 问题吸收。没有推出 $q\ge3$ 的精确阶。

**附录 A 的其余依赖关系。** 除上面的区间修订，删列插值成立。$t\le c_mS$ 用高次谱，另一分支 $r\gtrsim_m d$ 时以 $\log n\gtrsim_m d$ 吸收次数。减去最小坐标再恢复零和使分子至多 $2(m-1)/n$，分母至少 $1-2(m-1)/n$。两项合并解释了 $d+\log n$。构造的要点如下。

- [第 70–118 行](onset.tex)负坐标的乘积下界另用 $\prod_{c_i>0}c_i\le e^t$。提出逐坐标最小指标后，余下子式总次数至多 $h(h-1)a$，故在本段可以使用有限阶 Taylor，格点见证值至少 $2^{-ht}$。
- [第 120–188 行](onset.tex)在大坐标分支先取两坐标总量最大者，才能保证外部坐标逐个相等。对 $l\notin U$，$|R'(l)|=\binom bl^{-1}/\prod_{j\in U}|l-j|$，插值排除至多 $|U|-1$ 个坏点后仍够 $h$ 个。小坐标分支的截面可以再补一个坐标保证正维，位移和维数均只依赖 $q$。截断误差可在固定导数阶下用 Taylor 系数和吸收。
- [第 192–253 行](onset.tex)先固定邻近子式和方向导数下界，再定扰动半径，最后对所有替换行列式施加相对导数界。方向 $y$ 可随扰动改变，因为前一步保持是对所有单位向量一致的。只对 $\beta\notin M$ 一列的变量求导，故列替换公式无需额外项，计算 $z$ 时须冻结当前 $W^{-1}$。压缩至任一 $(h-1)$ 阶子阵给次小奇异值下界，余项有界。邻近 $h$ 行子式的下界保证所选补列在其中某一点读到 $v$，同一点的指定导数读到 $y$。归纳至多 $m-1$ 步，维数转换不产生 $H$ 外的新对数。

**独有输出。** [定理 10](divergences.tex)要求分母有限且为正。缺色情形已排除，故每类可扩到 $N$。取类内稀有权重和固定倍数逼近下确界时，共享输出逐项为 $o(\gamma)$，不需要二阶光滑性。中央层饱和时只要漏一个符号，还剩至少 $k$ 个替代支撑，$k\ge m$ 确保无法全被排除。均匀化论证可每次平均最大和最小概率，两者差趋零。固定 TV 间距时 Hellinger 的下界与 KL、Pearson 可由稀有基准权重主导的现象相容。

## 与先例和审稿档对照

- [Guo 等定义 2、定理 9](https://proceedings.iclr.cc/paper_files/paper/2024/file/4958a8ad01f524de2ec5274678ffa5a4-Paper-Conference.pdf#page=7)已对给定重复发射求共同左逆。[Szpankowski 与 Weinberger 的极大似然和](https://www.cs.purdue.edu/homes/spa/papers/minimax10.pdf#page=2)和 [Baniasadi 等式 (22)、定理 2](https://arxiv.org/pdf/2612.21294#page=3)也与常数稳定门槛直接相关。建议补入后者。任取 $N'=2\lfloor N/2\rfloor$ 列，赋均衡随机正负号。负协方差和 Cauchy 给 $\beta_T^2\le \sum_s\max_p P_{p,T}(s)/N'$。对 $T\ge1$，Stirling 后以 $C\binom{2j}j4^{-j}$ 控制 $(j+1)^{-1/2}$，卷积给分子至多 $C^{r+1}\sqrt T\binom{T+(r+1)/2-1}T$，$T\ge r$ 时为 $(C'T/r)^{r/2}$ 量级的上界。结合秩已能解释常数门槛的必要性。这个独立推导不能给出中间区间的 $d^2/T$ 指数，也不给出足够多的弱方向。
- [Baran 定理 2.1](https://www.journals.anstar.edu.pl/index.php/sti/en/article/download/238/279#page=4)已含引理 8 复增长估计，建议在第 5 节明确引用。[Vinayak 等命题 4.2](https://arxiv.org/pdf/1902.04553#page=10)、[Zhang 等引理 A.1](https://arxiv.org/pdf/2612.08876#page=13)给一元先例。[Ditzian 条目 N](https://www.acta.hu/download.phtml?id=2283#page=6)给加权谱，[Lee 与 Kennedy 引理 1](https://arxiv.org/pdf/2610.04135#page=9)已有相关统计下界用法。[Kane 引理 9](https://arxiv.org/pdf/1210.1283#page=4)可对照附录的根分解。这里的单纯形系数代价、增长维数下对任意字典的整块控制和有限删列保证仍需另证。
- [Iyer 等定理 4.5](https://arxiv.org/pdf/2510.06183#page=16)确有经典输出下多个相对扩张系数相同的结果。本文可明确强调在 $1$ 处可微的一般凸生成元和候选类内独有输出的显式公式。定向检索未发现完整覆盖本文指数、重放及命题 9 的先例，不能据此断言优先权。

先独立审阅，再对照[一审](referee-repeat.md)、[复审](referee-repeat2.md)、[重放审查](referee-replay.md)和[共用模型的另一稿终审](referee-first-paper.md)。窄区间沿用复审的相对导数路线，A.1 的表述问题也见于该档。论文删去了固定字典跨多个读数和近饱和余项等更强主张，未破坏本稿证明。应用解释以固定表、重置黑箱和已知核为限，未覆盖自然用户重复反馈、隐私或存储收益。

## 可复现的反例搜索

根项目 CPython 3.12.16，`uv.lock` SHA-256 前缀 `fbc425c3b208`。以下代码就是本次合成核查，无训练、拆分或真实样本。第一项穷举 $m=2,3,4,5$ 的全部 $8,81,1024,15625$ 张表及每张表的 $(m+1)!$ 条有序路径。逐词有符号和全为零，目标表每个互异前缀的末报零分支恰好一正一负。第二项取 $m=q+1$，故 $N=D$。零和一范数单位球由 $(e_j-e_l)/2$ 的凸包给出。逐一枚举命题 9 设计的方阵子字典和输出差，在整数尺度 $2D(D+1)$ 上解方程。$D=2,\ldots,13$ 的最大逆放大分别恰为 $D,3D^2$。仅针对所给设计和有限取值，不主张最优常数。

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python -B - <<'PY'
from itertools import product, permutations
from collections import Counter
from math import factorial
def parity(x):
    return (-1)**sum(a > b for i,a in enumerate(x) for b in x[i+1:])
for m in (2,3,4,5):
    A=tuple(range(m+1))
    Y=tuple(range(m))
    x0=tuple(range(1,m))+(0,0)
    # zero is last in report order. The last two items are j,i.
    eps={h:parity(tuple((c-1)%m for c in h+tuple(set(Y)-set(h)))) if len(set(h))==m-1 else 0
         for h in product(Y,repeat=m-1)}
    c={a:-parity(a+tuple(set(A)-set(a))) for a in permutations(A,m)}
    for b in permutations(A,m-1):
        assert sum(c[b+(j,)] for j in A if j not in b)==0
    for x in product(Y,repeat=m+1):
        signed=Counter()
        targets=Counter()
        base=Counter()
        for a,p in c.items():
            w=tuple(map(x.__getitem__,a))
            s=p*eps[w[:-1]]
            signed[w]+=s
            if x==x0 and w[-1]==0:
                targets[w,a[-1]]+=s
                base[w,a[-1]]+=1
        assert not any(signed.values())
        if x==x0:
            assert len(targets)==2*factorial(m)
            assert set(base.values())=={1}
            assert all(v==(1 if i==m else -1) and i>=m-1 and eps[w[:-1]]
                       for (w,i),v in targets.items())
    print(m, m**(m+1), factorial(m+1), 'tables and paths per table OK')
from itertools import combinations
from fractions import Fraction as F
def loss(D,q):
    cols=list(range(D))
    # Scale all column entries by 2D(D+1), giving integer arithmetic.
    L=2*D*(D+1)
    u=[2*(D+1)]*D
    v=[D+3+2*k for k in cols]
    maxloss=F(1)
    for e in range(1,q+1):
        for M in combinations(cols,e):
            for E in combinations([u,v][:q],e):
                for j,l in combinations(cols,2):
                    t=[int(j==k)-int(l==k) for k in cols]
                    h=M[0]
                    if e==1:
                        det=E[0][h]
                        a,b=L*t[h],0
                        prod=lambda k: a*E[0][k]
                    else:
                        g=M[1]
                        det=u[h]*v[g]-u[g]*v[h]
                        a=L*(v[g]*t[h]-v[h]*t[g])
                        b=L*(u[h]*t[g]-u[g]*t[h])
                        prod=lambda k: a*u[k]+b*v[k]
                    z=[t[k]*L*det-prod(k) for k in cols]
                    assert all(z[k]==0 for k in M)
                    assert sum(z)+L*(a+b)==0
                    maxloss=max(maxloss,F(sum(map(abs,z))+L*(abs(a)+abs(b)),2*det*L))
    return maxloss
for D in range(2,14):
    w=[loss(D,q) for q in (1,2)]
    assert w==[D,3*D**2]
    print(D,*w)
PY
~~~
