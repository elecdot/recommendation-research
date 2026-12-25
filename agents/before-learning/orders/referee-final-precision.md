# 估值与选择的合稿终审

2026-12-25 · 委托内独立审阅 · [主稿](precision.tex) · 受审 18 页 PDF 的 SHA-256 前缀 a9ce5a74059a。按 precision、setting、exhibit、cells、precision-upper、precision-lower、precision-error、decision、survey、prec-prior、small、min-regret 顺序连接 TeX 文件，前缀 47514d3b2090。

**通过，建议澄清三个范围。** 通读合稿后，未发现会推翻两项主定理、附录决策阈值或问卷汇总的问题。看过 PDF 的图表，独立读取绘图坐标，另算了小型决策例。问卷部分仅核对[汇总结果](survey.json)、[补测次数](purchase.json)、[整数证书说明](referee-survey.md)与[博弈复核](referee-game.md)。没有读取个人资料或另跑档案优化，没有独立核查文献优先权。

1. [摘要](precision.tex)中建议注明每张直方图的误差范围为 $0<\delta\le1/4$，阶数为整数 $R\ge2$ 或全部，最坏情况允许表长变化。摘要的共同唯一最优指整套分组，两个分组一起反向视为同一选择。
2. 第一节定理 1 后比较 TV 与逐格误差的句子宜明确指 $R=\infty$。只要固定有限阶数，即使没有任何误差，也可能保留正的估值和决策损失。共享模型的两套 Gram 等价说明以两轴都报告为前提，定理 1 上界只用物品一侧。
3. [第六节](decision.tex)有同一个唯一最优用户分组。[附录 B 的 32 人、12 件物品例](min-regret.tex)只需要共同最优值和共同的最优用户赋值集合。该例具有多个用户最优赋值，不宜将第六节的唯一性一并套用。另应区分给出所有具名用户在均匀物品上的联合分布，与给出用户和具体物品的配对答案。

## 联合核对

- [上界](precision-upper.tex)抽到同一物品时复用回答、重抽随机位。先按各阶直方图的格数转成一范数，再经随机核，故没有误用一般的 $\ell_p$ 收缩。各次数分别选择报告阶数，兼顾 $p$ 趋近一和截断点 $J/H<1$。取中位数并优化对所有物品组号的一致近似，分别给出一次和两次的误差上界。
- [下界](precision-error.tex)对少量不同锚位置用奇函数的一致事件界，对很多不同位置用逐格概率界。误差证明确实在单独的词分布上成立，故缩成第六节的额外一类物品构造时可直接复用。若固定物品动作，用户事后总能按配对符号作最佳回应。第六节在普通物品标签均值高、低两段均控制了相同动作在两个世界的平均表现，允许抽签。最优值披露和用户分组披露均不泄漏决定特殊物品归属的符号。
- [附录 A](small.tex)在 $N=2^R$ 时用另一轴的行和排除估值差异。剩余的列置换可改变具名物品动作，故与附录 B 奇数阶同样大小即有正遗憾相容。偶数阶的两行补充、最少列数的额外行用一般二元表。结论没有同时要求半正则或两个轴都取各自最小值。
- 第七节的各数与汇总一致。最大保证和最小遗憾各自选策略，用户都允许在得知实际人群和物品分法后最优分配。若公布分布后即可按实际抽签结果挑对手，博弈会改变。前五名、四阶资料下四个可能收益相隔六个基点。询问同一计数的两个自适应二元阈值足以辨认，三阶所报次数只对应此次执行。

## 图示与小例的独立核验

在仓库根目录执行以下代码。使用根项目 CPython 3.12.16、NumPy 2.5.5，锁文件 SHA-256 前缀 fbc425c3b208。[绘图坐标](cells.tex)前缀 bdcbf9705019。全为确定性合成计算，没有训练、抽样或留出。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 0,1 uv run --locked --offline python -B -W error - <<'PY'
from pathlib import Path
from itertools import combinations
from collections import Counter
from math import prod
import re
import numpy as np
src=Path('agents/before-learning/orders/cells.tex').read_text()
def read(a):
    x=np.zeros((102,102),dtype='int64')
    for i,j,k,l in re.findall(r'\((\d+),(\d+)\) rectangle \((\d+),(\d+)\)',a):
        x[102-int(l):102-int(j),int(i):int(k)] += 1
    assert set(x.flat)=={0,1} and np.array_equal(x,x.T)
    assert np.all(x.sum(0)==51) and np.all(x[:,:51]+x[:,51:]==1)
    assert (x[:,:35].reshape((102,5,7))==x[:,:35:7,None]).all()
    return x
a,b=map(read,src.split('newcommand')[1:])
p=list(range(0,35,7))+list(range(35,51))
def hist(X,I):
    return np.bincount(X[:,I] @ (2**np.arange(len(I))),minlength=2**len(I))
checks=0
for c in range(1,6):
    for I in combinations(p,c):
        assert np.array_equal(hist(a,I),hist(b,I))
        checks+=1
assert checks==27895 and (a!=b).sum()==1024
assert [X[:51,:51].sum()+X[51:,51:].sum() for X in (a,b)]==[4282,4210]
assert [hist(X,p[:6])[-1] for X in (a,b)]==[36,35]
def digits(i):
    w=[-1 if (i&1<<j) else 1 for j in range(5)]
    return w+[prod(w)]
def form(e):
    return np.array([[int(w[j]*s*(e if j==0 else 1)==1) for j in range(6)
                      for s in (1,-1)] for w in map(digits,range(32))])
a,b=form(1),form(-1)
assert np.array_equal(a[:,[1,0]+list(range(2,12))],b)
for r in range(1,6):
    for I in combinations(range(12),r):
        assert np.array_equal(hist(a,I),hist(b,I))
def score(X,J):
    v=sorted(2*X[:,J].sum(1)-6)
    return sum(v[16:])-sum(v[:16])
scores=[(score(a,J),score(b,J)) for J in combinations(range(12),6)]
assert len(scores)==924
assert Counter(scores)=={(0,0):20,(32,32):360,(48,48):480,(48,72):32,(72,48):32}
print("both exact comparisons passed")
PY
~~~

图中绿框的成功数分别为 4282、4210，分母均为 5202。指定的六件联合计数为 36 和 35。另一小例的原始分数分母为 384，任一世界单独可取 72，共用动作的平均分最高为 60。从分数对为 $(48,72)$ 和 $(72,48)$ 的动作中各取一个，等概率抽签可在两个世界中都实现期望分 60。因此两表上的最小最坏期望遗憾恰为 $12/384=1/32$。
