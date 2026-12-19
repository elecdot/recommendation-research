# 冻结动作编码和只给总收益的检验复核

2026-12-19 · [终审补记](final-review.md) · 受审 [switch_code.py](switch_code.py)、[switch.json](switch.json) 的 SHA-256 前 12 位为 `6cb6c43605bf`、`a404e9ecc3ba`。本次只使用已经生成的动作表、汇总与合成输入，没有打开个人排名或重新拟合。

**结论通过，有一个必要的成本限定。** 投影策略可用 1,125 位相对编码重放。双方须共有训练组的精确二值 Gram、人数、匹配与格子的次序、门槛及逐格一致的 ME6 基线。公开计数精确决定链条的顺序；基线在链条的哪个位置另由 ME6 拟合决定。若使用同一实现从 Gram 重算基线，要固定求解器版本和数值约定，核对动作摘要。若无法重现，须另存基线或修正信息并计费。摘要只能检查一致性。1,125 位也不恢复原 315 项清单内的 174 项无变化身份或训练计数。

## 单调链条的精确版本

对匹配中一个目标 $j$ 和观测 $u,v$，写 $c=uv$。令 $A$ 是目标符号和加上与另外两项的符号乘积和，后两项分别乘 $u,v$。这些是能从二值 Gram 和人数精确还原的整数。三个比较没有共有食物，均匀伪样本对这里的符号和及交叉项贡献为零。令 $t=(n+1)\mu_3$ 为拟合的三阶矩乘平滑后的分母，$\delta=4(n+1)10^{-10}$。于是

$$
4(n+1)J=A+ct,\qquad
ca=+1\quad\Longleftrightarrow\quad
\begin{cases}
t\ge -A-\delta,&c=+1,\\
t>A+\delta,&c=-1.
\end{cases}
$$

有符号质量恰等于负容差时选正号，所以第二行必须严格。按 $t$ 从小到大，12 个定向动作 $ca$ 各自至多从负翻为正一次。$n=2000$ 时 $\delta=0.0000008004<1/2$，不同整数边界的次序不变，同一整数边界先切 $c=+1$。程序的整数键 $-2cA+\mathbf1\{c<0\}$ 正确。同键整组一起跳，故**至多**有 13 个状态。用共同链上正号个数表示状态，两种规则的级数差绝对值就是翻转格数。任意不共享低阶矩的外来规则不享有该保证。

这个推导对给定实数 $t$ 成立。浮点逐项求和若把同键格子分开，数学链条无法自行校正。原程序在真实训练 Gram 上检查了基线重构及六种目标动作的整表往返，冻结表因而有直接验证。这里独立检查了六份表的定向变化、编码字段和动作摘要，并在合成 Gram 上检查完整排序和展开，未重建真实训练 Gram。若希望只依靠整数公共量生成链条，可用上述整数键，并固定基线级数或给出可逐格复现它的实现。

## 位数与信息内容

设 $k$ 是实际变化的匹配数，$d$ 是实际变化格数。头部 12 位和 16 位足以给出 $0\le k\le3150$、$0\le d\le37800$。令 $i_1<\cdots<i_k$ 为从零起的活动编号。按余字典序，组合索引为 $\sum_{j=1}^k\binom{i_j}{j}$。逆向从最高位置起减去可容纳的最大二项系数即可。对正长度 $s_1,\dots,s_k$ 的切点 $\sum_{j\le r}s_j-1$ 使用同一映射，得到 $\binom{d-1}{k-1}$ 种可能。最后按活动编号顺序附上方向。$k>0$ 时长度为

$$
28+\left\lceil\log_2\left[\binom{3150}{k}\binom{d-1}{k-1}2^k\right]\right\rceil .
$$

$k=0$ 只送头部。组合空间允许超过 12 的分段，也允许走出链条的方向，因此有些消息不用。该式给出一个可实现的编码长度，没有证明最优。

| 策略 | $k$ | $d$ | 直接翻转格编码，位 | 链条编码，位 |
|---|---:|---:|---:|---:|
| Full | 663 | 787 | 5,530 | 3,514 |
| Frequency | 315 | 427 | 3,385 | 2,165 |
| Training | 315 | 422 | 3,353 | 2,155 |
| Raw calibration | 262 | 320 | 2,674 | 1,801 |
| Projected | 141 | 179 | 1,651 | 1,125 |
| Public order | 61 | 71 | 757 | 558 |

若要保留任意 315 项清单的身份与各自绝对级数，$\lceil\log_2[\binom{3150}{315}13^{315}]\rceil=2638$ 位足够，执行其余匹配仍需要基线。4,937 位的原协议还保留 315 个实际计数。预共享的随机清单另有节省身份信息的机会。表中是统一编码的成本，适用于给定的冻结比较，不能据此改变事先约定的收费尺度。

## 只给人数和总收益的整数检验界

[check_simple.py](check_simple.py) 只用标准库。它以受审稿表 6 给出的 $(n,S)$、全域得分 $-44,\ldots,51$ 和五档固定下注为输入。每注的对数因子严格凹。把相差至少 2 的两行各向中间移一格会增加所有乘积，反向把两内点推至其中一点落在端点会减少所有乘积。于是整数上界用均值相邻两格，下界用端点及至多一行内点。每个得分均能独立取到，故仅给 $n,S$ 时这两个界都能达到。表内是有理数精确计算后显示的小数。

| 文件 | $n$ | $S$ | 最小 $W$ | 最大 $W$ |
|---|---:|---:|---:|---:|
| 实际决策 G | 500 | −91 | 0.118420234994 | 0.273444231310 |
| 评估 E | 2,000 | −600 | 0.008396537202 | 0.034954364379 |
| 构造 A、B 各自 | 2,000 | 3,002 | 0.134003947160 | 204.331125703122 |

G 和 E 均有 $S\le0$。对每个非负价格，各注的平均因子至多为 1，故乘积也至多为 1。终点全价格二值决定额外需零位。若要支持完整数值曲线或注册价格下任意后续输入，按原稿命题 3 与定理 4，需要区别同一 $(n,S)$ 下的全部得分直方图。脚本先乘 95 个分母的倒数，再乘分子，利用反射只计算高斯二项式的下半部分。整数系数之和经反射恢复后核对 $\binom{2095}{95}$。E 的指数 $87400$ 对应二进制对数 538.225607211480，需 **539 位**。全局峰值在 $S=7000$，需 540 位。若再给出 E 的实际 Gram 或其他汇总，539 位不能直接沿用。

| 人数 | 刚能买入的最小 $S$ | 每千次毛增益 | 前一总和的最大 $W$ | 该总和的最大 $W$ |
|---|---:|---:|---:|---:|
| 500 | 1,164 | 0.246349206 | 19.991677146 | 20.096071044 |
| 2,000 | 2,580 | 0.136507937 | 19.954258710 | 20.059044329 |

这些价格均为 $q=189/200$ 每人，$U=164$。上表只说存在一个可买入的文件，同总和的其他文件仍可能拒绝。功效需要指定抽样分布。

## 复核命令

从仓库根目录运行，根项目锁定环境。第一条不读任何文件作为数据输入。

~~~bash
uv run --locked --offline python -W error agents/collaborative-memory/orders/check_simple.py
~~~

<details>
<summary>独立核对组合字段、冻结动作、合成链条及 113,400 个边界位置</summary>

以下只加载现有门控动作表，不调用原程序的训练入口。合成部分用固定随机种子生成 2,000 行位置排列，直接从符号算整数边界，并在每一个边界及其前后各 $10^{-10}$ 处检验展开结果。

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
uv run --locked --offline python -W error - <<'PY'
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import numpy as np
import sys

folder = Path("agents/collaborative-memory/orders")
sys.path.insert(0, str(folder))
import switch_code as sw
from moments import BLOCK
def forbid_read(*args, **kwargs):
    raise RuntimeError("No cohort access in this check.")
sw.s.cohort=forbid_read
release=json.loads((folder/"switch.json").read_text())
gate=json.loads((folder/"gate.json").read_text())
path=Path("artifacts/collaborative-memory/orders/fitted/gate.npz")
with np.load(path,allow_pickle=False) as f:
    actions={k:f[k] for k in ["me6",*release["tests"]]}
assert release["fixed_list_action_bits"] == (comb(3150,315)*13**315-1).bit_length()
def inverse(z,n,k):
    # Classify each descending possible position as included or excluded.
    assert 0 <= z < comb(n,k)
    seen=[]
    for j in reversed(range(n)):
        if k == 0: break
        p=comb(j,k)
        if z>=p:
            seen.append(j)
            z-=p
            k-=1
    assert z==0 and k==0
    return seen[::-1]
def digest(a):
    return sha256(np.asarray(a>0,dtype='u1',order='C').tobytes()).hexdigest()
c=np.array([u*v for _ in range(3) for u in (-1,1) for v in (-1,1)])
base=actions['me6'].reshape(3150,12)
assert digest(base)==gate['digests']['me6']
for name,entry in release["tests"].items():
    a=actions[name].reshape(3150,12)
    delta=(a-base)*c//2
    assert (np.abs(delta).sum(axis=1)==np.abs(delta.sum(axis=1))).all()
    ids=np.flatnonzero(np.any(delta!=0,axis=1))
    size=np.count_nonzero(delta[ids],axis=1)
    d=int(size.sum())
    k=len(ids)
    assert (k,d)==(entry["active"],entry["changed"])
    blob=sw.pack(actions["me6"],actions[name])
    assert (int(blob[:12],2),int(blob[12:28],2))==(k,d)
    choices=comb(3150,k)*comb(d-1,k-1)*2**k
    assert len(blob)==28+(choices-1).bit_length()==entry['switch_bits']
    assert entry['raw_flips_bits']==16+(comb(37800,d)-1).bit_length()
    index,composition=divmod(int(blob[28:-k],2),comb(d-1,k-1))
    assert inverse(index,3150,k)==ids.tolist()
    assert inverse(composition,d-1,k-1)==(np.cumsum(size)[:-1]-1).tolist()
    assert blob[-k:]==''.join('1' if x>0 else '0' for x in delta[ids].sum(axis=1))
    assert digest(a)==entry['decisions']==gate['digests'][name]
    print(name,k,d,len(blob),'PASS')
# Synthetic training counts only. Test exact integer comparison thresholds
# at, one grid step before and one grid step after each boundary.
rng=np.random.default_rng(3300180)
n=2000
positions=np.argsort(rng.random((n,10)),axis=1)
left,right=np.triu_indices(10,1)
z=(positions[:,left]<positions[:,right]).astype('i8')
X=2*z-1
single=X.sum(axis=0)
pair=X.T @ X
A=[]
for j in range(3):
    t=BLOCK[:,j]
    p,q=np.delete(BLOCK,j,axis=1).T
    for u in (-1,1):
        for v in (-1,1):
            A.append(single[t]+u*pair[t,p]+v*pair[t,q])
A=np.column_stack(A)
den=10**10
threshold=-c*(A*den+4*(n+1))
order=sw.permutation(z.T@z,n)
assert np.array_equal(order,np.argsort(threshold,axis=1,kind="stable"))
for side in (-1,0,1):
    for j in range(12):
        t=threshold[:,j,None]+side
        action=np.where(A*den+c*t >= -4*(n+1),1,-1)
        oriented=action*c
        sorted_signs=np.take_along_axis(oriented,order,axis=1)
        assert np.all(np.diff(sorted_signs,axis=1)<=0)
        assert np.array_equal(action,sw.expand((oriented>0).sum(axis=1),order).reshape(-1,12))
print('Exact checks at/before/after boundaries',3*12*3150)
sw.exercise()
print('Original synthetic tests passed')
PY
~~~

</details>
