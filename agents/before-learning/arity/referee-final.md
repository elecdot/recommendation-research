# 匿名复核意见 · Dense CSP 的元数代价

2026-12-25（工作区日期）。审读 [原稿](paper.tex) 全部八个 TeX 文件、[伴稿](../sampling/paper.pdf) 中所用的定理和证明。下列行号、判断指送审时的版本。仓库基线 `14d7a7a`，主稿当时尚未单独提交。按 `paper lower coarse quick testing refine application scope` 顺序拼接各 `.tex` 的 SHA-256 为 `7d711fc232cea2192b878985b44c364c94545693791992fc815ef4fcdc5176a0`，伴稿 PDF 的 SHA-256 为 `2949997cfb5fba392c51e525f9f0ecb11863d67555990e11ae17da61b401129a`。

## 裁决

**值得按理论顶会标准准备。若只收到目前的 20 页正文，我会弱拒。若同时提供可匿名核查的完整证明、处理旧文献冲突并明确计分口径，我倾向支持送审。** 我在送审版声明的范围内未找到主定理的反例或不可修复的推理断点。简单路线和下界的置信度高。全精度路线的置信度稍低，原因是它依赖另稿六节中的构造及其在新条件下的迁移，有限枚举无法检验这一点。

最有分量的贡献是同时让元数、标签数、精度和总体规模变化，匹配自适应点检查下界与均匀诱导子实例上界，得到 \(r^{5/2}\log^2(2q)/\varepsilon^2\) 的总体截断率。对照伴稿，固定元数的标签平方对数、可同时实现三类有利依赖的定性答案都已存在。此稿新鲜之处在于两侧出现相同的分数次幂。测试部分只给出下界，已能在特定口径下否定近线性元数猜想，值得独立标为定理。顶会竞争力取决于完整证明能否经受独立复述，以及有无同期覆盖结果。下述检查不构成穷尽式优先权证明。

## 最可能影响结论的三处

1. **式 (28) 的来源。** [refine.tex](refine.tex#L430) 调用的是伴稿 §2.2 至 §7 的条件编码构造。伴稿定理 2 的数值界不足以推出它。建议把式 (28) 写成单独引理，列明先验可随根原子改变、父子之间允许加任意共同细化、\(K_t=2^{t-l}\)、码长常数独立于外层 \(\mathcal G\) 的原子数上界。随稿附匿名证明或精简附录，从伴稿式 (6)、(8)、(9) 及 §3 至 §7 即可组织。还应附上有界元数的 §9，或提供能长期访问、版本固定的匿名伴稿。正文的相对仓库路径不能替代这些文件。
2. **条件分布与均值。** [refine.tex 213–249](refine.tex#L213) 的结论成立，前提是把 \(W_C,d_C\) 当成在固定父节点下对所有 cell 的平均。固定一个 cell 时，旧高斯和的条件均值可能很大，直接使用平移不变性会错。建议加入下节的一行等式并明说零权坐标的处理。
3. **文献表面冲突和误差单位。** 固定 \(r=2,\varepsilon>0\) 时，旧文某些印刷公式看似只需一个 \(\log q\)。应在主稿中直接引出矛盾及伴稿的反例。相反，在无序集合以 \(n^r\) 为分母的口径，固定 \(\varepsilon\) 而令 \(r\) 增大时估值会变得平凡。摘要或定理后应马上给出变换和非平凡区间。

## 证明核查

### 分布改变、退化和条件编码

- 式 (20)–(22) 的对偶证明在有限支撑上成立。给所有价格减同一数后，支撑最小正质量和 \(H\) 的有限一阶矩保证目标在价格最大值趋于无穷时趋于无穷。存在并列时，对每种最大化集合分别允许随机选择，分离定理给出具有规定边缘分布的最优耦合。标准高斯的均值为零，故 \(W\) 可以自由平移目标。一般分布下，目标平移 \(v\) 会增加 \(\langle\mathbb E H,v\rangle\)，并不一定为零。式 (22) 用价格惩罚 \(C\sqrt{a+d}\|x\|\) 后比较两个分布函数，在 \(\mathbb E F(G)\) 两侧约 \(R\sqrt{a+d}\) 外分别积下尾和上尾，余项 \(O(Re^{-a})\) 与维度、价格数无关。\(R=0\) 直接取零。式 (20) 顶端尾项 \(2e^{-k}W\) 可并入 \(CW/\sqrt k\)。
- 令 \(P=\mathcal G_{t-1}\)，\(J\) 为抽中的 cell，\(\overline M_J=\mathbb E[M_{t+1}\mid P,J]\)。选 cell 的概率只依赖父节点，随后新增高斯的协方差由 \(P\) 确定。故
  \[
    \mathbb E[\langle H,A(\overline M_J-M_{t-1})\rangle\mid P]
     =\langle \mathbb E[H\mid P], A(\mathbb E[\overline M_J\mid P]-M_{t-1})\rangle=0.
  \]
  在各 cell 内对**居中后的**目标应用式 (22)，再按上述等式汇总。若 \(\alpha_{t,h}=0\)，单调性使该坐标迄今所有增量方差都为零。删除这些坐标不影响配对或 \(W\)。若全部删除，增益和距离均为零。若旧方差为零而新方差正，卷积直接给出新增方向的标准高斯。
- 一个可检查的压力例子。取独立公平符号 \(B,C,D\)，列向量 \(A_{BCD}=((B+C)/2,D)\)，末端 \(Z\) 为相应点质量。第一步取 \(H=(G,0)\)，令 \(B=\operatorname{sgn}G\)。第二步独立抽 cell \(C\)，把权重增到 \((1,\mathbf1_{B>0})\)，以独立 \(G_2\) 令第二坐标为 \(\mathbf1_{B>0}G_2\)，\(D=\operatorname{sgn}G_2\)。在 \(B<0\) 时 \(D\) 也可独立抽。可在两步间补任意多个空层。条件于 \(B,C\)，额外配对为 \(BC\sqrt{2/\pi}/2\)，在 \(B=-1,C=1\) 为负，且此时居中目标退化为零。对 \(C\) 平均后该项消失。两步总增益 \(\sqrt{2/\pi}\) 与末端配对相符。
- 式 (24) 的密度支配要用上次选中的子原子 \(B\)，不能假设条件于 \(B\) 后旧增量仍独立。固定 \(B\) 也固定其所有祖先与协方差，路径联合测度至多为这些固定增量的乘积高斯测度，条件化付 \(1/\Pr(B)\)。之后普通转移和 cell 抽取不再选择旧高斯。新增量卷积、投影、正权标准化保留支配。原子数给 \(\Pr(\log(1/\Pr B)>2C_*k_u+x)\le e^{-x}\)。即使 \(a_t\) 与此事件相关，\(d_C\le2\sqrt{a_t}\) 与 Cauchy–Schwarz 使超出确定系数的代价可求和。对任一根固定列，指数超鞅在各次新抽高斯上成立。配对求和时普通转移和未来增量的交叉项均为零。
- 式 (23) 的逐级细化只用平均距离。每轮对前误差的系数 \(\beta<1/4\)，足以抵消 \(2^{j/2}(1+l+j)\)。每个父节点的条件对数码长为 \(O(\sum_{j=0}^{t-l}2^{t-l-j})=O(K_t)\)，与 \(C_*\) 无关。任意后续细化用条件 Jensen 至多损失两倍平均距离。这一步与 (28) 的码可在同一竞争分区内合并。

### 式 (27) 至 (30) 与伴稿的接口

1. 两个最大值须共用根和整条分区。在每个最大值中，条件均值处的任何随机动作分数都不会超过该处的最大值，条件 Jensen 再给出 \(V_t\ge0\)。截距在相减时消失。换掉一层只影响本层两项和前一增量。前一增量的权重比 \(1/\sqrt2\) 使两项吸收后的系数分别为 \(1-1/\sqrt2\)、\(16-(18+\sqrt2)/\sqrt2\)，都为正。起始层没有前一增量。\(N=T\) 时直接对有限列表用符号尾界。起始向量取两函数之差，才能使用小的 \(e_0\)。
2. 伴稿的列索引只需一个块、任意有限单纯形。在每个根原子内 \(A,\rho\) 固定，记 \(a=\max(T,l)\)。嵌套条件概率给
   \[
    \sum_{t=a}^{N-1}\mathbb E\,\mathrm{KL}(M_{t+1}\Vert M_{t-1})
      \le 2\{\mathbb E\,\mathrm{KL}(Z\Vert\rho)
                   -\mathbb E\,\mathrm{KL}(M_{a-1}\Vert\rho)\}\le2D .
   \]
   空区间直接略去。行端相应代价至多 \(2\log u\)。在伴稿 §3 的谱块望远镜求和里，首个负端可丢弃，末端质量至多一。将全部 dyadic 指数同时平移 \(t\mapsto t-l\)，舍入底项 \(\sum 4^{-(t-l)}\) 仍有界。§5 同一高斯向量同时编码所有秩。§6 大比值须分别编码去二次项的指数余项与二次误差，否则会多付可能不可求和的 \(m\log(1/m)\)。§7 在 \(j\) 阶阈值用谱尾 \(2^{-j}\) 和指数尾相加，常数可先固定再选权重衰减率。所有码、标志和尺度被保留后，伴稿 (8)–(9) 的条件居中与 Jensen 仍成立。未发现依赖 \(\log|\operatorname{supp} Z|\) 或要求最优分区的隐藏步骤。
3. 式 (29) 先对单个坐标用 \(a\log(a/b)-a+b\ge0\)，再用已知于根的 \(\mu_i d_h^2\) 加权。正概率父原子上 \(p_{t-1,h}=0\) 时两个候选 \(\pi_h\) 都为零。大比值集合的参考质量不超过 \(M/2\)。归一化后代入熵不等式可得到正文的 \(M\log(1+C B^2(D+\log(2u))/M)\)，\(M=0\) 时直接为零。可预测权重用祖先概率的运行最大值，只在普通比值部分使用。两种处理分别需要 (23)、(28)。
4. [application.tex](application.tex#L29) 的共同根通过成功样本集合相交而得到，记录的是中心的真值。目标可能有至多 \(2\rho_*\) 的失败行，分区没有把失败集合当免费信息。式 (33) 以固定行和动作计算，校正项的期望由独立输入块生成，无须对全部 \(q\) 个动作再次取尾概率并集。规范投影的 \(p\) 阶展开只有无单现指标的项，给出 \((Cap/\sqrt b)^a\)。乘以二项系数并从 \(a=2\) 起求和为 \(O((rp/\sqrt b)^2)\)。\(p\asymp\log(2r)\) 与 \(b\asymp(2r)^{16}\) 足够。
5. 罕见尾项递推 \(m_j^4p_j^5\le m_j^{-6}=m_{j+1}^{-2}\)，输入长度 \(b B_*^{(3^{j+1}-1)/2}\le b m_j^{3/2}\)。两最大值相减后所有行都有一致误差界，只有好行要求原始分数在胜者处系数为零。并列时可在好行主动选择第一支，公共罚项保证式 (35)。\(B_j=(2r)^{10}\) 使原始分数的二阶预算至多 \(2(2r)^{-20}\)。主项费用 \(O(\eta^{-1/2}Q\log^2(2r))\)，每个校正项带 \(m_j^{-1/4}\) 的衰减，分配 \(l_j=j+1\) 可求和。先固定 \(m,r,q,\eta\) 再令 \(J\) 趋于无穷，避免要求无限维码。最后使用 \(\sup_{r\ge2}\log^2(2r)/r^{1/4}<\infty\) 和 \(\int_0^1(1-t)^{-1/2}dt=2\)，常数不依赖精度或总体规模。

### 初等上界和短证明

- 对不同位置平均并令碰撞得分为零后，改变一个顶点标签时目标对该行线性。任一最优确定标签在全部正权行上都是最佳响应。首阶正交投影和的方差最多一，故活跃分数半径 \((r\eta)^{-1/2}\)。沿插值路径最大值是有限个多项式的最大值，几乎处处可按任一取得最大值的标签求导，终点只需连续性。
- [coarse.tex 58–119](coarse.tex#L58) 的两个系数来自同批次相减。第一项是 \(\binom{j-1}a-\binom ja=-\binom{j-1}{a-1}\)。积分后第二项对 \(h\) 居中，交叉项消失。每个投影能量最多被两个相邻项收费，每项 \(O(1/N)\)。对不在支撑上的 \(h\)，必须单独展开 \(K^h\)，正文已这样处理。\(s_h=0\) 时真实函数的经验范数为零，无需除零。
- 式 (15) 的门控与估计两族独立，族内不同 \(d\) 重用样本。若 \(d_0<B\)，则 \(w^2=O(d_0)\)，若 \(d_0=B\)，则 \(s_h^2\le Cr\) 且 \(e^{-cB}\) 可抵消 \(r\)。故第二行确有 \(1/q\) 因子。式 (9) 使用分布相对统一先验的散度，避免误引入 \(\log m\)。分层列表与交换匹配给 (17)，固定 \(Q=\log(2q)\) 后把未截断样本数除以 \(Q^2r^{3/2}\)，对数里不再含 \(q\)。\(\log^{3/2}(2r)=O(r^{1/4})\) 足以吸收多出的元数项。
- (1) 的匹配区间应理解为 \(\log(2/\varepsilon)\le A r^{1/4}/\sqrt{\log(2r)}\) 且 \(A\) 固定。比较常数会依赖 \(A\)。对任意固定多项式精度，最终可取 \(A=1\)，进入区间的元数门槛可依赖多项式次数。这个限定不影响主定理。
- [quick.tex](quick.tex) 每个独立位置的平均接受概率 \(1/D\)，至少一次接受的概率 \(1-(1-1/D)^{\lceil D\rceil}\ge1-e^{-1}\)。零列动作允许绝对值对称化。由 \(D=(2q)^{r-1}\) 得 \(O(r^2 Q/\sqrt s)\) 的期望误差。此节只需要伴稿定理 2 的陈述，可放在附录。

### 两个下界及联合区间

- 隐藏名字的均匀置换允许把自适应取点模拟成顺序无放回读取类型。保留槽位中名字的递增事件由算法已选名字决定，计算表时可用这些名字。它在计算**总体**得分时才对其余位置独立且概率为 \(1/b_0!\)。不要把算法选择的有序元组也当均匀元组。
- 式 (4) 来自按种类条件化后对隐藏列表的两次独立抽取。\(h=1\) 时 \(W\) 恰是公平符号，\(M\) 大仍成立。上界中先使用 \(X_1X_2\le(X_1^2+X_2^2)/2\) 使增量非负，才使用超几何阶乘矩界。单侧子高斯尾的尺度为 \(Mh\cdot h=P\)。因此只要 \(s(m/n)\delta^2\le cP\)，总变差可压到 \(1/4\) 以下。这里两侧独立使指数矩可以直接分解。关键在于重叠项含两个因子的乘积，若只剩一个居中因子，同一估计不再直接适用。
- [lower.tex 136–182](lower.tex#L136) 的阈值导数在中心有 \(\sqrt r/n\) 量级，因为提升一个点改变阈值事件需先抽中该点，再使其余 \(k-1\) 次恰在门槛前一格。可明确取 \(b_0\ge12\)，避免小 \(k\) 时二项分布众数落在边界。对缺陷图，记 \(\mu=klE/[n]_2\)，\(W_R=\sum_i d_i^+(d_i^+-1)\)，\(W_C=\sum_i d_i^-(d_i^--1)\)。独立复算得到
  \[
   \mathbb EZ^2=\mu+
   \frac{k[l]_2 W_R+[k]_2l W_C}{[n]_3}
   +\frac{[k]_2[l]_2(E(E-1)-W_R-W_C)}{[n]_4}.
  \]
  行列集合不交排除了反向边重合项。度数界给出 \(\mu^2+O((1+r/M)\mu)\) 的常数倍上界。因 \(M\le r^{3/2}\)，有 \(r^2/(M+r)\gtrsim\sqrt r\)。空图时直接取零。此证据覆盖所有标签选择。
- 建议把 [lower.tex 214–239](lower.tex#L214) 的常数选择写成清晰顺序。先固定投影和缺陷界的绝对常数，再选 \(b_0,A\)，再选 \(D\gg\max(A,\lambda^{-1})\) 使零假设与备择的差在乘 \([n]_r/n^r\) 后仍足够大。取 \(K\gg (D/c_3)^2\)，\(C_0\gg K\)，\(c_0\ll\min(c_3/D,K^{-1/2})\)。此时 \(T\ge1\)，\(P\asymp\min(r^{3/2}Q^2,n/(Kr))\)，每池长度 \(\gtrsim n/M\gtrsim Kr h^2\)。精确等式
  \[
    \frac{P}{\delta^2}=D^{-2}\min\{n,rP/\varepsilon^2\}
  \]
  显示 \(P\) 被截到 \(n/(Kr)\) 时不会失去总体截断，\(h=1\) 或 \(q\) 极大同理。只需用伴稿 §9 处理固定有限个小元数。
- [testing.tex](testing.tex) 中 \(\delta=1\)，行标签是满足总和方程的所有词对。 \(P\le m/K\) 控制零假设下任何代表列表的成功率。恰有一行且不碰撞的质量为 \((rm/n)[n-m]_{r-1}/n^{r-1}\gtrsim rm/n\)。两池命中条件下每一侧的首个命中列边缘均匀，证明不需要两边独立。\(m=KM\) 给 \(nP/m=\Theta(n)\)，另一分支 \(m\asymp\varepsilon n/r\) 给 \(\Theta(\min(n,r^2Q^2/\varepsilon))\)。应在承诺外截断算法并吸收例外质量，送审版已包含。这个证明排除两侧允许错误的点检查器，不能直接改称任意更强预言机的查询下界。

## 两个可直接加入的加强

以下是本次复核提出的推论，**未计入送审版已有结果**。

### 无序估值也可每个集合只给一张布尔表

[scope.tex](scope.tex#L9) 的平均法足以处理有界实表。为保留布尔性，可从已有的两个估值下界分布出发，给每个无序 \(r\)-集独立抽一个均匀顺序，只保留该顺序的布尔表，入参按抽中的顺序重排。算法看到的同一集合始终使用同一顺序。这个随机变换可由首次见到该集合时的私有随机币模拟，观察总变差不增。

记 \(\alpha=[n]_r/n^r\)，\(N=\binom nr\)，\(L\) 为每个顶点不同解码动作数的共同上界。对固定有序实例和标签 \(x\)，无序得分用 \(N\) 作分母，其条件均值恰是有序幂分母得分除以 \(\alpha\)。因重复标签对该顶点所有角色使用同一解码，至多 \(L^n\) 种不同全局行为。Hoeffding 给出
\[
 \Pr\!\left(\sup_x |V_{\rm set}(x)-V_{\rm ord}(x)/\alpha|>u\right)
 \le 2\exp(n\log L-2Nu^2).
\]
在 \(n\ge C_0r^2\) 下 \(N\ge\binom n2\)。大元数时 \(\log L=O(h)\)，取 \(u=C\sqrt{h/n}\) 可使失败概率低于 \(10^{-3}\)。式 (7)–(8) 的间隔至少为 \(c\lambda D\max(\varepsilon,\sqrt{rP/n})\)，适当增大 \(D\) 后可覆盖两次扰动和 \(2\varepsilon\)，因为 \(rP\ge h\)。随后相应增大 \(K,C_0\) 并减小 \(c_0\)。

小元数时以目标误差 \(2\varepsilon\) 调用 [伴稿 §9](../sampling/lower.tex#L127)。\(L=2^h\)，令 \(u=2h/\sqrt m\)，则 \(2u\le e_0=\max(2\varepsilon,4h/\sqrt m)\)，上述失败概率同样极小。两端扰动后的间隔至少 \((13/6-1)e_0>2\varepsilon\)。原检验错误余量能支付这部分失败概率。由此无序布尔估值在 \(\binom nr\) 分母下同阶，换为 \(n^r\) 分母时精度替换为 \(r!\varepsilon/\alpha\)，且相应缩小允许的误差上限。该转换只要求对完整实例的全部赋值一致，**没有**声称对全部诱导子问题同时保证近似。

### 无序测试的每条约束可以真正依赖全部参数

令未设约束的集合没有谓词。以下每个设置了谓词的集合都只有一张布尔表，而且翻转其中任一指定位置的标签都能在某对输入之间改变真值。这消除了 [scope.tex 33–35](scope.tex#L33) 中关于忽略参数的额外约定，适用于允许缺省约束的模型。

- \(r\ge4\) 时用测试构造，改成 \(a=\lfloor n/r\rfloor\) 个独立于隐藏列表的专用顶点，\(M=\lfloor(r-2)/2\rfloor\)，其余 \(m,h,\delta\) 照旧。将 \(N'=n-m-a\) 中的顶点分为 \(2M\) 个大小 \(L=\lfloor N'/(2M)\rfloor\) 的池和余数。列词一律从**非零**词中均匀抽取来固定公共列表。任一非零差被识别的概率 \(2^{h-1}/(2^h-1)\ge1/2\)，故长度 \(Ch\) 足够达到原来的 \(1/4\) 距离。
- 仅在恰有一行、一个专用顶点、且命中该行两侧请求池的无序集上设约束。要求集合内每个被请求池的列都通过 (3)。再要求其余所有位置（包括专用顶点、未请求列和余数顶点）的标签不全等于 2。植入时专用顶点统一取标签 1，原来通过的等式全部保留。
- 每个这样的谓词自身有满足输入。某个受检列改变 \(b[\ell]\) 即可破坏满足。对于行，取一命中列的非零词 \(w\)，选 \(v\cdot w=1\)，把该侧答案加 \(v\)，另一侧利用 \(y_{3-t}\ne0\) 调整使总和方程保持成立。改变后的行仍可解码，且违背所选列检验。对于每个其余位置，把其他未检位置取标签 2，只改变该位置能切换第二条要求。故全部参数都有影响。
- 分母按所有无序 \(r\)-集。恰有一行、一个专用顶点的比例为
  \[
    \frac{[r]_2ma[N']_{r-2}}{[n]_r}\gtrsim rm/n.
  \]
  因 \(m/n\le1/(8r)\)、\(a/n\le1/r\)、\(n\ge C_0 r^2\)，分子中 \([N']_{r-2}/n^{r-2}\) 有正绝对下界。给定这些位置，两池同命中概率至少 \(1-2\exp(-(r-2)L/N')\)，且 \((r-2)L/N'\ge0.99\)。在被请求池的命中列中均匀选一列，其边缘在该池均匀，故要求全部命中列通过至少有原先的拒绝概率。额外要求只会增加拒绝。专用顶点种类的分布对两种假设相同，式 (4) 和 \(nP/m\) 的阶不变。
- \(r=3\) 不用专用点，直接在一行和各一请求列的三元集测试，两侧使用非零词。\(r=2\) 只保留伴稿 §9 的行列对，其行等式和列指定位已经使两变量均有影响。若模型强制每个可能集合都出现且每个都真正依赖全部变量，此处未声称覆盖这个额外限制。

## 优先权与可比性

- [Bernasconi 等，定义 1.3、2.1 与定理 3.3](https://arxiv.org/pdf/2608.00203#page=7) 的有序幂分母与这里一致。定理 3.3 控制期望偏差，样本量为 \(O(r^{12}\varepsilon^{-6}\log^2(qr^2/\varepsilon))\)，另有总体下限。本文的期望绝对误差和任意 \(n\) 上界更强。[该文 §1.2](https://arxiv.org/pdf/2608.00203#page=5) 提到近线性 \(r\) 与 \(1/\varepsilon\) 同时成立的可能性。(18) 在固定小误差和固定标签、\(n\) 足够大时排除了这一点。[该文 §7](https://arxiv.org/pdf/2608.00203#page=28) 留下的 \(\mathrm{poly}(r\log q)/\varepsilon\) 测试器问题并未被本稿解决。
- [Bei 与 Wu，定理 3](https://arxiv.org/pdf/2611.03468v1#page=6) 以无序集合给表，误差为 \(\varepsilon n^r\)，独立保留顶点。[§8](https://arxiv.org/pdf/2611.03468v1#page=32) 的三参数问题得到肯定回答。精确无序幂分母转换须保留 \(r!\varepsilon\) 及必要性的小误差条件。若 \(r!\varepsilon\ge1\)，返回零已足够。对 \([0,1]\) 表，\(r!\varepsilon\ge\alpha/2\) 时，直接返回可行得分区间的中点 \(\alpha/(2r!)\) 也已足够，其中 \(\alpha=[n]_r/n^r\)。超过小误差条件后没有本文的匹配必要性。正文对 Bernoulli 的转化正确，失败预算 \(1/16+1/4<1/3\)，且好事件上 \(M\le4s\)。该转化控制的是随机样本量，非截断的 Bernoulli 策略不能直接称为严格最坏预算 \(s\)。
- [Blais 与 Seth，定理 1](https://arxiv.org/pdf/2403.18777#page=2) 的参数翻译为 \(\widetilde O(qr^3/\varepsilon)\)，[正式定义](https://arxiv.org/pdf/2403.18777#page=9) 以二项式归一化。建议明写完整上界，避免把 \(q\) 线性误读为对数。对比 [Gishboliner 与 Shapira，定义 2.3–2.4](https://arxiv.org/pdf/2508.16878#page=8) 的递增指标和幂尺度需另作换算，其 [问题 2.8](https://arxiv.org/pdf/2508.16878#page=10) 关心图着色，本文的任意谓词下界不直接回答它。
- [Barak 等，定理 4.1](https://arxiv.org/pdf/0911.5526v2#page=10) 与 [Aaronson 等，定理 45](https://arxiv.org/pdf/1401.6848v1#page=33) 的印刷公式在固定精度下给出单个标签对数。后者是第一方问题集抽样。请直接引 [伴稿 §8](../sampling/obstruction.tex) 的逐模型反例。例如 \(2h^2\) 个第一方问题、两侧各 \(2^h\) 个答案的构造给完整值 \(3/4\)，抽 \(s\) 个第一方问题后的期望为 \(1-(s-1)/(4(2h^2-1))\)，\(s=O(h)\) 时趋于一。应明确限定所比版本、期望口径和字母表增长条件，不外推到复杂性类结论。
- [Liu 的规定边缘分布宽度](https://arxiv.org/pdf/2508.18682#page=5) 和[带信息预算的双侧界](https://arxiv.org/pdf/2604.14061#page=3) 是相关分析先例。本文区别在于跨层可预测递增坐标权重、条件分布改变以及两种码并行细化。[Foster 与 Rakhlin 定理 1](https://arxiv.org/pdf/1911.06468#page=2) 对一般最大范数收缩含动作数平方根因子，不能直接给出本文的对数依赖。对公开 arXiv 正文和相关关键词的检索未发现已给出同一联合率的原始论文。检索覆盖有限，尤其别把未经查实的“最先”写进摘要。

## 独立有限复算

仅用合成、无随机种子的穷举或有理数递推，没有外部数据、训练或划分。根项目 Python 3.12.16。`verify.py` 送审时 SHA-256 为 `ae904f82075181962f933ab448f573023fdef3ecfaafc8b22269dd2a20013c18`。原脚本输出与 [verify.json](verify.json) 逐字相同。对当时的主稿连续两次 `pdflatex -halt-on-error -interaction=nonstopmode -output-directory=<临时目录> paper.tex`，第二次 20 页，无未定义引用或溢出版心警告。以下为额外独立检查，程序保存在本节末尾。

- 用异或随机游走展开平方似然。每步在 \(Mh\) 个块之一加一个均匀非零 \(h\) 位向量。记 \(u_k\) 为 \(k\) 步后返回零的概率。对隐藏列表求平均后，选中的 \(k\) 个符号项只有两侧都返回零才保留。因此 \(1+\chi^2=\sum_{k=0}^s\binom sk\frac{\binom mk}{\binom nk}\delta^{2k}u_k^2\)。先用状态计数计算 \(u_k\)，另用二项分布直接算 \(\mathbb E X^k\)，再将此式和超几何混合式 (4) 比较。\(n=113,m=53\)，七组 \((M,h)\)，四个信号强度（含零作边界检查），\(0\le s\le12\)，共 364 组精确相等。例如 \(M=h=2,\delta=1,s=4\) 时 \(1+\chi^2=970112146853/961298731008\)。
- 五元小例子用八行、四池各两列、每池词 \(0,1\)。每对请求池有两行。植入时总和位取两池编号的异或，对照时两行取相反总和位。穷举列标签，各行分别最优化，因为每个有效集合只有一行。省去行本身的五种位置后，有序 / 无序合取的最小违约数在植入时皆零，对照时为 \(1968/7872=1/4\) 和 \(100/328=25/82\)。这些分母只计有效约束，验证合取能放大违约比例。
- 六元加强例改成四池词全为 1，加三个专用点，即 \(a=\lfloor19/6\rfloor\)。984 条约束的最小违约数分别为 0 和 492。逐一翻转六个位置检查 26 类局部谓词，均依赖所有位置。另对 \(h=2,q=8\) 检查 5184 组合法行答案与两列方向。小例子验证代数和可实现性，不检验总体下限 \(C_0r^2\) 或阈值常数。

在项目根目录运行以下命令可复核。若当前主稿后来有改动，原脚本对比针对同版输出。

```bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=agents/before-learning/arity
uv run --frozen --no-sync python "$p/verify.py" | diff -u "$p/verify.json" -
awk '/^```python$/{active=1;next} /^```$/{active=0} active' "$p/referee-final.md" | uv run --frozen --no-sync python -
```

<details>
<summary>复算程序，Python 3.12 标准库</summary>

```python
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb

def returns(M, h, K):
    d, b = M*h, 2**h
    steps = [y << (h*i) for i in range(d) for y in range(1, b)]
    paths = Counter({0: 1})
    for k in range(K+1):
        u = F(paths[0], len(steps)**k)
        # Independent finite-binomial calculation of E[X^k].
        x = sum(F(comb(d, j)*(b-1)**(d-j), b**d) * F(b*j-d, d*(b-1))**k
                for j in range(d+1))
        assert u == x
        yield u
        nxt = Counter()
        for state, count in paths.items():
            for step in steps:
                nxt[state ^ step] += count
        paths = nxt

n, m, tests = 113, 53, 0
for M, h in ((1, 1), (2, 1), (7, 1), (1, 2), (2, 2), (3, 2), (1, 3)):
    u = list(returns(M, h, 12))
    for delta, s in product((F(0), F(1, 7), F(1, 2), F(1)), range(13)):
        terms = [delta**(2*k)*u[k]**2 for k in range(s+1)]
        a = sum(comb(s, k)*F(comb(m, k), comb(n, k))*terms[k] for k in range(s+1))
        b = sum(F(comb(m, t)*comb(n-m, s-t), comb(n, s)) *
                sum(comb(t, k)*terms[k] for k in range(t+1)) for t in range(s+1))
        assert a == b
        tests += 1
        if M == h == 2 and delta == 1 and s == 4:
            assert a == F(970112146853, 961298731008)
print("likelihood checks", tests)

def binary(k):
    return product((0, 1), repeat=k)

def rows(null):
    return [(g, h+2, t if null else g^h) for g, h, t in binary(3)]

def ordered_cost(x, templates):
    cost = [[0, 0] for _ in range(8)]
    bad = [[set(), set()] for _ in range(8)]
    for (row, s, i, j, S), multiplicity in templates.items():
        for a in (0, 1):
            if (a*(i%2), (a^s)*(j%2)) != (x[i], x[j]):
                cost[row][a] += multiplicity
                bad[row][a].add(S)
    return sum(map(min, cost)), sum(min(map(len, p)) for p in bad)

for null in (False, True):
    templates = Counter()
    for C in permutations(range(8), 4):
        for row, (g, h, s) in enumerate(rows(null)):
            i = next((v for v in C if v//2 == g), None)
            j = next((v for v in C if v//2 == h), None)
            if i is not None and j is not None:
                templates[row, s, i, j, tuple(sorted(C))] += 1
    assert sum(templates.values()) == 7872
    pairs = [ordered_cost(x, templates) for x in binary(8)]
    assert all(a <= 24*b for a, b in pairs)
    assert tuple(map(min, zip(*pairs))) == (1968*null, 100*null)
print("ordered and conjunction checks passed")

def accepts(L, pat, s):
    for bit, t in zip(L[1:5], pat):
        if t >= 0 and bit != (L[0] ^ (t*s)):
            return False
    return not (L[5] and all(c for c, t in zip(L[1:5], pat) if t < 0))

def anchor_cost(x, templates):
    cost = [[0, 0] for _ in range(8)]
    for row, s, C, pat in templates:
        required = {x[v] ^ (t*s) for v, t in zip(C, pat) if t >= 0}
        extra = sum(x[8:]) if all(x[v] for v, t in zip(C, pat) if t < 0) else 0
        for a in (0, 1):
            cost[row][a] += extra if required == {a} else 3
    return sum(map(min, cost))

patterns = set()
for null in (False, True):
    templates = []
    for row, (g, h, s) in enumerate(rows(null)):
        for C in combinations(range(8), 4):
            pat = tuple(0 if v//2 == g else 1 if v//2 == h else -1 for v in C)
            if 0 in pat and 1 in pat:
                templates.append((row, s, C, pat))
                patterns.add((pat, s))
    assert 3*len(templates) == 984
    assert min(anchor_cost(x, templates) for x in binary(11)) == 492*null
for pat, s in patterns:
    for i in range(6):
        assert any(accepts(L, pat, s) and
                   not accepts(L[:i]+(1-L[i],)+L[i+1:], pat, s) for L in binary(6))
print("essential predicates", len(patterns))

def dot(a, b):
    return (a & b).bit_count() % 2

count = 0
for y, z, w, v in product(range(1, 4), repeat=4):
    for s, i, j in binary(3):
        pairs = [(a, b) for a, b in product(range(4), repeat=2)
                 if dot(a, y) ^ dot(b, z) == s]
        assert len(pairs) == 8
        def good(p, x, t):
            return dot(p[0], w) == (x >> i & 1) and dot(p[1], v) == (t >> j & 1)
        for p in pairs:
            c, d = dot(p[0], w) << i, dot(p[1], v) << j
            assert good(p, c, d) and not good(p, c ^ (1 << i), d)
            assert not good(p, c, d ^ (1 << j))
            assert any(not good(q, c, d) for q in pairs)
            count += 1
print("h=2 checks", count)
```

</details>
