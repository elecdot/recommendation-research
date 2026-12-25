# 本轮研究的证据、版本与核验

2026-12-25 · [研究总报告](README.md) · [六页读本](brief.pdf) · [统一核验脚本](verify.py)

## 可以从头重做哪些事

从仓库根目录使用[共享研究环境](../../README.md#research-environment)。核查版本为 `ce8a0dc` 加本页同一提交中的总报告、读本和核验程序。CPython 3.12.16，NumPy 2.5.5，SciPy 1.18.1，根项目 `uv.lock` 的 SHA-256 前缀为 `fbc425c3b208`。下列命令假定已在本地准备好锁定环境。脚本不下载或打开个人档案。

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache
taskset -c 0,1 uv run --locked --offline python -B -W error agents/before-learning/verify.py all
~~~

- `synthetic` 单独执行 26 条合成检验命令。本地全部通过。含有预期文件的检查，严格比较 JSON 或绘图指令的全部字节，其他程序用断言检查。种子与非精确计算的容差由各目录说明。程序逐个运行，子进程关闭 Python 字节码写入并把常见线性代数库线程数设为一。任务亲和性仅为限制本机资源，允许按实际 CPU 编号调整。
- `papers` 从独立的临时目录构建 16 份英文稿和 6 页中文读本，检查编译日志并用 `pdftotext` 比较新旧正文。本地 17 份均通过。需 `latexmk`、pdfLaTeX、XeLaTeX、TeX Live 所需宏包、Noto Serif / Sans / Sans Mono CJK SC、TeX Gyre Pagella 与 Heros，以及 Poppler（本机 24.02.0）。构建名与论文名分开，以便在一篇论文中收入另一份同名 PDF。每份 PDF 也是独立的阅读入口。PDF 内部时间或标识不作为重现条件。还用 `pdftoppm` 按长边 3,200 像素读回中文报告前两页，按描边位置定位每一格，检查四张人工表共 21,576 格与构造一致。第一页允许对两个世界同时重排用户，第二页逐名对齐。
- `all` 连续执行两者。当前版本另外用 Ruff 0.16.1 检查本目录及直接子目录下的 49 份 Python 文件，检查和格式均通过。审阅原文含验证时固定的可执行代码块，按各自的版本保存。主程序不从 Markdown 自动执行代码。
- 各研究的 `referee` 文件记录分开进行的反例搜索、证明复核或第二套实现，有些还记下后续改进和被否定的猜想。最终结论、条件和对审阅的回应以各研究的入口和成稿为准。独立审阅指受同一委托的其他研究代理分别推导或检查，并不保证错误独立，更不等于外部同行评议。

## 建议的复核次序

| 想挑战的结论 | 先查哪一步 | 主要版本 |
|---|---|---|
| 两个投影的对数下界 | [截断谱和对角两端的矩阵块](intersections/inequality.tex)、[二元化与共同解](intersections/lift.tex)、[整稿审阅](intersections/referee-final.md) | `5311ca5` |
| 第四阶转折 | [有界反向作用](orders/backward.tex)、[加权预解式](orders/resolvent.tex)、[逐层构造](orders/layers.tex)、[同时保持三种性质](orders/simple.tex)、[独立复核](orders/referee-combined.md) | `103dbf4` |
| 同分组不同价值，或同价值不同分组 | [102 人例](orders/exhibit.py)、[32 人例](orders/decision.py)、[损失上界](orders/precision-upper.tex)、[真正选错的下界](orders/decision.tex)、[整稿重建](orders/referee-final-precision.md) | `785d9cd` |
| 损失读数和梯度有不同代价 | [精确遗漏项](loss/omission.tex)、[删一格的逆运算](loss/masks.tex)、[异质人群下界](loss/floor.tex)、[按目标回答分开汇总](loss/separate.tex)、[整稿审阅](loss/referee-final.md) | `32633bc` |
| 随机查询改变指数 | [单次返回内容](loss/queries.tex)、[最小值递推](loss/q-upper.tex)、[隐藏两个名字](loss/q-lower.tex)、[区分不同目标与总调用](loss/referee-final-queries.md) | `32633bc` |
| 评分分布相同的策略仍能作不同选择 | [首次可能变化](matched/onset.tex)、[可达域](matched/marginal.tex)、[学习所需的人数](matched/spectrum.tex)、[终审](matched/referee-final.md) | `2c89525`、`a82f5e0`、`4d58253`、`147127f` |
| 学会一个结果与估计最大盲点需要不同深度 | [31 件的精确例子](radius/finite.tex)、[分布反演](radius/inversion.tex)、[研究入口](radius/README.md) | `a88fcf1` |
| 一次与多次随机标记 | [单表和换表](tags/position.tex)、[重复抽取与回放成本](tags/channel.tex)、[两个六件例](tags/verify.py)、[终审](tags/referee-second-paper.md) | `f0db4c2` |
| 重复测量何时达到识别极限 | [两个结果方向](surrogates/README.md)、[精确饱和](surrogates/saturation.tex)、[可复算的界](surrogates/limits.py) | `4a31c5c`、`41d31f3` |
| 共享预算与轮次 | [总体检验](pooled/README.md)、[批次及提前停止的勘误](pooled/response.md)、[有关先例](pooled/prior.md)、[附带推论的限制](pooled/pauli-result.md) | `be5b791`、`189a922`、`29a3dd1` |
| 最大割与分组的逐格读取次数 | [后验论证](queries/posterior.tex)、[停止和信息累积](queries/transcript.tex)、[矩形表应用](queries/split.tex) | `b41bfaa`，交叉引用勘误 `74a2df9` |
| 挑选最高分带来的偏差 | [非均匀保留定理](retention/statement.tex)、[独立核查](retention/referee.md) | `f7124ed` |
| 标签数与组合大小的联合影响 | [固定元数与聚类](sampling/README.md)、[反例](sampling/obstruction.tex)、[可变元数](arity/README.md)、[相容性检验的单独范围](arity/test-result.md) | `14d7a7a`、`6e66108`、`c4f5082` |
| 图着色检验的第二个对数 | [两批抽样引理](coloring/upper.tex)、[相同局部记录](coloring/lists.tex)、[两种图之一](coloring/layer.tex)、[另一种图](coloring/cliques.tex)、[终审](coloring/referee-final.md) | `c4f5082` |

[应用角度审阅](referee-impact.md)、[三项早期理论的交叉审阅](referee-program.md)、[第四阶结果形成后的复核](orders/referee-impact.md)、[训练目标研究后的复核](loss/referee-final-queries.md)按不同时间和读者评判重要性。早期审阅描述的是当时已有的材料。重点查过的反例包括图着色两种世界的可着色性与删边代价、按实际答复自适应选择下一格的概率依赖、两侧具名计数能否在二元化后仍逐个相等，以及交付分组是否比估值需要不同的信息。

## 需要原档案的检查

这些步骤只适用于已有相应资料使用权限和本地存档的环境。保留的统计结果是用于核验的汇总，没有提交个人行或原始压缩包。

1. [开题三项检查](pilots.md)在 `d77e2bf` 已完成。终核将 SUSHI、ZOZO 和 KuaiRand 三个脚本按原版本和当前版本分别执行，输出逐字节一致。ZOZO 的 10.349011 对应使用全组第一展位中至少早十秒的最近一次物品作历史、仍套用原来的逐件概率。
2. [双向档案的输入说明与分组](application/README.md)见 `f987052`。[方案 `79eaf1c`](application/protocol.md)先固定两项比较，随后打开留出组，[结果 `87c6564`](application/results.md)。[独立读取与重算](application/referee.md)、[直接对手和后续区间](application/response.md)见 `4f1d69e`，[加一个参考特征](application/tag.md)见 `8aaa507`。后两项和分批隔离等均为追加检查。脚本整理后执行 12 项单元检验，重新计算开发组、留出组、敏感性和追加特征，四份 JSON 均与归档逐字节一致。后续结果联合区间按原指令重算，两种口径均跨零。
3. [SUSHI 开发人群](intersections/survey-design.md)的二阶投影检验在 `a654dde` 先记录方案。原档案为 2016 年发布版，核验 SHA-256，按固定种子 461903 取 2,000 人。物品与用户的全部二阶计数在九种阈值下均有唯一性证书。只给物品计数时，[各端点](intersections/README.md)以及[三阶、四阶延伸](orders/README.md)的原表和替代人群约束均逐项检查。[后续方案 `e33c509`](orders/survey-design.md)在二阶结果后、高阶计算前形成。重新执行[高阶定价与补测程序](orders/referee-survey.md)和[另一套整数价格检查](orders/referee-game.md)，确认所有声明的端点、遗憾和最优抽签条件。两组复算共用同一开发人群与部分软件，不能据此估计样本外的比例。

**资料处理记录。** 留出方案冻结、开始分析后，一位复核代理曾尝试预览哥大 CSV 表头。该文件用单个回车分行，按换行预览使部分原始行进入当次私有工具记录。[事件说明](application/tag.md#复核与使用界限)保留了当时的范围。未把个人行或个人级结果提交到 Git，未向外部发送档案。此类输入的核对使用解析后的逻辑记录和汇总。

## 复现边界

代码整理 `ce8a0dc` 调整了导入、格式、相邻时刻遍历及小型校验中的等价写法，没有改变样本、评分方法和目标。原始冻结提交仍可按哈希取回。高阶问卷使用的同一组实现与固定价格搜索可能因数值软件版本而得到不同候选。最终证书由整数或有理式核对，求解器未找到候选不等价于证明不可能。

正文中称“相同”时，先看比较的对象是所有实验的概率律、单一已知表的概率律、某一条统计量，还是档案中的固定数字。证明依赖所写明的观察权限。有限穷举、数值核查和跨稿审阅都不替代一般证明。
