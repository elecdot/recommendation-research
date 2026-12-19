# EASE 负权重的分辨率实验

[研究交接](../../agents/ease-market-granularity/README.md) · [报告](../../agents/ease-market-granularity/report.pdf) · [模型与开销交互表](../../agents/ease-market-granularity/explorer.html) · [本轮复现做到哪里](replication.md)

本目录保存原始协议、评分程序、估计量和汇总结果。下文的命令从仓库根目录运行。用项目的 Python 3.12 虚拟环境、NumPy、SciPy，另需支持 C++17 和 OpenMP 的编译器。参考机为 i9-13900H、Linux/WSL2、15 GiB 可见内存。[锁定依赖](../../uv.lock) · [实测软件与机器](results/timing/machine.json)

四个平台的 538 个部署模型包已于 2026-12-19 归档至 P 盘。直接加载原模型时，请先按[归档索引与恢复说明](../../artifacts/README.md#ease-model-packages-on-the-p-drive)还原对应的 `packed/` 目录。报告、离线交互表和下列汇总核验均不需要还原模型包。原档、用户划分、未使用的验证用户、逐人结果和其他拟合数组仍在原位置。

## 不下载数据即可复算

```bash
study=experiments/ease-market-granularity
uv run --locked python "$study/verify_evidence.py"
uv run --locked python "$study/verify_spatial.py"
uv run --locked python "$study/reproduce.py" run check
uv run --locked python "$study/reproduce.py" list
```

第一条读取仓库内的 CSV、JSON 和选参归档，核对源文件哈希、1,004 份开发记录、分组误差等式、模拟重现次数、保护性区间、六块交互和稀疏验证。它不从原始签到重新生成榜单。第二条复核已开队列上的地理与计数补充比较、开发选择、目标分解和实测字节。第三条在小例上检验施加边际约束、两端组均值、存储格式、负表非负回归、并列评分、交叉排序和反例。第四条列出完整流程，第一列是阶段名，第二列为进程的默认线程数。有差别时另注 BLAS 或 OpenMP 线程数。真实 Yelp 筛选使用单线程 BLAS 和四线程 OpenMP。零表示仅在复现副本里封存选择。

## 入口索引

| 问题 | 预先规定或知识边界 | 实现与结果 |
|---|---|---|
| 度数参照会不会忽略市场 | [主协议](protocol.md)、[最近先例](related-work.md) | [逐图拟合](results/worlds/training.csv)、[筛选封存](results/worlds/screen-lock.json)、[加密选择](results/worlds/local-lock.json)、[24 份模拟和四格替换](matched-report.md) |
| 已知正边后还有多少差距 | [二期设计](resolution-design.md) | [重新采样](resolution_fits.py)、[48 份新模拟](resolution-report.md)、[频率](results/resolution/frequencies.csv) |
| 负表能否从摘要推知 | [有限正则推导和原始文献](finite-prior.md) | [反例](counterexamples.py)、[界限与重建](finite-results.md)、[求解器](nonnegative.cpp) |
| 去掉来源配对后的质量和成本 | [方案](model-plan.md)、[八项比较](confirmation.md)、[两端重建](block-prior.md) | [12,000 人确认](results/assessment/fsq-test/conditional.csv)、[时间顺序](results/assessment/fsq-chronology/conditional.csv)、[Brightkite](results/assessment/bright-test/conditional.csv) |
| 能否用更简单的整个模型 | [先例](propagation-prior.md)、[传播问题](propagation-design.md)、[补充比较](additional-selection.md)、[部署裁决](operating-assessment.md) | [独立后缀](results/assessment/fsq-suffix/propagation.csv)、[数组](results/fsq/models.csv)、[延时](results/timing/fsq.csv)、[构建](results/timing/build.csv) |
| 总分改善来自哪个位置 | [打开原结果后增加的诊断](utility-design.md) | [位置与组内成员](results/assessment/fsq-test/crossed-order.csv)、[匹配排序](results/assessment/fsq-test/within-auc.csv)、[正边补分](results/assessment/fsq-test/reward.csv) |
| 输入长度和训练结构能否改变结论 | [新队列与预先约定](fragment/design.md)、[标签检验](fragment/label-checks.md) | [16 项变化](fragment/results/test-primary.csv)、[逐块变化](fragment/results/test-block-variation.csv)、[分组来源](fragment/results/labels.csv) |
| 只凭地区统计能否取代配对 | [闭式期望](group-prior.md)、[稀疏挑战](transfer/design.md)、[对手](transfer/selection.md)、[剪枝裁决](transfer/pruning-plan.md) | [Gowalla 新用户](transfer/results/results.csv)、[同为暖候选](transfer/results/warm-pairs.csv)、[留边比例](transfer/results/pruning.csv)、[耗时](transfer/results/cpu.csv) |
| 距离已知后，保留负边索引和幅度各有什么价值 | [事后设计与独立审阅追加项](transfer/spatial-extension.md) | [证据与结论](transfer/spatial-results.md)、[单项](results/assessment/fsq-test/spatial-additions.csv)、[互补性](results/assessment/fsq-test/spatial-count.csv)、[实现](transfer/spatial_cost.cpp) |

### 阅读原始输出

- `results/{yelp,fsq,bright}/selection.csv` 给出负分支斜率、正负候选、零斜率参照、边界与扩搜。每个候选先在 screen 入围，再在 validation 上评分，最后只在入围者中按两批用户加权平均选定。`propagation.csv` 给出不同传播深度和校正项。逐点搜索以 `development.jsonl.gz` 保存，每行是相对路径、SHA-256 和 JSON 对象的三元组。`selection_audit.py --unpack` 可以恢复忽略目录中的日志，并验证字节。
- `results/assessment/<数据集>-<角色>/` 的 `scores.csv` 列出各模型的 NDCG，部署版本还列出召回率。`paired.csv` 的差值方向为 lhs 减 rhs。`conditional.csv` 和 `propagation.csv` 记录各自的预定比较。`lo`、`hi` 是一般双侧 95% 配对 t 区间，带数字后缀表示相应的 Bonferroni 族大小。空值表示该列不适用。自助区间为 5,000 次配对用户重抽样，未作族校正。各队列不合并。未被指定为主检验的表用于迁移或解释。
- `ref_full` 指原代数顺序的 F，`full` 是实际打包 F，均只包含全局裁剪保留的系数。`own_tuned` 在六个正则强度和自身系数下选定，`unpruned_tuned` 使用真正未裁剪的表。`alt:visits-64:nonzero_mean` 为 G，分母包括非正位置上的隐式零。`group:visits-64:reuse` 为另调斜率的 C，`locked_correction` 则使用 G 的斜率。`support.csv` 中算子名 M 对应 F 的评分，S、C、G 都固定为 F 的斜率，`M_plus` 为 H。Yelp 的历史 1.75 与后续独立挑出的斜率 1.5 不能混用。
- `graph_walk` 为直接图 W，`walk_centered_best` 是动态选入口，`walk_static_centered` 逐行预取。`incidence_` 开头的版本保留训练二部图。`joint_direct_with_M` 的传播、校正、负幅度共同优化。`extended-pairs.csv` 和 `walk-retention.csv` 是看过结果后追加的实际实现比较，后者用开发所得的同一套参数替换幅度表。缩小到 1/8 指已保留负边数，分母没有加入正边。
- 所有逐人事件、地理坐标、原日志、模型数组和时间样本只进入 `artifacts/ease-market-granularity/`。仓库分发汇总量和哈希。当地理轨迹或二部图服务包包含可还原的访问记录时，共享需另行检查使用授权和隐私边界。

## 从原档准备输入

1. 按[历史数据说明](../../agents/ease-negative-weight-ranking/reproduction.md)取得 AbsEASE 的 Yelp CSV、LightGCN 的 Yelp 划分和物品映射，以及 KGAT 三个文件。沿用旧拆分及目录顺序。Yelp 只是开发集。下面的命令仅读取已发布的划分，不评估此前的正式测试榜单。
2. 按[两份外部签到来源](sources.md)提供 Foursquare 和 Brightkite 原档。第三份原档使用 [Stanford SNAP 的 Gowalla](https://snap.stanford.edu/data/loc-gowalla.html) 签到。工作区 `third_party/LightGCN-PyTorch/data/gowalla/` 需要提交 `947ca2b3b1d2d3545b114145710cb06c4e57b3d2` 的 train、test、user_list 和 item_list 文本。程序同时核对文件哈希和全部旧配对，旧用户在词表之前就已删除。[校验清单](transfer/results/origin.json)
3. 使用项目环境，启动全新复现前确保输入均在本地。不要将不同运行的选参 JSON 和数组混装。首次读档应使用英文月份与星期缩写的 locale。

```bash
export LC_ALL=C.UTF-8
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
study=experiments/ease-market-granularity
uv run --locked python agents/ease-negative-weight-ranking/author_data.py yelp
uv run --locked python "$study/restore_yelp.py"
uv run --locked python experiments/ease-activity-null/nulls.py
uv run --locked python experiments/ease-activity-null/chain_stability.py --extend 128
uv run --locked python experiments/ease-activity-null/chain_stability.py --extend 128 --eight
mkdir -p artifacts/ease-market-granularity/sources
curl --fail --location --retry 3 --output artifacts/ease-market-granularity/sources/loc-gowalla_totalCheckins.txt.gz \
  https://snap.stanford.edu/data/loc-gowalla_totalCheckins.txt.gz
```

上述 Yelp 准备工作仅在旧产物缺失时需要。`restore_yelp.py --compare` 会在临时目录重新拟合版本 256，逐系数、索引和整个 NPZ 文件复核。旧度数表用 121001–121004 四个起始种子，D₂ 的四条链为 61103、61104、61123、61124。市场零模型用独立的新种子空间。

## 全流程复现

以下为完整流程的运行说明。本轮第二遍计算在 `sparse-test` 结束，未再运行 `spatial`、`spatial-pricing` 和最终整表导出。原始地理补充实验已完成，结论仍按事后分析处理。

```bash
study=experiments/ease-market-granularity
uv run --locked python "$study/reproduce.py" init /tmp/ease-local-replication
cd /tmp/ease-local-replication
uv run --locked python experiments/ease-market-granularity/reproduce.py run
```

`init` 使用本地已提交版本创建一个新副本，路径必须不存在。它链接上述前置资料，在副本内将已发表的汇总移出计算路径，避免缓存跳过拟合。计算量以多次大矩阵求逆和全目录排序为主。运行器按阶段执行，局部并行。只在这个副本内为三个独立决策点记录本地提交。任何外部发布都不属于此流程。复现时的耗时、临时文件哈希及新锁哈希会受机器和运行方式影响。数值临界的个别名次也可能受并行乘法影响。对照时先查输入、次数、实际支持、赢家和逐项均值。

可在副本内分次传入 `run check cohorts markets resolution` 等阶段。顺序和线程参数由 `reproduce.py list` 输出。三个正式选择记录分别是 [首批评估](results/fsq/pre-assessment.json)、[切段与长度](fragment/results/lock.json) 及 [Gowalla](transfer/results/lock.json)。原始计算的关键版本为 `e6dd505`、`8540602`、`5762ac7`、`885eac4`、`b1a1ddd`、`6c9b5e1`、`85b5fcc`、`1ed480f`。全流程不把重复运行记为新验证。

如某个进程中断，先检查完整输出及哈希，再续跑对应步骤。可用 `reproduce.py list markets` 看末尾的一基步骤号，`reproduce.py run markets --steps 8 15` 只在前七步已经完成的副本内执行后八步。正式评估的准备、封存与检验依赖始终不变。新增的 `spatial` 与 `spatial-pricing` 两步在稀疏验证之后执行，分别处理事后地理解释和单线程计时。

### 单独核对数值可复现性

`fresh_check.py` 在临时本地副本重建四份数据划分与两套真实 Yelp 筛选，最后把对照结果留在 [replay-check.json](replay-check.json)。不会把历史评估的用户重新列入独立验证。原 Yelp 的 4,338 个候选在 BLAS 单线程时全部逐项复现。双线程重算会让两套参照中分别 24 个、10 个分数轻微移动，最大为 $3.29\times10^{-7}$，最终选择不变。[第一套](results/numerical-screen-pilot-2.json) · [第二套](results/numerical-screen-margins-2.json)

最早三份模拟的筛选同样需要单线程 BLAS。按两线程重建时，六张表共 26,028 个候选中有 [98 个分数](results/posthoc/replay-early-screens.csv)发生变动，最大为 0.00000949。两套选择和扩搜判据均未改变。用 `OPENBLAS_NUM_THREADS=1` 运行 [check_screen_subset.py](check_screen_subset.py)，传入保留双线程结果的副本根目录，可以逐项重算差异并核实两边的原始哈希。已复核的 98 个候选全部精确恢复。现行运行器将第 1–3 份模拟单独调度。随后在这些已拟合图上，使用 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 uv run --locked python "$study/check_screen_subset.py" --all` 从头重算六张表的全部 26,028 项。结果与原数组分别逐字节相同。[完整对照](results/posthoc/replay-full-screens.csv)

同城排序与标签置换的六张说明性表也应按单线程重建。三线程下，49 行标签置换记录中有 1 行的市场间和市场内贡献各变动 0.00000256，方向相反。等度数置换后选择斜率的增益最大变动为 0.000000028。在原拟合上运行 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked python "$study/check_geography.py"`，六张完整 CSV 与原件逐字节一致。[核对结果](results/posthoc/replay-geography-1-1.csv) · [置换分析](results/development/market-placebos.csv)

另一次检查中，Yelp 的市场参照位置校正采用三线程可以精确重算 `conditioned.json`。双线程下两套入选斜率及其分数不变，120 个网格分数字段中 4 个有变化，最大的变化为 0.00000222。运行器对 Yelp 与另外两个平台分开调度 `external_masks.py tune`。

[check_geography.py](check_geography.py) 还提供三种可复算的检查。设置 BLAS 和 OpenMP 均为 3，传入 `--recheck conditioned` 会检查[上述 Yelp 归档](results/posthoc/replay-conditioned-3.csv)。同样设置两者均为 2，传入 `--recheck utility` 会检查[随机 Foursquare 用户的五张表及逐人归档](results/posthoc/replay-utility-2.csv)。这一步使用三线程时 48 个匹配 AUC 差值中有 6 个不同，最大变化小于 $2.81\times10^{-9}$。设置两者为 1 并传入 `--recheck chronology` 可核对[时间组的五张表和逐人归档](results/posthoc/replay-chronology-1.csv)。[三线程](results/posthoc/replay-chronology-3.csv)时，匹配 AUC 与相应逐人归档有差异。两组的 NDCG 和按物品召回均不受此项差异影响。

还要固定用来得到谱向量的 BLAS 线程数。第一次空缓存复算中，双线程改变了 Brightkite 上 14 份分组或低秩部署文件，其中 3 个版本的验证成绩有变化，最大为 0.00026834。在 Foursquare 上双线程同样改变 14 个辅助文件，3 个验证值不同，最大差为 0.000001235。两批差异均在建立新测试结果前发现。单线程下三个数据集的访问簇、负表簇、抽查的低秩包及 SVD 均逐项恢复。运行器在开发拟合期固定了这一设置。按此设置重建后，两个平台的 161 和 165 份打包模型分别与原件完全相同。[谱分解复查](replay_spectral.py)与[全网格复查](repeat_calibration.py)只用于诊断已按旧线程配置运行的私有副本。重测时 `spectral_check.py bright fsq yelp` 输出在 `results/posthoc/*-spectral-*.csv`。簇编号不一致的数量不等于不同组成员关系的数量。

### 报告和本地交互表

在根目录用 `uv run --locked python agents/ease-market-granularity/make_report.py` 与 `uv run --locked python agents/ease-market-granularity/explorer.py` 重建。前者另需 XeLaTeX、Noto CJK SC、TeX Gyre 字体和 Poppler。后者仅需 Python 标准库。交互表内嵌六组队列共 233 个有实测开销的比较点，标出事后地理对照，无外部脚本。可用 Node 执行 `agents/ease-market-granularity/check_explorer.mjs`，以本地 Chromium 可执行文件的路径为首个参数。该检查通过匿名管道驱动浏览器，屏蔽外部请求，覆盖 108 组指标、队列与横轴选项。

### 已知数值差异与勘误

- 首次后缀评分在计算 `matched:rows-int8` 的榜单重合率时，原名单没有全精度的对照榜单。修复 `29700f5` 用 [suffix_packed.py](suffix_packed.py) 补读它的前百，仅用于对照。原 67 个版本从头重跑，先前 11 个样本文件的名次全部匹配，未增加参评模型。[运行记录](results/assessment/fsq-suffix/manifest.json)
- Gowalla 原档比发布页多两条完整数据。22 个入选地点在词表观察者之间存在不同坐标，使用该队列最早记录。验证时发现余弦反解距离对几乎重合的坐标不稳定，换为弦长公式后重新做同一搜索，入选参数与效用不变。保留 `*-cosine.json` 作为修正前的凭证。实际静态传播因累加顺序有 9 位用户的 NDCG 不同，前百成员完全一致。[逐行与数值核对](transfer/results/static-audit.json)
- 主实验的内存是实际数组占用，不以保留比例代替总字节。独立进程 RSS 含解释器和读档峰值。CPU 单用户计时包含全目录前百，不含传输、原始 ID 字典和训练。构建开销表从已在内存中的训练矩阵开始，不含参数搜索。保留原始训练邻接的实现会暴露训练关系，只适用于允许这一数据边界的情形。
