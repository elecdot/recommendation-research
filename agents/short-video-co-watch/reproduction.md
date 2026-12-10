# 数据、版本与复现

从仓库根目录运行。数值研究使用根 uv 项目和锁文件。实测 CPython 3.12.16、NumPy 2.5.5、SciPy 1.18.1，在本地 CPU 上每个数值进程使用两个 BLAS 线程。无需 GPU 或历史 LightGCN 环境。主表以匿名汇总量入库，下载包、中间矩阵和逐机会分数保存在 Git 忽略的 `artifacts/short-video-co-watch`。设置 `COWATCH_ARTIFACTS` 可以改变这个路径。生成的表与冻结系数写在研究目录下，干净检出适合逐文件复核。[执行脚本](reproduce.sh)

```sh
uv sync --locked
bash agents/short-video-co-watch/reproduce.sh all
```

脚本从作者的固定 Zenodo 版本下载，已有归档复用前也会校验。若只需运行 KuaiRand，依次用 `prepare`、`develop`、`test`、`followup`。只需运行 KuaiRec 时用 `dense`。在数值表就绪后，`paper` 会用 Pandoc、XeLaTeX、PGFPlots、pdftocairo 和 Noto CJK 字体生成图与 PDF。

| 原始来源 | SHA-256 | 使用范围 |
| --- | --- | --- |
| [KuaiRand-Pure，10439422](https://zenodo.org/records/10439422) | `c814bf6f3624c0cfae83c57de3df26b2ed206e5c57bab4c4dcbfabbabe20cbf0` | 早期常规日志，后期常规与随机日志，基础视频信息 |
| [KuaiRec 2.0，18164998](https://zenodo.org/records/18164998) | `c23f211cf109c7a060a25a4afe9e8c681b1ccbbc816cca921d87ad37dd11c70c` | `small_matrix.csv`、视频类别、日期与作者字段 |

KuaiRand 解压后四个文件依次为 4 月 8–21 日常规、4 月 22 日–5 月 8 日常规、同一后期的随机、基础视频信息。它们的 SHA-256 如下。

```text
5bb6eb0b3d9f47e5436cb5dc82ee1899b845ebf9750a5560b801e929e18bd41c  log_standard_4_08_to_4_21_pure.csv
429e3b948828942e572f2c3a5be5a25799ffe75591d22d18cf417b9b534d31fd  log_standard_4_22_to_5_08_pure.csv
60b80994da969cd53da4d50c37ba3dafd6fb185df804c92c8410df34845a9d2c  log_random_4_22_to_5_08_pure.csv
a6f7ee02684c5777422306cdc416e170302288aa89aca9dfea995edbd625bcc2  video_features_basic_pure.csv
```

## 结果怎么读

- KuaiRand 的 `test-effects.csv` 区分逐人等权的 `gain_per_1000` 和逐展示的 `exposure_gain_per_1000`。`lo/hi` 是按观众的 t 区间，`bounded_lo/bounded_hi` 是有界均值反演。RR 的这两种范围都同时覆盖 63 个预定比较。`log_loss_gain` 为基础预测的对数损失减去新模型的损失，单位 nats。`test-scope.json` 同时列出各类行动机会占比及允许范围内的理想改选上界。[主要效应](results/test-effects.csv) · [机会和上界](results/test-scope.json)
- `test-shared-targets.csv` 固定相同的两次随机候选，改变可用历史锚点来源。`test-allocation.csv` 对到达的单次展示估计近时段两人两视频的分配差异。分歧筛选、时间配对及统计条件详见协议。[共享候选](results/test-shared-targets.csv) · [近时段分配](results/test-allocation.csv) · [登记协议](protocol.md)
- KuaiRec 的 CSV 使用比例。乘以 1,000 得到本报告的每千次收益，乘以 100 得到面板证据页的百分点。主面板的 7,888 个三元组重复使用固定的观众与候选。按观众求区间时以人为单位，交叉重抽同时保留候选对内部的 A。新画像预算检验另行轮换角色。[近稠密面板](dense-panel.md)

## 预先固定的工作与后续分析

| 本地提交 | 与揭晓结果的先后关系 |
| --- | --- |
| `937ac31` | 研究提案和先例对照，计数未使用随机目标反应 |
| `4ee0ebb`、`6d48741` | KuaiRec 初始协议，模型、开发选择与评价实现冻结 |
| `29b3620`、`5302b04` | KuaiRand 规则、拟合系数与直接按排序选择的强度先冻结，再记录两个后期观众组的结果 |
| `12c734c` | 记录面板结果，及事后提出的候选对交叉重抽、候选收益筛选 |
| `b82f6dd` | 根据主要结果另登记画像身份检验，冻结后才评价新目标观众的 5 月反应 |
| `e1d7c74`、`1d2604a`、`8e1566a` | 登记稀疏个人画像与充足历史共同观众同时成立时的检验，冻结实现和开发选择，再记录轮换结果与误差分解 |
| `81e4f9d`、`80d08aa`、`e30f50d` | 独立评审之后，登记用户类型相反的解释，冻结分类型读法、两种候选范围与正对照，再记录实际结果 |

在一次独立临时目录回放中，输入仅有 KuaiRand 原始压缩包和 `b82f6dd` 的已提交实现。重建两组关系、拟合系数、登记强度、两轮评价、近时段分配和画像身份检验，**19 个产物逐字节相同**。命令还核对列联表的人工例子、可交换分配的期望和候选标签屏蔽。KuaiRec 主实验、画像轮换与分类型补证也分别从独立缓存复现了七、四、五张表。另以 `followup` 再生成共享候选的关系覆盖、500 次模拟、不同来源校准及评审核查。[KuaiRand 每文件指纹](results/replay-kuairand.json) · [回放实现](verify_replay.py) · [KuaiRec 的独立缓存复核](dense-panel.md#复现)

```sh
uv run --locked python agents/short-video-co-watch/verify_replay.py --revision b82f6dd --record /tmp/kuairand-replay.json
```

**全流程复核。** 在新的临时目录中，仅放入 `c5d0eae` 的已提交源码、根环境锁文件和两份原始压缩包。统一入口 `reproduce.sh all` 从空结果目录完成两套数据的数值研究，随后从新表绘图。36 张 CSV、4 份汇总 JSON、3 份冻结系数或决策 JSON 和 1 幅 PNG 共 **44 个产物**，全部与该提交和当前工作区中的对应文件逐字节相同。清单含完整版本号、发行包及各文件 SHA-256。PDF 另用独立目录重新排版并核对版面文本。[全流程核验清单](results/replay-full.json)

```sh
uv run --locked python agents/short-video-co-watch/verify_replay.py --full --revision c5d0eae --record /tmp/short-video-full-replay.json
```
