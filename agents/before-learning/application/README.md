# 一样多的单方喜欢，能找到一样多的相互喜欢吗？

2026-12-25 · [研究问题](../README.md) · [留出检验方案](protocol.md) · [开发组结果](development.json) · [留出检验结果](results.md) · [审阅与回答](response.md)

**留出检验已完成。** 按来源等权，一对规则在单方回答的四种可能序列上逐人同分布，查到至少一次双方同意的概率却相差 7.76 个百分点。匹配一个指定的随机基准时可实现的增益为 1.08 个百分点。另有不匹配这个基准的直接方法表现更好。见[主要结果及限制](results.md)。[在评分时多用一个特征](tag.md)就能看出两项总体差异的方向，仍会在个人层面判反。下文保留读入前的背景。

## 问题

[Mixmosa 经营者](https://dkras.substack.com/p/dating-experiments)报告自己追踪每场至少遇到一次双方都有意愿的参加者比例，后来也训练了预测双方意愿的模型。这给[两步设计](../design.md)一个可以解释的结果。每人查两位曾经见过的对象，**至少有一次双方都愿意见第二面吗？** 这既是参加者层面的结果，也不必假定第二个位置特别有价值。

设 $X$ 为本人对该对象的记录，$Z$ 为对方对本人的记录，$Y=XZ$ 为双方都答应。两份回答来自不同的人，可以相关。把同场已经填好的答卷固定下来，每次只读本人的一项 $X$，在两次选择完成后核对相应的 $Z$。比较的是能查到哪些**既有**意愿。不能据此判断调换实际会面顺序的效果。[Bhargava 与 Fisman §II–III](https://www.saurbhar.com/_files/ugd/4fc2f2_779eecedb95d4038b35f97be0303cea8.pdf#page=3)在哥大同一研究中发现，上一位对象的特征与下一次决定有关。

在三选二的正反两臂，至少一次相互喜欢的概率差恰等于第二次 $Y$ 的均值差。第一项同分布。两次都成功的概率也相同。任取两位均与本人相互喜欢的对象，先选到其中任何一位都会得到 $X=1$。沿三角形的两个方向，各恰有一个起点会选中这一对。将所有这样的对相加，再用容斥即得。只在 $X=1$ 时核对 $Z$，两臂连每人需要核对几次的分布也相同。**保持两次查询**。若找到一对就停止，截断后的 $X$ 序列可能暴露分组。被核对的对象身份和每位对象承担的总量也没有打平。

## 证据

### 来源与分母

三份材料都只覆盖两组异性间的会面。双方都轮流作为被评估的本人。每个场次内一对人贡献两个视角，不能将两个视角当成独立样本。程序不以人口属性、外貌、个人问卷或身份编号作预测。各来源的编号只在本表中有意义，不能用来跨来源识别一个人。

| 来源 | 记录的含义和局限 | 本地按键核查，尚未按回答筛除 |
|---|---|---|
| [Mixmosa 说明](https://github.com/dankras/mixmosa-anonymized-data/tree/48676f40689fe5f41faa9d875e18320880725633)及[经营者的记录](https://dkras.substack.com/p/sex-differences-attractiveness-and) | 2021–22 年，售票活动，约八分钟一轮。会面后分别表示喜欢和愿再见的意愿。无法从表中核实保密方式、实际交换联系方式或再次见面。| 30 场，590 人次登记，509 个登记编号。4,437 条方向回答里 641 条找不到反向键。可配对的 1,898 对中有 3 对没进入发布的 interactions 表。以该表 1,895 对、410 个编号为限。经营者提到的 2,961 次会面不能直接作为分母。|
| 哥大 [Fisman 等 §II、注 4–5](https://business.columbia.edu/sites/default/files-efs/pubfiles/867/fisman%20iyengar.pdf#page=5)及[原始变量表](https://sites.stat.columbia.edu/gelman/arm/examples/speed.dating/Speed%20Dating%20Data%20Key.doc) | 2002–04 年多为研究生，男方轮换。每次交谈四分钟后各自填保密卡，表示愿否再见。次日答完问卷才告知匹配，文中报告完成率 91%。该文分析的 14 场中有两人全程未填决定，仍被他人评价。 | 教学版 21 场、551 个编号、8,378 条方向记录。第 5 场有 10 条缺对方编号。其余键恰好成对且无重复，共 4,184 对。未核实缺填者是否在此版本中被编码为零。|
| 西北大学 [Kluger 等 pp. 6–8、表 3](https://doi.org/10.1177/25152459241279522)及[作者的归档](https://osf.io/vuen2/) | 2007 年本科生参加 8 场，双方各有 4 场负责轮换。每次四分钟交谈后打分，活动结束后另在网站选择愿意互换联系方式的人。次日获知匹配。采用后一次选择。| 187 个编号、2,184 条方向记录，形成 1,092 个双向键。论文的二元模型 fit4 也报告 2,184 个观测。|

**分组。** [核查程序](audit.py)只从记录开头取键。Mixmosa 将有共同参加者的活动连成一组，连锁重叠也合并。登记表、单向回答表和配对表给出相同分组。最大组 17 场、1,051 对用于开发，另 6 组 13 场、844 对保留。全表有 6 次跨场重复配对，按人和场次区分。西北大学保留全部 8 场。哥大编号本身由场次等信息生成，不跨场重复不能保证真人不重复。用变量表中的日历日将同晚各场合并计算不确定性。

哥大第 12 场只许答应至多一半的人。默认还去掉不足 18 人的第 6、16、18、20 场。余下 16 场共 474 个编号、7,684 条方向记录，计入了上表 10 条缺号记录，可配 3,837 对。这一选择与 [Bhargava 与 Fisman §II.A](https://www.saurbhar.com/_files/ugd/4fc2f2_779eecedb95d4038b35f97be0303cea8.pdf#page=3)的数量相符，场次对应是我们的推断。只删限额场则为 20 场、523 个编号、3,988 对。两个口径都覆盖 12 晚。不能把不同文献的分析集混为一谈。

**读入规则。** [程序](cards.py)优先采用双方各自填的决定。Mixmosa 用 swiping 的两个 liked 核对 interactions 中的两个方向及共同结果。哥大用各自的 dec 核对反方 dec_o，双方 match 都须等于乘积。西北大学互查 date.again。缺任一方决定或副本核对失败时整对剔除并分别计数，空白不代作拒绝。另报无法配对的行数和没有可用对象的人次。遇到意外编码、重复键或缺反向键则报错。没有根据回答内容删除全拒绝者。程序不能识别发布前已经写成零的缺失，也无法恢复没有录入的会面。应报每一层分母及按整组删除的敏感性。

### 开发组是否有足够信息

本地逐项核对全部 1,051 对通过，211 个编号、271 人次。零人、一人、两人愿意再见分别为 315、605、131 对。有至少三个对象的 270 人次中，93 人次至少有一组三人能让两臂在相互喜欢上分开。三种情形必须各有一位，即本人拒绝、仅本人答应、双方答应。这样的三人组有 1,031 / 17,002 个。先按人次等权、再在各人所有三人组中均匀抽时比例为 7.6384%。这只说明有差异的可能，方向仍可抵消。不能按见到这三种回答来选测试人群。

能否在查本人之前挑选对象？对每个对象，只使用同场**除本人之外**的其他配对。分别计算对象收到、给出的肯定比例，均用「肯定数加一」除以「可用对数加二」。若比较一位答应和一位拒绝的对象，给肯定者更高分记 1，同分记半分。先对一人一场的可比对等权，再对有可比对的人次等权。未训练模型。

| 判断哪个选择会被答应 | 有可比对的人次 | 按对象收到的肯定排 | 按对象给出的肯定排 |
|---|---:|---:|---:|
| 本人的 $X$ | 222 | 80.18% | 39.41% |
| 本人答应后，对方的 $Z$ | 110 | 45.49% | 76.71% |

两列排序值得拿来设计检验。这里的参考回答来自活动结束后的档案。每换一位本人，都要重新隔离与其有关的双向回答。没有证据显示在线选择时能免费取得这些信息。以上是探索，尚未评价任何自适应策略。

## 判断

值得检验只奖励单方肯定的评估能否区分有意义的选择。**直接询问和直接按相互喜欢排序是强对手。** 若已有的候选都向本人表示过肯定，则 $Z=1$，两种目标完全一致。[Tinder](https://www.help.tinder.com/hc/en-us/articles/115005246123-Likes) 和 [Bumble](https://support.bumble.com/hc/en-us/articles/28423161699485-Viewing-who-s-liked-you) 都提供先看已有肯定的功能。这里人为遮住了档案中的另一方向，不能据此说平台必须如此。把已知来意公开给本人还有可能改变回答。

- [RECON 图 3](https://citeseerx.ist.psu.edu/document?doi=1eba75ecbb4878d419298fb77f585b6e8955e8a4&repid=rep1&type=pdf#page=7)已比较单方与双方偏好。[Vitale 等 §2、§5](https://papers.neurips.cc/paper/8047-online-reciprocal-recommendation-with-theoretical-performance-guarantees.pdf#page=3)已在固定的双向二元表上研究怎样逐次查到更多匹配，实验实现优先查肯定的反向。新问题要另外证明，给**每个人**的单方回答序列打平后，仍能预先找到在哪一臂更容易查出相互喜欢。
- [Sekiya 等预印本 §6、表 4](https://arxiv.org/pdf/2602.19689#page=26)在两个地区的部署中报告预测指标与实际配对指标的不同变化，并警告两地区不足以可靠推断。即使每位本人同样多次发出请求，接收者也可能集中。对个人独立重算的档案结果不能相加解释成整场能多撮合多少人。还要检查容量、负担、其他机会和后续沟通。
- 备选材料中，[MusicLab 补充材料图 S4–5](https://www.princeton.edu/~mjs3/salganik_dodds_watts06_som.pdf#page=3)有评分后另作下载决定，但先由本人选曲。[Mozilla 的后悔报告](https://www.mozillafoundation.org/en/blog/mozilla-releases-youtube-regretsreporter-datasets/)依赖主动报告。[Milli 等](https://academic.oup.com/pnasnexus/article/4/3/pgaf062/8052060)另问了逐条意愿，[数据须申请](https://github.com/smilli/twitter#data-access)。本轮优先使用已有双向答卷。

## 下一步与复现

2026-12-25，已在[分析方案](protocol.md)固定查找规则、参考回答预算、对照、统计推断与缺失处理。对应提交 `79eaf1c`。按方案评分和重放均已完成。独立重算和[后续核查](response.md)表明，配对重叠和并列解不足以解释差距，允许改变本人反馈分布时直接读一次反方答案即可胜过替换方案。已将结论收窄到查证能力。若要研究真实约见，应先寻找有可靠配对级后续结果且有权作此用途的数据。研究没有对外接触或更改任何人的配对。

冻结方案前只访问了保留组文件的表头与结构键，文件整体用于校验哈希。公开论文和经营者已报告部分统计量，Kluger 等表 4–7 还展示个别回答，因此保留仅指对这次分析的留出。脚本与本文同一提交，仓库基线 `cc58e59`，根项目锁文件 SHA-256 前十二位 `fbc425c3b208`，CPython 3.12.16，标准库，无随机抽样。

**来源与使用界限。** 使用经营者发布供分析的 Mixmosa 文件、[Gelman 的哥大教学资料](https://sites.stat.columbia.edu/gelman/bayescomputation/hwk11.pdf)和 Kluger 等为复现公开的[文件第 1 版](https://osf.io/b6vwx/)。未在这三处确认单独的再分发许可。西北大学的[项目元数据](https://api.osf.io/v2/nodes/vuen2/)未列许可证。[另一个哥大研究的 DOI 记录](https://api.datacite.org/dois/10.7910/DVN/27893)标明 CC0，本机读取该档案返回 HTTP 403。该标记不能沿用到这里的教学版。原表只存本地忽略目录，不上传原始或逐人记录。[输入哈希](cards.py)固定 CSV 版本，变量表 SHA-256 为 `bd8a332159f4eee9e32ab3ab841801863b98e9b75196a40fa64d288d4bfc056e`。

从仓库根目录执行。下载只在缺少输入时进行。

~~~bash
umask 077
d=artifacts/before-learning/application
mkdir -p "$d"
m=https://raw.githubusercontent.com/dankras/mixmosa-anonymized-data/48676f40689fe5f41faa9d875e18320880725633/csv
c=https://sites.stat.columbia.edu/gelman/arm/examples/speed.dating
curl --fail --location "$m/interactions.csv" --output "$d/mixmosa.csv"
curl --fail --location "$m/swiping.csv" --output "$d/swiping.csv"
curl --fail --location "$m/attendance.csv" --output "$d/attendance.csv"
curl --fail --location "$c/Speed%20Dating%20Data.csv" --output "$d/columbia.csv"
curl --fail --location "$c/Speed%20Dating%20Data%20Key.doc" --output "$d/columbia-key.doc"
curl --fail --location 'https://osf.io/download/b6vwx/?version=1' --output "$d/Eastwick2007short.csv"
~~~

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache PYTHONDONTWRITEBYTECODE=1
uv run --locked --offline python -W error agents/before-learning/application/test_cards.py
uv run --locked --offline python -W error agents/before-learning/application/audit.py
~~~

[测试](test_cards.py)穷举三位对象的 64 张双向表，验证至少成功一次的概率差和三种回答缺一不可。用合成行检查缺失、副本冲突、成对性、分组和保留组开关。`load_development()` 返回各场的字典列表，`event[u][v]` 为本人和对象两个方向的 0/1 回答。局部编号只在一次读入内有效，编号和文件次序都不作为时间或破同分依据。保留组入口为 `load_reserved`，须显式传入 `protocol_frozen=True`，来源取 `mixmosa`、`columbia` 或 `northwestern`。哥大可传 `waves=NON_QUOTA_WAVES` 复核。相同来源与场次的 `cluster_labels` 只返回对应连通组、晚次或场次，无需开启回答。
