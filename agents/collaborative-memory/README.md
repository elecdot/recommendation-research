# 协同推荐究竟可以忘掉什么？

2026-12-19 · 已完成独立研究交付 · [四页中文简报](brief.pdf) · [中文总报告](report.md) · [最初的尽调与转向](opening.md) · [复核入口](verify_release.py)

## 判断

**若只要重做已经确定的选择，可以只留决定。还要判断什么时候应当改主意，就得另外保留能揭穿错误的证据。** 两两共现有时足以重现几乎全部推荐，有时连需要相反推荐的人群都无法区分。重要的是未来要问什么、丢弃时还能看到什么、系统允不允许自己说证据不够。

我建议优先送外审下面两项工作。它们回答了原命题的两个部分。第一个问题是，所有现有档案能排除哪些解释，是否值得付费多学一点。第二个问题是，这些档案也要压缩时，什么极小的记录可以避免日后无法纠错。没有把本研究纳入 elecdot 的学位论文主线，也没有提交到外部。

| 优先阅读 | 独立结果 | 适用范围 |
|---|---|---|
| [一张张汇总表能告诉我们该选哪条规则吗](heterogeneity/paper.pdf) · [中文](heterogeneity/README.md) | 在市场均值差异与抽样波动同量级时，给出共享决策的精确极限最坏风险、能否自适应的充要条件，以及限制无益审核所付的代价。 | 独立等权市场、条件独立用户、每市场只剩一份固定规模计数。最坏风险不决定每份具体档案的价值。 |
| [两个计数与任意固定阶经验矩](heterogeneity/tails.pdf) · [中文](heterogeneity/tails.md) | 两个越阈次数能判明某些人群的相反选择，任意预定阶数的全部经验矩却可能不足。另有反向构造。零改选费、市场数和人数都增长时，合用可在两类人群的并集上使共享方向的最坏期望遗憾趋零。 | 压缩市场表时的二元推荐。证明含极端构造。真实资料的区间程序没有改善具体输入下的推荐。 |

[统计理论总审阅](mission-science.md)和[推荐系统总审阅](mission-recsys.md)都把异质市场研究列为优先候选。总审阅促成了第二篇中的新问题及更强对照。另有[统计功效与存储](power/paper.pdf)可独立送审。都是基于直接先例、证明、程序和独立 AI 代理复核的判断。没有外部同行评议，不能保证优先权或录用。

## 能运行的判断

[四格判断](heterogeneity/tail_demo.py)在新人第三项回答揭晓前，给出每种输入下的净增益区间。允许保留、切换或未决。[购买证据](assurance/README.md)另行处理是否值得从独立面板多取每个市场一位信息。风险上界和实际收益要分开读。[一位规则](power/onebit.py)则是另一项有明确样本数和价格的合成实验。

在仓库根执行，示例不需要外部数据。更换场景、接入已有表或重放真实研究，见各研究的说明。

~~~bash
uv run --locked python agents/collaborative-memory/heterogeneity/tail_demo.py --example partial --price 1/20
uv run --locked python agents/collaborative-memory/assurance/demo.py --scenario mixed_prefix --price .10 --fee .04 --cap .50
uv run --locked python agents/collaborative-memory/verify_release.py --synthetic --papers
~~~

最后一条命令检查本地文档目标、主要合成核验、十二份论文及中文简报的重编译正文。重建需 `latexmk`、pdfLaTeX、XeLaTeX、TeX 宏包、Noto CJK 字体和 `pdftotext`。不加 `--papers` 可跳过排版。它没有代替带授权资料的重放或对证明的人工审查。

## 每个研究解决了哪一部分

| 要做的决定 | 证据 |
|---|---|
| 如何从每批精确计数的波动读出高阶交互 | [同源分组的信息量](aggregation/README.md) · [论文](aggregation/paper.pdf) |
| 能否从一道题的回答率自行检验汇总表是否足够 | [星形表判据](anchors/levels.md) · [已知与未知稳定率](anchors/README.md) · [论文](anchors/paper.pdf) |
| 只留部署动作，日后还知道这个动作值多少钱吗 | [动作与估价](heterogeneity/actions.pdf) · [早买与晚买](valuation/README.md) · [时序论文](valuation/paper.pdf) · [共同预算](valuation/budget.pdf) |
| 要给每个可能的新问题估损，还须保存多少人群信息 | [提问前的压缩](relearning/README.md) · [论文](relearning/feedback.pdf) |
| 净胜数已知，价格稍后才到，能否控制误买并保住检出率 | [未来价格与检验功效](power/README.md) · [论文](power/paper.pdf) |
| 固定一份相容档案，哪些决策已确定，还需补几位，不补最坏错多少 | [Jester 精确枚举](partition/README.md) · [论文](partition/paper.pdf) |
| 谁会受共同删除影响，允许拒答有什么代价 | [全员截断与短历史](collective/README.md) · [球面编码](collective/sphere.pdf) · [与既有半空间界的冲突及版本限定](collective/sphere-notes.md) |
| 旧决策和评估结果能否重放 | [SUSHI 冻结检验](orders/observed.md) · [动作、增益和流式审核](orders/README.md) · [论文](orders/paper.pdf) |
| 三元名单的变化值不值得留，直接更新是否更好 | [购物篮](basket/README.md) · [全目录](real-checks/catalogue-review.md) · [Jester 迁移](aggregation/transfer-results.md) · [实证复审](audit-real.md) |

各稿是同一研究计划的工作稿，部分共享设定、证明与数据。论文数量不代表相互独立的贡献数量。先例和争议见[开题检索](precedents.md)、[跨研究审阅](decision-referee.md)、[独立性审计](novelty-audit.md)、[交叉核验](cross-audit.md)以及各稿的审阅记录。

## 结论的使用和重开条件

**可以交付的是理论与受限模型中的可执行方法。** 未证明一个通用轻量推荐器可以预知具体个人受到的因果损害，或在真实平台上比直接更新省钱。SUSHI 的独立新样本支持拒买那一份清单，哪怕选择性保留比某些清单更好。Jester 的大幅改善主要可通过更新得到。礼品和杂货的预留确认队列不启用。

若推进应用，最有价值的新证据是一批拥有明确曝光和成本记录、能识别替代选择收益的独立市场。先把「相同追加成本、直接更新」定为对手，在新反馈前锁定每个输入是否需要补证与净收益范围，再检验实际净收益和错误批准率。若找到覆盖精确同律构造、整数经验矩分离或未来价格存储界的直接先例，应据此重评原创性。外部投稿、论文主线采纳与重大新增资源由 elecdot 决定。[研究章程](../../docs/01_research_charter.md)

### elecdot 的研究委托

> /goal 作为研究负责人，持续追问「协同推荐究竟可以忘掉什么」。轻量推荐器能否在新反馈揭晓前，判断自己掌握的协同信息何时足够，预见舍弃哪些信息会使哪些决策变差、代价多大，并据此自主决定学什么、保留什么？也要挑战这种判断是否可能、是否值得。两两共现只是可选起点。
>
> 从 agents/collaborative-memory/README.md 接续。你有充分的研究自主权，可调动其他 agents，组织多项研究。持续检验重要性与原创性，追随证据挑战前提、放弃路线、重新定义问题、进入相邻领域。若发现值得取代原使命的科学问题，主动向我提出并说明理由。
>
> 单项研究完成不代表使命结束。贡献形式不限。理论、根本性发现、不可能性结果、算法等一律以重要性、原创性和证据强度衡量。取得足以冲击领域顶会顶刊的独立科学贡献，经充分深化、严格验证、独立审阅并回应关键质疑后交付。若已无合理可行的推进路径，如实交接证据、局限、受阻原因与重开条件。
