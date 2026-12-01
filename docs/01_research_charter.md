# Research Charter

## On-Device Recommendation Research

| Project detail | Record |
| --- | --- |
| Established | 2026-12-01 |
| Researcher | elecdot |
| Supervisor | Undergraduate thesis supervisor |
| Registered thesis title (English translation) | Design of Lightweight Recommendation Methods for Preserving Collaborative Structure |

## Purpose

This project investigates efficient recommendation on resource-constrained devices, with smartphones as a representative application setting. It is conducted within an undergraduate thesis and developed through independent exploration and weekly discussions with the supervisor.

The aim extends beyond the minimum thesis requirements.

- Demonstrate research and engineering ability through a worthwhile problem, verifiable findings, and an independent interpretation with potential for further research.
- Develop skill in literature assessment, problem formulation, experimental design, reliable implementation, performance analysis, and academic communication.

Future graduate work may focus on large language model training and inference, and high-performance computing. This project's lasting value may therefore lie in reusable findings, artifacts, and research skills.

## Research scope

> Under a clearly specified on-device recommendation setting and resource constraints, which information and computations determine recommendation quality and resource use, and how can the trade-off between them be improved?

This question can be refined through reading, implementation, experiments, and discussion.

| Study choice | Alternatives a study can investigate | When clarification becomes necessary |
| --- | --- | --- |
| System boundary | How training, inference, personalization updates, and data storage are distributed between devices and servers. | When a research claim depends on a deployment arrangement or the cost of a particular stage is evaluated. |
| Collaborative structure | Relationships in embedding space, interaction graphs, neighborhoods, preference rankings, or other relevant structures. | A preservation claim needs a defined object, a measure of its change, and a connection to recommendation. |
| Technical approach | Graph collaborative filtering, representation compression, binarization, and other potentially relevant methods. | When evidence supports sustained work on a specific problem and approach. |
| Resources and evaluation | Data, hardware, candidate sets, and relevant storage, latency, energy, or communication budgets. | When designing comparisons or making efficiency claims. |
| Research outputs | Problem analysis, reproducible findings, methodological improvements, system implementations, and possible follow-up research. | As findings develop and priorities are discussed. |

The on-device setting remains a basis for judging relevance. Each direction pursued in depth should explain which practical stage it concerns, what deployment conditions it assumes, and why it matters under device resource constraints.

An individual experiment may fix local assumptions to make a comparison possible. Their scope is that experiment unless adopted as a project decision.

## How exploration converges

Work is organized around the uncertainty that is currently most useful to resolve. Reading, derivation, reproduction, and diagnostic experiments may proceed iteratively.

1. **What are we trying to understand?** State the uncertainty and explain how it affects a research judgment.
2. **What evidence is available?** Distinguish published results, our own observations, and untested explanations.
3. **What next step would be most informative?** Choose reading or experiments that distinguish explanations, test a key premise, or close a relevant knowledge gap.
4. **How does the result change our judgment?** Explain whether to investigate further, gather additional evidence, revise the question, or set the direction aside.

Focused investment becomes appropriate when a problem can be expressed through its setting, claim, comparison, and method of evaluation. If a key premise fails, the problem has insufficient value, or the effort becomes disproportionate, preserve the findings and reassess.

Review checkpoints emerge from these decisions. Weekly discussions provide regular opportunities for correction without imposing fixed quotas for papers or experiments.

## Responsibility and research decisions

### Independent work

elecdot chooses questions to explore independently and takes responsibility for reading, implementation, documentation, and proposing interpretations. Questions affecting research goals, substantial resource commitments, or the scope of conclusions are brought into weekly one-on-one discussions with the supervisor. Additional resources may be requested when a study warrants them.

Agents can assist elecdot with explanation, retrieval, implementation, and review. An agent can also lead a study around a specific question across sessions. Its record carries the evidence, interpretation, uncertainty, and next step. elecdot decides whether a finding or proposal enters the main research program. [Agent-led studies](../agents/README.md)

### Weekly discussions

A brief, approximately one-page note can identify the question being investigated, the most consequential evidence, unexplained observations, competing interpretations, and the judgment that would benefit from discussion.

After the discussion, retain the decisions made, questions left open, and the most useful next work.

When an experiment shows no improvement, record what explanations it helps rule out, whether the evidence is sufficient, and whether the question needs to be reformulated.

## Standards for evidence and outcomes

### Traceable sources

Distinguish a paper's reported conclusions, observations from our own reproductions, interpretations, and hypotheses awaiting evaluation. Tie each claim to the passage or observation that supports it.

### Comparable experiments

Record data versions and splits, evaluation protocols, important configurations, and code versions. Explain which conditions are shared across methods and which differ. Use repeated runs or additional controls to address specific uncertainties that could change the conclusion.

### Bounded efficiency claims

Specify whether a cost concerns training, deployment, inference, or updates. Clearly distinguish theoretical compression estimates, desktop measurements, and measurements on actual mobile devices.

Claims about on-device benefits should be supported by relevant device measurements or explicitly qualified estimation assumptions. Metrics and validation effort should match the claim being made.

### Supported explanations

If preserving a particular structure is claimed to improve recommendation, define that structure, examine how it changes, and use appropriate comparisons to investigate the source of the improvement. Distinguish correlation from causal interpretation.

### Proportionate effort

Increase experimental scope and validation strength as the importance of a claim grows. Prioritize work that can change a research judgment.

### Meaningful outcomes

Success means producing a clearly formulated and worthwhile problem, credible evidence, reusable implementations or records, and an explanation of the results and their limits. On that foundation, the project aims to produce findings or improvements of research value.

Reliable negative results, conditions under which a method fails, and analyses of reproduction discrepancies may also constitute substantive contributions.

Publication, a leading benchmark result, and continued research are possible aspirations.

## Maintaining the charter

Revise the charter when an accepted decision changes the project's purpose, scope, responsibilities, or standards of evidence. Record the date, change, and rationale here. Reopen an accepted decision when new evidence undermines a premise, an agreed reconsideration condition occurs, or reconsideration is explicitly requested.

Keep the active question and next step in the [current work summary](current_work.md). Keep sources, configurations, observations, and interpretations with the study that produced them. A weekly discussion can record a decision and its rationale there or in a dated discussion note. When a problem has converged, a research proposal can bring together its setting, hypothesis, baselines, evaluation plan, and resource needs.

| Version | Date | Reason for revision |
| --- | --- | --- |
| 0.1 | 2026-12-01 | Established the thesis context, exploratory scope, and evidence standards. |
| 0.2 | 2026-12-01 | Recorded elecdot's decision on agent-led studies and moved the dated starting state into the current work summary so progress can be maintained independently. |
