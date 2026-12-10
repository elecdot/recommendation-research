# Working in this research repository

- For thesis scope, comparison design, or efficiency claims, consult the [research charter](docs/01_research_charter.md). For a deployment claim, state the stage and assumptions it depends on.
- For an open agent-led commission, use [question discovery](agents/README.md#discover-a-question). For a specified question, create or reopen its [study handoff](agents/README.md#start-or-resume-a-question) in `agents/<question>/README.md`. For a full report, follow the [completion and review guidance](agents/README.md#complete-a-study-and-propose-findings-for-adoption).
- To resume elecdot's thesis mainline, read the dated [current work summary](docs/current_work.md).
- Investigate facts in the sources, code, and runs. Choose study methods and comparisons within the research brief. If a thesis choice depends on elecdot's priorities or a study needs a substantial new resource commitment, explain the trade-off to elecdot. Record an adopted decision with its rationale and any condition for reconsideration.
- Attribute each consequential claim to a paper, a local observation, or an interpretation. For a run, keep the command, code and data versions, split, configuration, and evaluation conditions with the result. For a timing or memory figure, include the measured stage and hardware.
- Use the root uv project for shared analysis. Use the dedicated environment and source revision for work on the historical LightGCN implementation. [Environment setup](README.md#research-environment)

## Local commits

Commit each completed, verified unit of work locally unless elecdot asks to review it before committing. For an agent-led study, a finding with traceable evidence and an updated handoff can be one such unit. Stage the task's files or hunks, review the staged diff, and preserve the staging state of unrelated edits. Report the short commit hash with the result.

Use a short imperative subject that names the outcome. Include a scope when it helps locate the change. For example, use `docs(research): record LightGCN evaluation assumptions` for a research note and `chore(repo): initialize research workspace` for repository setup. [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/)
