# Working in this research repository

- For questions about the thesis direction, comparison design, or an efficiency claim, consult the [research charter](docs/01_research_charter.md). State the device-side stage and assumptions that bear on the claim.
- To resume elecdot's mainline work, read the dated [current work summary](docs/current_work.md) and follow the evidence it links. When the request is to start or resume an agent-led investigation, use the question's own handoff instead. [Agent-led studies](agents/README.md)
- Investigate facts in the sources, code, and runs. If a request would settle an open question about the system boundary, method, or success metric, explain the trade-off and which premise depends on elecdot's priorities. Carry routine, reversible work forward independently. Record an adopted decision with its rationale and any condition for reconsideration.
- Attribute each consequential claim to a paper, a local observation, or an interpretation. For a run, keep the command, code and data versions, split, configuration, and evaluation conditions with the result. For a timing or memory figure, include the measured stage and hardware.
- Use the root uv project for shared analysis. Use the dedicated environment and source revision for work on the historical LightGCN implementation. [Environment setup](README.md#research-environment)

## Local commits

Commit each completed, verified unit of work locally unless elecdot asks to review it before committing. For an agent-led study, a finding with traceable evidence and an updated handoff can be one such unit. Stage the task's files or hunks, review the staged diff, and preserve the staging state of unrelated edits. Report the short commit hash with the result.

Use a short imperative subject that names the outcome. Include a scope when it helps locate the change. For example, use `docs(research): record LightGCN evaluation assumptions` for a research note and `chore(repo): initialize research workspace` for repository setup. [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/)
