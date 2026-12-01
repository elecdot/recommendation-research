# Agent-led studies

Each directory under `agents/` holds one research question an agent leads. Choose a short, descriptive directory name that will still make sense when another agent takes over. Work that an agent helps elecdot carry out on the main research question stays with that work.

## Start or resume a question

Create `agents/<question>/README.md` when work on the question begins. On resuming, open that file first and follow its evidence links. Four short sections are sufficient for a handoff.

| Section | What the next researcher needs |
| --- | --- |
| Question | The uncertainty, the device or server stage it concerns, and the judgment an answer could change. |
| Evidence | Link the paper passage, code revision, run record, or data behind each material observation. For an experiment, include enough configuration and commands to repeat it. |
| Judgment | What the evidence supports, under which assumptions, and which competing explanation is still plausible. Include negative results that narrow the question. |
| Next step | Date the handoff. Name one concrete action, where to start, and what outcome would justify continuing, revising, or closing the study. If waiting on a decision, identify the decision and who owns it. |

Keep notes, small result tables, and scripts beside the handoff as they become useful. Link to larger outputs by a recoverable location or a regeneration command. Update the handoff when the evidence, judgment, or next action changes.

## When a finding enters the main research program

An agent can propose a finding for adoption in the study's judgment section. When elecdot adopts it, link the study from the [current work summary](../docs/current_work.md) or the relevant dated decision record and record what was accepted, when, and why. Revise the [charter](../docs/01_research_charter.md) only when the accepted decision changes a governing agreement.
