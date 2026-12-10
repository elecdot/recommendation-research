# Agent-led studies

Each directory under `agents/` holds one research question an agent leads. Choose a short, descriptive directory name that will still make sense when another agent takes over. Work that an agent helps elecdot carry out on the main research question stays with that work.

## Discover a question

Use discovery when the commission leaves the question open, including when deciding what to pursue after a study ends. Look beyond the previous study's tools and datasets. A lead might come from what people are trying to find, a model that makes a surprising ranking error, or two papers that give different explanations for the same result. If a previous study suggests a natural sequel, compare it with a lead that arose independently.

- **Why would an answer matter?** Identify the observation and its source. Explain what the closest work leaves unresolved and what answering it could change for a user, for someone designing a recommender, or for our understanding of a model.
- **How could we find out?** Assess access to evidence and the cost of obtaining it separately from the question's importance. When an important premise is uncertain, use a focused reading, derivation, or small diagnostic to see whether it holds. State what observation would make the question worth pursuing or setting aside.

Choose the question whose potential contribution and evidence justify sustained work. Open its study handoff with the reason for choosing it and the first check, then carry the study forward. If the leads fall away, a dated account of what ruled them out and what could reopen them completes the search. If another session must continue discovery before a question is chosen, link a short note here with the strongest leads, sources, and next check.

### Discovery brief of 2026-12-10

**Open.** For the next round, give priority to a problem in a recommendation application or in the model or learning algorithm itself. elecdot wants to see which problems an agent can discover when given this emphasis and the freedom to choose the application, phenomenon, and method. Close this brief with a date and a link to the selected study, or with the evidence for setting the leads aside. Subsequent rounds return to open selection across applications, algorithms, and systems.

## Start or resume a question

Create `agents/<question>/README.md` when work on the question begins. On resuming, open that file first and follow its evidence links. Four short sections are sufficient for a handoff.

| Section | What the next researcher needs |
| --- | --- |
| Question | The uncertainty, the setting in which it arises, and the judgment an answer could change. |
| Evidence | Link the paper passage, code revision, run record, or data behind each material observation. For an experiment, include enough configuration and commands to repeat it. |
| Judgment | What the evidence supports, under which assumptions, and which competing explanation is still plausible. Include negative results that narrow the question. |
| Next step | Date the handoff. Name one concrete action, where to start, and what outcome would justify continuing, revising, or closing the study. If waiting on a decision, identify the decision and who owns it. |

Keep notes, small result tables, and scripts beside the handoff as they become useful. Link to larger outputs by a recoverable location or a regeneration command. Update the handoff when the evidence, judgment, or next action changes.

## Complete a study and propose findings for adoption

A complete independent study leaves a supported answer, its limits, and enough evidence for someone else to use or challenge it. An agent can propose a finding for adoption in the study's judgment section. When elecdot adopts it, link the study from the [current work summary](../docs/current_work.md) or the relevant dated decision record and record what was accepted, when, and why. Revise the [charter](../docs/01_research_charter.md) only when the accepted decision changes a governing agreement.
