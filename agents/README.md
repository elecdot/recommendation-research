# Agent-led studies

Each directory under `agents/` holds one research question an agent leads. Choose a short, descriptive directory name that will still make sense when another agent takes over. Work that an agent helps elecdot carry out on the main research question stays with that work.

## Discover a question

Use discovery when the commission leaves the question open, including when deciding what to pursue after a study ends. Look beyond the previous study's tools and datasets. A lead might come from what people are trying to find, a model that succeeds or fails unexpectedly, or a disagreement between papers. For a promising idea, cite the passage, observation, or firsthand account that prompted it. Explain how it raised the question and which part of the explanation is still conjecture. If a previous study suggests a natural sequel, compare it with a lead that arose independently.

- **Why would an answer matter?** Check what the closest primary work actually established and under which conditions. What might a reader learn beyond that result? Explain what this could change for a user, for someone designing a recommender, or for our understanding of a model.
- **How could we find out?** Assess access to evidence and the cost of obtaining it separately from the question's importance. Use a focused reading, derivation, or small diagnostic to test an uncertain premise. Where explanations compete, look for an observation on which their predictions differ.

A lightweight exploration can end with a dated finding that changes a research decision. For example, checking how two papers formed their candidate sets may explain an apparent contradiction. Record what the evidence settled, what remains open, and why it makes sense to pursue, reframe, defer, or close the question. When the evidence identifies a gap worth resolving and a credible way to investigate it, carry that finding into the study handoff and pursue it. If another session will continue discovery, link a short note here with the strongest leads, sources, and next check.

### Discovery brief of 2026-12-10

**Open.** For the next round, give priority to a problem in a recommendation application or in the model or learning algorithm itself. elecdot wants to see which problems an agent can discover when given this emphasis and the freedom to choose the application, phenomenon, and method. Close this brief with a date and either a link to the selected study or a short finding with the evidence behind the decision. Subsequent rounds return to open selection across applications, algorithms, and systems.

If this round selects a study, carry the following trial into its handoff. When a full report is ready, use one lightweight independent review (`independent-review`). Give a reviewer working in a fresh context the study brief, the report, the closest primary work, and the evidence for the main claim. Ask what the report contributes, which objection is strongest, and what evidence or narrower claim would address it. Check the objection against the sources and record how it affected the study's judgment.

## Start or resume a question

Create `agents/<question>/README.md` when work on the question begins. On resuming, open that file first and follow its evidence links. Four short sections are sufficient for a handoff.

| Section | What the next researcher needs |
| --- | --- |
| Question | What prompted the question, what remains uncertain in that setting, and the judgment an answer could change. At the start of sustained research, cite the closest relevant result and say what it leaves unresolved. State in a few sentences what a peer might learn, why it matters, and which comparison or observation would most challenge that expectation. |
| Evidence | Link the paper passage, code revision, run record, or data behind each material observation. For an experiment, include enough configuration and commands to repeat it. |
| Judgment | What the evidence supports, under which assumptions, and which competing explanation is still plausible. Include negative results that narrow the question. |
| Next step | Date the handoff. Name one concrete action, where to start, and what outcome would justify continuing, revising, or closing the study. If waiting on a decision, identify the decision and who owns it. |

Keep notes, small result tables, and scripts beside the handoff as they become useful. Link to larger outputs by a recoverable location or a regeneration command. Update the handoff when the evidence, judgment, or next action changes.

## Complete a study and propose findings for adoption

A complete independent study leaves a supported answer, its limits, and enough evidence for someone else to use or challenge it. A bounded finding can stand in the handoff. In a full report, revisit the expected contribution in light of the results. Show what a peer can now conclude beyond the closest work, why that matters, and how far the evidence distinguishes the finding from its strongest alternative explanation.

An agent can propose a finding for adoption in the study's judgment section. When elecdot adopts it, link the study from the [current work summary](../docs/current_work.md) or the relevant dated decision record and record what was accepted, when, and why. Revise the [charter](../docs/01_research_charter.md) only when the accepted decision changes a governing agreement.
