# Agent-led studies

Each directory under `agents/` holds one agent-led investigation and its handoff. Choose a short, descriptive directory name that will still make sense when another agent takes over. Work that an agent helps elecdot carry out on the main research question stays with that work.

## Discover a question

When the commission leaves the question open, consider application, algorithmic, and systems questions on their merits. Look beyond the previous study's tools and datasets. A lead might come from what people are trying to find, a model that succeeds or fails unexpectedly, or a disagreement between papers. For a promising idea, cite the passage, observation, or firsthand account that prompted it. Explain how it raised the question and which part of the explanation is still conjecture. If a previous study suggests a natural sequel, compare it with a lead that arose independently.

- **Why would an answer matter?** Identify a user need, design choice, or explanation the answer could change. Look for evidence of that consequence, such as a recurring failure in an application or a modeling assumption on which other results depend. If its importance is still uncertain, say what would clarify it.
- **What is already known?** Search for the underlying problem as well as the proposed method. Look for terms used in adjacent fields and approaches that solve the problem differently. Surveys, reference lists, and later papers citing a key result can reveal relevant lines of work. Then read the closest precedents and contrary findings in the original sources. Check which conclusions their settings and comparisons support. A prior result that already answers the question in the relevant setting can close a short exploration. Qualify claims of novelty where incomplete coverage could change the judgment.
- **How could we find out?** Assess access to evidence and the cost of obtaining it separately from the question's importance. Use a focused reading, derivation, or small diagnostic to test an uncertain premise. Where explanations compete, look for an observation on which their predictions differ.

A lightweight exploration can end with a dated finding that changes a research decision. Record what the evidence settled, what remains open, and why it makes sense to pursue, reframe, defer, or close the question.

If a pilot establishes feasibility while the significance or novelty is still unclear, revisit the prior work and competing explanations. Use what you learn to justify pursuing the original question, reframe it around a more consequential decision, or close the exploration. If discovery spans sessions, use a working title and keep the commission, promising leads, sources, and next check in its handoff under `agents/`. Carry the evidence forward when the question warrants sustained work.

## Start or resume a question

Create `agents/<question>/README.md` when work on the question begins. On resuming, open that file first and follow its evidence links. Four short sections are sufficient for a handoff.

| Section | What the next researcher needs |
| --- | --- |
| Question | What prompted the question, what remains uncertain in that setting, and the judgment an answer could change. At the start of sustained research, briefly identify the relevant lines of work examined, cite the primary results that bear most directly on the question, and flag any gap in coverage that could change the novelty judgment. State what a peer might learn, why it matters, and which comparison or observation would most challenge that expectation. |
| Evidence | Link the paper passage, code revision, run record, or data behind each material observation. For an experiment, include enough configuration and commands to repeat it. |
| Judgment | What the evidence supports, under which assumptions, and which competing explanation is still plausible. Include negative results that narrow the question. |
| Next step | Date the handoff. Name one concrete action, where to start, and what outcome would justify continuing, revising, or closing the study. If waiting on a decision, identify the decision and who owns it. |

Keep notes, small result tables, and scripts beside the handoff as they become useful. Link to larger outputs by a recoverable location or a regeneration command. Update the handoff when the evidence, judgment, or next action changes. When a question changes, record who prompted the change and why.

## Complete a study and propose findings for adoption

A complete independent study leaves a supported answer, its limits, and enough evidence for someone else to use or challenge it. A bounded finding can stand in the handoff. In a full report, revisit the expected contribution in light of the results. Show what the finding adds to prior work, why that matters, and which competing explanations remain plausible. Support claims about better decisions with outcomes on the intended task. For a quantitative negative result, state which gains the comparison was precise enough to rule out.

When a full report is ready, use one independent review (`independent-review`). Give a reviewer working in a fresh context the study brief, report, relevant prior work, and evidence for the main claim. Ask what the report contributes, which objection is strongest, and what further evidence or narrower claim would address it. Check the objection and any consequential missed precedent against the sources. Record the response and how it affected the conclusion.

An agent can propose a finding for the thesis in the study's judgment section. For an application-led finding, explain which choice in a lightweight recommender it could inform and under what conditions that judgment might transfer. When elecdot adopts it, link the study from the [current work summary](../docs/current_work.md) or the relevant dated decision record and record what was accepted, when, and why. Revise the [charter](../docs/01_research_charter.md) only when the accepted decision changes a governing agreement.
