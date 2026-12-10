# Current work

**As of 2026-12-10.** elecdot is open to an application-led thesis, including one that starts with short video. A promising finding would explain when a design choice helps a lightweight recommender and under what conditions another application could use it. Reading so far includes LightGCN, BiGeaR++, BGCH, and DCF. The application, meaning of collaborative structure, method, and evaluation remain open. Resource constraints motivate the search. [Research charter](01_research_charter.md#research-scope)

## Next discussion

Which question would be worth building the thesis around? Bring an observation that makes the question matter, what relevant work already explains, and a first check that could change the choice. For the short-video candidate, when would a compact model that already updates audience and topic preferences benefit from storing particular item relationships to reorder its candidates? elecdot will judge thesis fit as evidence develops. [Discovery brief of 2026-12-10](../agents/README.md#discovery-brief-of-2026-12-10)

## Evidence available for that discussion

- The agent chose the phone-cache question. The observation that the same successor table could both recover and displace hits led to the follow-up on which rows to send. elecdot chose bytes per refresh as its primary outcome, subject to preserving ranking quality. [Cache study](../agents/on-device-candidate-budget/README.md) · [Successor-row study](../agents/successor-row-value/README.md)
- elecdot describes layer matching as an agent-initiated study with human guidance. Its opening note compared two scoring rules for candidates cached on a phone. The completed study tested whether storing separate layer representations improved ranking over a pooled representation at matched sizes. [Opening questions](../agents/layer-matches/2026-12-02-lightgcn-questions.md) · [Layer-matching study](../agents/layer-matches/README.md)
- The agent selected the short-video question about shared exposure and shared long viewing. elecdot then asked for a further investigation of significance and novelty and for the research idea to be developed. The revised proposal asks when one viewer response should change the choice between two candidates as exposure patterns change. The pilot counts show how often the observations needed for that comparison occur. The ranking benefit of a selective update is an open question. [Study history and pilot](../agents/short-video-co-watch/README.md) · [Proposed ranking test](../agents/short-video-co-watch/proposal.md#什么证据会使我们改判)

## Starting evidence on 2026-12-01

At charter creation, elecdot had studied collaborative filtering, embeddings and matrix factorization, Bayesian Personalized Ranking (BPR), negative sampling, data pipelines, and evaluation. The initial work included an MF/BPR implementation and a small LightGCN reproduction. At that point, benchmark reproduction, broader baseline comparisons, and device validation were open. The reading entry points were graph propagation and binarized representations. [LightGCN setup](../environments/lightgcn/README.md) · [LightGCN](https://arxiv.org/abs/2002.02126) · [BiGeaR++](https://arxiv.org/abs/2506.02750)
