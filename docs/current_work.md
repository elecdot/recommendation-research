# Current work

**As of 2026-12-10.** elecdot is open to an application-led thesis. A promising finding would explain when a design choice helps a lightweight recommender and under what conditions another application could use it. The application, meaning of collaborative structure, method, and evaluation remain open. Resource constraints motivate the search. [Research charter](01_research_charter.md#research-scope)

## Next discussion

An open thesis question is how to tell which collaborative information a lightweight model should retain. The layer-matching and short-video studies supply two concrete comparisons. In each, where did the added information change which items were selected, and did those changes help on held-out users? Discuss how a designer could identify such information before storing it and which assumptions would need testing in another application. elecdot decides which question and findings to adopt.

## Evidence available for that discussion

- The agent chose the phone-cache question. The observation that the same successor table could both recover and displace hits led to the follow-up on which rows to send. elecdot chose bytes per refresh as its primary outcome, subject to preserving ranking quality. [Cache study](../agents/on-device-candidate-budget/README.md) · [Successor-row study](../agents/successor-row-value/README.md)
- elecdot describes layer matching as an agent-initiated study with human guidance. Its opening note compared two scoring rules for candidates cached on a phone. The completed study tested whether storing separate layer representations improved ranking over a pooled representation at matched sizes. [Opening questions](../agents/layer-matches/2026-12-02-lightgcn-questions.md) · [Layer-matching study](../agents/layer-matches/README.md)
- The completed short-video study tested whether a viewer's response justified storing item-pair information for ranking. After calibration on early random traffic, adding the tested full pair table to a compact model had a simultaneous 95% upper bound of 0.694 extra long views per 1,000 offline KuaiRand choices, with viewers weighted equally. The prespecified threshold was one. For a model already storing audience marginals, the upper bound for adding paired feedback alone was 1.056. These bounds apply to the evaluated models and candidates. [Research findings](../agents/short-video-co-watch/report.md) · [Review and response](../agents/short-video-co-watch/review.md)

The agent chose the initial co-watch question. elecdot requested the further investigation of significance and novelty that prompted the reframing around candidate order. elecdot accepted the trial on 2026-12-10. [Study history](../agents/short-video-co-watch/README.md#研究问题) · [Workflow decision](01_research_charter.md#maintaining-the-charter)

## Starting evidence on 2026-12-01

At charter creation, elecdot had studied collaborative filtering, embeddings and matrix factorization, Bayesian Personalized Ranking (BPR), negative sampling, data pipelines, and evaluation. The initial work included an MF/BPR implementation and a small LightGCN reproduction. The reading entry points were graph propagation and binarized representations. [LightGCN setup](../environments/lightgcn/README.md) · [LightGCN](https://arxiv.org/abs/2002.02126) · [BiGeaR++](https://arxiv.org/abs/2506.02750)
