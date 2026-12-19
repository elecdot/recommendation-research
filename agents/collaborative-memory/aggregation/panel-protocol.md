# Can a two-item table leave little room for a better decision?

Fixed 2026-12-19 before decoding Jester volumes 2 and 3. [Parent investigation](README.md)

## Evidence and distinction

The [Jester release](https://goldberg.berkeley.edu/jester-data/) has a dense set of ten common rating questions. We acknowledge Ken Goldberg, Theresa Roeder, Dhruv Gupta and Chris Perkins, [Eigentaste, Information Retrieval 4, 133–151 (2001)](https://goldberg.berkeley.edu/pubs/Eigentaste-Info-Retrieval-Journal.pdf). Its gauge design lets us compare many choices on exactly the same outcomes. The empirical unit here is a row of anonymous human judgments. We cannot verify that different rows identify distinct people. No new questions are posed to people, and no ratings will be redistributed.

A small measured improvement from extra data might reflect a poor use of them. We therefore calculate an upper bound over *all* rules sharing the test-time information, as well as comparing two specified rules. This also distinguishes two limitations. Aggregation can obscure an association, yet knowing it may rarely affect the best choice.

## Protocol

- All three archives were downloaded and hashed. Only the first has been decoded during development. [Input reader and checksums](jester_input.py). Retain rows complete on jokes 5, 7, 8, 13, 15, 16, 17, 18, 19 and 20. The value 99 is missing. Predict a positive rating, defined as strictly greater than zero. The first two volumes concern people rating 36 or more jokes. The third has 15–35 and is a separate transfer comparison. No chronological claim is intended.
- From the 24,953 complete first-volume rows, shuffle with NumPy default_rng seed 20261201. Fit on the first 16,384 and use 8,569 for development. After seeing these results we fixed all comparisons below. In particular the development-only override estimates are in-sample for the selection rule. The test files remain separate. No cutoff, parameter, or model is tuned on a confirmatory result.
- Reveal $t$ uniform distinct questions and their binary answers. Choose one of the remaining $10-t$ jokes. Give each complete user equal weight, averaging over all $\binom{10}{t}$ subsets per person. A rule can depend on the question set and the answers. No ID, extra covariate or other test feedback is available. Smaller column number resolves tied masses at twelve decimal places.
- **Primary comparison** on each volume is the improvement in positive ratings at $t=2$ of empirical conditional choice over a pairwise maximum-entropy rule fitted on the same rows. Each uses the question set and answers to condition on a subpopulation. On a zero empirical cell choose the first available candidate. The second rule fits the distribution on the 1,024 possible response profiles matching the training binary Gram matrix, including the diagonal, by the convex dual in sign coordinates. Its normalized moments must agree within $10^{-6}$. At $t=2$ the empirical conditional ranking depends only on triples and lower moments, verified against direct counts. We report exact paired differences for the complete evaluation files. Standard errors and nominal normal intervals in the CSV are supplementary, conditional on fitted policies and a hypothetical independent-row population. Use the paired standard errors with a two-sided Bonferroni multiplier 2.241403 across the two primary comparisons when interpreting them jointly.
- **Headroom.** For each question set and answer pattern choose the action with the most positive responses in the entire evaluation file. This gives an exact upper bound on the realized gain over the pair rule for any policy with these inputs, including one selected with hindsight, as long as it cannot vary by user within a cell. This is an empirical ceiling on this finite file, not a fitted model. The primary prospective check uses a uniform random half of each file without replacement (seed pair 9126327 and file number). Use that audit to bound the optimal improvement over the pair rule on the **whole file**, including the audit rows, from the procedure below. Use $t=2$, bet .075 and $\alpha=.025$ per file for a joint coverage of at least 95% over both random draws. The bound is not for just the complement. An additional full-file audit with bet .05 targets fresh independent rows under that sampling assumption; report separately. Other $t$ from 1 to 8, individual intervals and all other policies are descriptive explorations.
- **Choice of overrides.** In volume 1 there are 8 changed cells at $t=2$ and 1,296 at $t=5$. At each length allow exactly half the changed cells to override the pair choice. Compare the most frequent contexts in development, highest predicted net gain from the fitted empirical law, and highest observed per-cell contribution in development. These contributions include how often a cell occurs. Earlier cells in lexicographic order break ties. Report forecast and realized probabilities of getting a positive instead of a nonpositive rating, and vice versa. Refitting both rules with the entire first volume instead of selecting overrides tests whether the extra development data are better used directly. This is a comparison in number of changed actions, not a claim on bytes or time.
- **Group design.** Use 64 common independent permutations (seeds 19031856 and replicate index) of the training rows. Retain the same pooled pair counts. For $G=64,256,1024,4096$ compare balanced groups, $G-1$ groups of size two and one large residual, and $G-1$ single rows plus the implicit residual. The last can use the raw sample directly. The residual single counts follow from subtraction, so the schemes use the same number of extra count cells. Integer ranges differ, so raw rows are also a cheaper comparator in fixed-width bits. Measure RMSE against training triple moments and the held-out outcomes of ranking by the resulting unshrunk joint scores. These scores can be outside the probability range. They test the estimator, with maximum entropy as a strong regularized competitor. Monte Carlo errors describe grouping uncertainty, conditional on both data files. These artificial labels are independent. Actual item occurrences can be dependent and scarce. No latent sign model is assumed for the human data.

## Two checks with finite samples

**A bound from an independent audit.** Let $H$ be the number of question sets. Fix a best policy for the target population and a reference fixed before the audit. Suppose this best policy changes at least one answer-cell action on $L>0$ sets. Its incremental reward per person is $L/H$ times the average $D\in[-1,1]$ of the $L$ corresponding per-set differences. Write $m$ for the audit size and $\mu$ for the population average of $D$. For a fixed $0<\beta<1$, the product of $(1-\beta D_i)/(1-\beta\mu)$ has mean at most one. It is exactly one under independent sampling. For sampling without replacement this is the elementary symmetric mean inequality, obtained by averaging any two entries at fixed sum, which cannot decrease the elementary symmetric sum.

By Markov's inequality, except with probability $\alpha$ the following is an upper bound on that best policy's improvement.

$$
 \frac{L}{H\beta}
 \left[1-\exp\left(\frac{\log\alpha}{m}-
   \frac1L\sum_{j=1}^L z_{(j)}\right)\right].
$$

Here $z_{(j)}$ are sorted descending. For each question set, $z$ is the largest sample average of $-\log(1-\beta d)$ over its nonidentical action tables, for set-specific difference $d$. This replacement is valid by convexity of the negative log applied to the average across changed sets. The sample average separates by answer pattern. If every possible change has negative contribution, use the least negative single change. Maximize the display over $L$ including zero with bound zero. The probability inequality concerns one best rule fixed by the population. Taking the deterministic maximum afterwards costs no union over policies. This argument does not give simultaneous error bars for each policy or for every answer pattern. [Implementation](ceiling.py) · [Exhaustive tiny checks](verify_panel.py)

**An unbiased estimate under grouping.** Center each column by its known training mean. Let $S_{gi}$ be a centered sum in a random group of size $b_g$ in a fixed training file of size $n$. For distinct $i,j,k$, $T$ denotes the file's average centered product. Expanding the product over equal indices, exactly two equal, and all distinct yields

$$
 \mathbb E[S_{gi} S_{gj} S_{gk}]
 = b_g a_g T,\qquad
 a_g=\frac{(n-b_g)(n-2b_g)}{(n-1)(n-2)} .
$$

The sums of centered products over the three types are $nT,-3nT,2nT$ before sampling. Multiply the displayed product by $a_g/b_g^2$, sum over groups, then divide by $\sum_g a_g^2/b_g$. Convert to an ordinary triple moment via the given pair counts. If saving a sample directly, use its empirical centered products around the full training means. [Estimator](panel.py) · [Design and comparisons](gauge.py)

## Reproduction

From the repository root, first obtain the archives with the pinned hashes. The decoding step alone needs the isolated XLS library in addition to the locked project. All Python steps use the root uv environment.

~~~bash
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
dest=artifacts/collaborative-memory/aggregation
mkdir -p "$dest"
curl --fail --location 'https://goldberg.berkeley.edu/jester-data/jester-data-[1-3].zip' --output "$dest/jester-data-#1.zip"
uv run --locked --with xlrd==2.0.2 python agents/collaborative-memory/aggregation/jester_input.py 1 2 3
cd agents/collaborative-memory/aggregation
uv run --locked python verify_panel.py -v
uv run --locked python gauge.py dev
uv run --locked python gauge.py confirm
~~~

The development output, program and this protocol are versioned together. The separate confirmation commit will identify its frozen parent. No per-user results are committed.
