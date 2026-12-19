# Can current pair counts warn of a change in decision value?

2026-12-19. Follow-up to the [post hoc decomposition](panel-results.md). Fixed after studying the three files of the early release, before decoding either later archive.

## Motivation

We observed that two fixed policies reversed their ordering across older cohorts. Even a one-item shift could explain the sign change there. We will test two claims on later releases.

1. For the same pair of old rules, replacing their old gain estimate with an estimate using only a current aggregate can improve the forecast. Compare errors in the sign and amount, including an update using only single counts.
2. Given the opportunity to update, rebuilding the lower-order model can be more useful than retaining the old higher-order policy. Check both against an updated empirical choice.

The primary setting reveals two binary answers. The later data use a smaller gauge set. When we repeated the earlier analysis on these eight items, [the old reversal did not persist](panel_results/transfer-old.csv). This is a new test of transfer across cohorts. We cannot test the same original ten-item rules in the later files. We will retain any adverse result.

## Data and fixed comparisons

Use the [Berkeley Automation dataset documentation](https://github.com/BerkeleyAutomation/Jester-Frontend/blob/master/dataset/index.html). The page contains inconsistent sample counts for Dataset 3. Use file dimensions, actual numeric profiles, and complete rows reported by the reader. The files are labelled 2006–15 (Dataset 3) and 2015–19 (Dataset 4). Each is distinct from volume 3 of Dataset 1. A row is an anonymous profile. The publisher does not promise disjoint individuals across periods. Citation and source for Dataset 1 are in the [original protocol](panel-protocol.md). Archive git blob IDs from the publisher repository are 4a3d803b475b4759c57d908331dcebe1f26c5f0c and 1b7cc1ac8236d006d6accf65e7483f4fe2e29927. [Decoder with archive SHA-256](transfer_input.py).

Use jokes 7, 8, 13, 15, 16, 17, 18, 19 from complete rows of the previous ten-question split, and rows complete on these eight in the later files. Positive score means strictly above zero. Use the previous 16,384-row fit and 8,569-row pilot, now restricted to eight questions. Refit maximum entropy from pairs and empirical conditional choice from full profiles. All actions maximize the positive rating probability among remaining items. Resolve ties at 12 decimals by smaller index. Each profile and each question subset receives equal weight.

Within each later file permute complete rows with NumPy default_rng([81319, dataset_number]). The first half (one extra if odd) stands in for an early target sample. Evaluate on the remaining rows. This is random disclosure order, not a claim about row chronology. The target sample supplies either pooled counts or full profiles, depending on the method. Test users reveal only their answers to the specified questions. The exercise gives no model access to unrequested target outcomes in the evaluation half.

Let $f$ be the per-profile positive-rating gain of old empirical choice over old pairwise maximum entropy. Use the exact contrast under each distribution. Compare these predictions before revealing the second half.

- Old pilot mean.
- Keep the pilot mean and update its degree-one or degree-one-and-two part using the early target sample. Compute the orthogonal expansion of $f$ in sign products under the uniform cube. The first adjustment needs just single counts, the second just the Gram matrix. The code uses dot products for convenience.
- Use the maximum-entropy distribution matching the early target Gram. Also report the same estimate plus the discrepancy between the pilot mean and its own maximum-entropy projection.
- Use the early target empirical mean directly as the complete-profile comparator.

Also compare updating both policies from scratch with the same early target sample, and give the hindsight ceiling as in the original task. Repeat descriptively with three through five answers. For the two primary target contrasts at two answers, human rating rates are fixed-file averages. For a conditional independent-row interpretation multiply paired standard errors by 2.241403 for each of two files. No one-sided winner will be nominated across multiple forecasts or cohorts. Two later releases are not a sample of all possible shifts.

## Reproduction

Use the root lock and the previous input files. Download published data only. The projected inputs and all individual outcomes stay under ignored artifacts.

~~~bash
dest=artifacts/collaborative-memory/aggregation
curl --fail --location 'https://raw.githubusercontent.com/BerkeleyAutomation/Jester-Frontend/master/dataset/JesterDataset[3-4].zip' -o "$dest/JesterDataset#1.zip"
cd agents/collaborative-memory/aggregation
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
uv run --locked --with xlrd==2.0.2 python transfer_input.py 3 4
uv run --locked python transfer.py old
uv run --locked python transfer.py later
~~~

[Forecasts and comparison code](transfer.py). If the published file layout differs, correct the reader separately and record the discrepancy, retaining these policy and analysis choices.

## Reader amendment before calculating outcomes

The archive inspection after commit 2f337f1 found one row in Dataset 3 with a stated rating count two above its numeric count. All eight requested answers are valid for that row. We use the eight answers exactly as for all other rows. Dataset 4 has only 80 of 7,699 rows complete on the eight indices, two of which include ratings outside the published range. An independent XML count confirmed 7,699 numeric rows of length 159 with no missing cell values other than the published sentinel. The eight items themselves have widely different coverage. We retain the range check, use the 78 in-range rows only as a small-sample diagnostic and also show what happens when using the signs of all 80 complete rows. No alternative question set is substituted. The original reader would have stopped below 100 rows and on a count discrepancy. The amended reader checks the exact counts above. No changes to the policies, splits or planned comparisons.
