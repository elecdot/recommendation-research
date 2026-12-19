# When should the next archive include an audit bit?

19 December 2026 · Synthetic policy evaluation protocol · [Mission](../README.md)

## Question

Can a procedure see only old item counts, identify which future decisions are still ambiguous, and decide whether to commission a new audit? We compare actual expected net utility with unconditional purchases, a pair-only model and rules that estimate gains directly. No claim about preferences on a commercial service.

## Evidence motivating this design

The [three-answer model](../heterogeneity/sharp.tex) gives an exact limiting worst-case ambiguity and an adaptive minimax rule. The [first stress test](../heterogeneity/stress.csv) includes two distinct populations with identical first and second table moments. The [known-width example](../anchors/decision_demo.py) uses prior knowledge of the component shifts. Here the decision procedure is not given any width, dependence structure or true population law. These are synthetic tests of a new procedure. The author has already seen examples of the mechanisms and chose the scenarios accordingly. A new seed and a random family will be used for the policy comparison.

## Contract

- Each market draws a probability law p independently from an unknown mixture Π. Each supplies only the six sums of x, y, z, xy, xz, yz on n=128 independent sign triples drawn from that market. The initial archive has B=4096 markets. Every request comes from an independent new market, equally weighted in law. See the first two signs and predict the third. The free rule predicts −xy. Paying c=0.10 in hit units switches to +xy for this input. The benchmark knows the mixture and makes the best of these two decisions in each of the four cells. Neither the current market law nor its table is given to the request-time policy.
- Before serving, choose whether to commission one extra bit per market from a **separate** independent audit panel of B markets from the same mixture. It gives xyz from a single fresh randomly drawn row in each. No additional feature sums are supplied with these bits. Their mean estimates the interaction T. Purchasing this panel costs kappa in hits per subsequent recommendation, including any amortization. Primary kappa=0.04. Also report 0, 0.01, 0.10 and 0.25. There is no time or hardware claim. If raw rows were always kept the interaction could be computed directly.
- Score by integrating over the true fresh profile and final action randomization. The loss is expected regret to the benchmark plus the audit fee when purchased. A zero-fee comparison still charges the per-cell switch c. Simulate the audit mean using its exact binomial law, identically for all policies. Couple the unobserved panel across policies for evaluation. All positions use the same two answers and candidate actions. No future outcomes are used to choose the acquisition.

## Policy

Invert the following simultaneous bounds at total error 0.05. Split it equally over 30 events. For each of six normalized sums use each sign of the one-sided mean test that multiplies 1 + (observed − proposed mean)/2 across markets. For each of three complementary feature pairs a,b and either sign, set Z=(a±b)/2. Let l=log(30/0.05). With S the sum of Z in a market and y=S/n, bound E Z² from above in two ways.

1. Use λ=min(1/8, sqrt(l/(2B))) and
   W=(mean y)² + n mean (y−mean y)².
   Add 2 log(2·30/0.05)/B to W to account for centering. Use the bound
   [1−exp(−λ W_adjusted−l/B)]/[1−exp(−λ(1−4λ))].
2. Use λ=min(1/2, sqrt(2l/(3B))) and W=mean(S²/n), replacing the denominator by 1−E exp(−λ H²/n), H the sum of n independent fair signs, and no center adjustment.

Intersect the resulting constraints for $T=2\mathbb E[((a+b)/2)^2]-1=1-2\mathbb E[((a-b)/2)^2]$. Also impose necessary box bounds from nonnegative row probabilities. If the intersection is empty use the full range. Use the six empirical means as estimates. The scaled net gain in cell (x,y) is
T + x E[yz] + y E[xz] + xy E[z] − c(1+x E[x]+y E[y]+xy E[xy]).
Its expectation summed over purchased cells and divided by four gives the total net gain over the free rule. Compute the simultaneous intervals for the four scaled gains by endpoints.

For an interval [L,U] within a fixed cell use the dominant decision on a single side of zero and otherwise buy with probability U/(U−L). Its worst scaled regret r is zero or −LU/(U−L). A post-audit alternative uses the sign of the estimated net gain with the fresh T estimate. Its expected scaled regret is at most r' = 1/sqrt(B) + the worst error from using the six empirical means within their intervals. Commission the panel precisely when sum(max(0,r−r'))/4 exceeds kappa. Then use the sign plug-in where r' is smaller, keeping the previous rule otherwise. This is a comparison of upper bounds. It need not measure expected benefit accurately on each population.

## Comparators and scenarios

Compare the certified policy with always using its no-audit rule, always buying with the direct plug-in, always using the mean and pair maximum-entropy estimate, always using the common-law centered product estimate averaged over three complementary pairs, and keeping the free default. Include the switch using just the marginal sign of z. Also give a direct table-based trigger using the observed excess average diagonal statistic from [the adaptive sign rule](../heterogeneity/adaptive.tex) as a common radius around the centered product estimate, buying the audit when the same interval regret comparison recommends it. All charges and any extra assumptions will be reported. Ties in deterministic decisions skip.

Use 256 independent archives in each row. Seeds are derived from 616807, scenario index and replicate index in that order. The sign moment vector is (x,y,z,xy,xz,yz) in that order. The first nine rows are fixed finite mixtures. Build p by Walsh inversion. All component signs in a stated randomization are independent fair signs unless specified.

- Rows 0 and 1 have mean vector zero in every market and T=+0.35,−0.35 respectively.
- Rows 2 and 3 have the same respective T. For two of the three complementary pairs, the first component mean is a random sign times sqrt(0.45/(n−1)) and the second component mean is its product with −sign(T). The other pair has both means zero. Cycle the stable pair by replicate number modulo three.
- Rows 4 and 5 again have those two T. All three pairs have the same adverse shifts with 0.35 in place of 0.45, exactly matching first and second table moments as in the earlier pressure test.
- Row 6 repeats the known-width example without its prior bounds. T=0.15 and mean vector (0,0,0.42,0,0.08,0), with independent ±0.02 shifts on the first five entries.
- Rows 7 and 8 use all lower moments zero and T=0.08,0.12 respectively, close to the price.
- Rows 9–13 use mixture strengths 0, 0.02, 0.10, 0.50, 1. For every independent replicate draw a center p0 from the uniform Dirichlet distribution on eight profiles, then eight more such independent laws q_i. Use each market type (1−strength) p0 + strength q_i with probability 1/8.

Report the simultaneous coverage across all six means, T and the four cells, frequency of resolvable cells, purchase rates and paired regret differences by scenario with Monte Carlo uncertainty. Do not interpret the deliberately chosen scenario frequencies as a service population. The main question is where the adaptive choice helps or hurts. Keep all seeds, costs and negative outcomes. If a protocol detail requires correction, record it explicitly. No sealed data will be used.
