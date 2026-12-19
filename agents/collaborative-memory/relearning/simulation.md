# Neither of two empirical pair tables need simulate the other

19 December 2026 · Separate proposition developed during the [entropy review](entropy-review.md). This is an original derivation for independent review. No priority claim is intended. The five-sign example and its fixed-dimensional limit are related to [the aggregation study's parity family](../aggregation/choices.tex) and [its one-table limit](../aggregation/limit.tex). The proof below is self-contained and does not use the high-dimensional entropy estimate or the integer counting preprint.

## Statement

Let $T_N$ contain all single and pair counts of $N$ independent sign profiles in $m$ coordinates. The sample size is known. Write $Q_{\theta,N}$ for the distribution of this table under a law $P_\theta$. A simulator is a randomized map $K$ of one table to a table of the other size. It can depend on both sample sizes, the family, the prior and public population moments. It cannot depend on the private index $\theta$.

**Proposition.** Fix $\eta>0$. For any sequence with $m,N_0\to\infty$ and $N_1\ge(1+\eta)N_0$, there exist finite families and priors $\pi$, allowed to depend on $m,N_0,N_1$, for which every coordinate has mean $1/4$ and every product moment through order four is the same throughout the family. In both directions $g=0,1$, for the **same family and prior**,

$$
\inf_K \mathbb E_{\theta\sim\pi}
  \operatorname{TV}(KQ_{\theta,N_{1-g}},Q_{\theta,N_g})\longrightarrow 1.
$$

Here total variation is normalized to lie in $[0,1]$. The worst-case simulation error also tends to one. The assertion concerns one aggregate at a time, with no budget for additional information about $\theta$. Access to the individual sample rows would permit subsampling.

## One active block

Let $\theta$ be a fair sign. Conditional on $\theta$, draw five signs $X$ with mass

$$
P_\theta^{\mathrm{loc}}(x)=2^{-5}\left(1+\tfrac12\theta\prod_{i=1}^5 x_i\right)
$$

and an independent fair sign $Z$. For $\ell$ such independent rows given the same $\theta$, let $a_\ell$ be the total variation between the two laws of the single and pair counts on $(Z,X)$. We have $a_0=0$, $a_1=1/2$ and $a_\ell\to0$.

To verify the last limit, use binary $0/1$ counts, an invertible affine change given the row count. A single row has $D=6+\binom62=21$ count features. Their means and covariances agree under the two alternatives since these involve moments through order four. The law has full support on the six signs. The empty, singleton and two-item outcomes generate the full integer lattice by differences. Hence the covariance is positive definite, and each characteristic function $\phi_\pm$ has modulus below one away from zero in the Fourier cube. Near zero the moduli are bounded by $e^{-c\|u\|^2}$ and $|\phi_+(u)-\phi_-(u)|=O(\|u\|^3)$. Factoring the difference of $\ell$th powers and integrating by Fourier inversion gives a uniform atom difference of order

$$
O\left(\ell\int_{\mathbb R^D}\|u\|^3e^{-c(\ell-1)\|u\|^2}\,du\right)
  +O(e^{-c'\ell})=O(\ell^{-(D+1)/2}).
$$

There are $O_R(\ell^{D/2})$ lattice points within $R\sqrt\ell$ of the common mean of the sum. Each law puts at most $O(R^{-2})$ mass outside by the covariance bound. First take $\ell\to\infty$, then $R\to\infty$.

Define $A(\lambda)=\mathbb E_{\ell\sim\operatorname{Pois}(\lambda)}a_\ell$. This function is continuous by its power series, positive for $\lambda>0$ from $a_1$, and tends to zero at both ends of $(0,\infty)$. Let $\lambda_-,\lambda_+$ be its smallest and largest global maximizers, and write $A_*$ for the peak. Compactness and the limits at the ends give

$$
\gamma=A_*-\sup_{\lambda\in [0,\lambda_-/(1+\eta)]\,\cup\,[(1+\eta)\lambda_+,\infty)} A(\lambda)>0.
$$

## A single table containing both groups

Use two groups $g=0,1$ of $M=\lfloor\min(m,N_0)/(64(1+\lambda_+))\rfloor$ disjoint blocks each. A block has seven coordinates. The remaining coordinates are fillers. Assign each block $(g,j)$ its own independent fair private sign $\theta_{gj}$. Set

$$
p_0=\lambda_+/N_0,\qquad p_1=\lambda_-/N_1,\qquad
p_*=\tfrac12\max(p_0,p_1).
$$

Generate each full row independently given the signs. Start at all positive. Choose **one** of the following mutually exclusive events, leaving all unspecified coordinates positive.

* For each block in group $g$, with probability $p_g$ activate that block as $(Z,-Z,X_1,\ldots,X_5)$ according to its local law.
* For each such block, with probability $p_*-p_g/2$ make the entire block negative.
* With probability $p_*$ make the fillers negative. With probability $3/8-p_*$ make the entire row negative.
* Use the remaining probability for the all-positive row.

These probabilities are valid for all sufficiently large $N_0$. Each block uses at most $\lambda_+/N_0$ total probability. Each coordinate has negative probability $3/8$. The private sign can enter an active block's moment only via the product of all five $X$ signs. Thus every moment through order four is common, even for products involving several blocks. The design uses rare active blocks and can have large atoms.

The full table determines each block's activation count $L$ and its local table. Write $F_1,F_2$ for the two flags. Exactly the active rows have $F_1F_2=-1$, so $L=(N-\sum F_1F_2)/2$. On inactive rows all seven coordinates agree. Their common signed sum is $B=(\sum F_1+\sum F_2)/2$. The active singles are $(\sum F_1-\sum F_2)/2$ for $Z$ and $\sum X_i-B$ for each $X_i$. The active pair sums are $\sum F_1 X_i-(N-L)$ and $\sum X_iX_j-(N-L)$.

Conversely the event counts and these local tables reconstruct the full table. For coordinates $x,y$ in different blocks, or in a block and the fillers, $xy=x+y-1$ except on the global all-negative event, where one adds four. Within a block the inactive contributions are determined by the event counts. Conditional on activation counts the remaining event counts have a law independent of the private signs and local tables. Given the activation counts the local tables are independent across blocks under the product prior. Consequently the posterior private signs given the full table are independent, with each posterior depending only on its own activation count and local table.

## Separating the two experiments

Consider signs in a fixed group $g$. Write $b_j=\mathbb E[\theta_{gj}\mid T_N]$. Under a fair prior, conditional on $L_j=\ell$, the mean of $|b_j|$ is exactly $a_\ell$ by summing the absolute difference of the two local likelihoods divided by two. Conditional independence gives

$$
\frac1M\sum_j |b_j|=\frac1M\sum_j a_{L_j}+o_{\mathbb P}(1).
$$

Whenever $Np_g\to\lambda<\infty$, one activation count converges to a Poisson variable of mean $\lambda$ and any two distinct counts converge jointly to independent such variables. Indeed their joint probability generating function is $(1+p_g(s-1)+p_g(t-1))^N$. The mean of the bounded average on the right converges to $A(\lambda)$, and its variance tends to zero by exchangeability and the two-count limit. If $Np_g\to\infty$, each $L_j$ diverges in probability and the average tends to zero by its expectation. These arguments use fixed row counts throughout.

At size $N_g$ the average absolute posterior mean tends to $A_*$. At size $N_{1-g}$ it is at most $A_*-\gamma+o_{\mathbb P}(1)$. For a varying ratio take subsequences on which $N_1/N_0$ converges in $[1+\eta,\infty]$ and apply the two limits just proved.

For any rule estimating the group signs by $\widehat\theta_j\in\{-1,1\}$ from the source table, condition on that table and the rule's independent randomness. The average score $M^{-1}\sum_j\theta_{gj}\widehat\theta_j$ has conditional mean at most $M^{-1}\sum_j |b_j|$ and conditional variance at most $1/M$. Taking the signs of the posterior means attains the conditional mean bound. On a genuine size-$N_g$ table this rule exceeds score $A_*-\gamma/2$ with probability tending to one. After **any** simulation from the other size its probability of exceeding that threshold tends to zero, uniformly over simulators. The threshold event involves both the true parameter and the output table. The total variation between their joint laws equals the prior average of the conditional total variations, which proves the proposition.

## Interpretation for prediction

For a request known to come from a specified active group, sample a block uniformly there and reveal its identity and the first four $X$ signs of a fresh active row. Their law is independent of the private bit. The conditional mean of $X_5$ given the table is $b_j\prod_{i=1}^4X_i/2$. The best expected hit rate is $1/2+\mathbb E|b_j|/4$, so each direction also has an ordinary prediction task with a limiting advantage at least $\gamma/4$ for its preferred sample size. These requests condition on activation and reveal a block identity. The proposition supplies no such advantage for the uniformly sampled coordinates of [the main manuscript](feedback.tex).
