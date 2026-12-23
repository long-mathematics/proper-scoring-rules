# All-subranges scoring and the survival of strict propriety

Research note · 23 December 2026 · [Historical motivation](../history/june-2019/) · [Audit and prior work](AUDIT.md)

We score whether an observation lies in an interval using its forecast probability. This is distinct from scoring a prediction interval by its width and coverage. Losses are minimized.

## 1. Events and the two exterior cuts

On $`[0,1]`$ use interior cut coordinates $`T=[0,1)`$ and one extra symbol $`\ast`$ representing either exterior cut. A cut at 0 **inside** $`T`$ observes the atom at 0. The left exterior cut precedes that atom. For $`s<t`$ in $`T`$ score $`(s,t]`$. An edge from $`\ast`$ to $`t`$ scores $`[0,t]`$ or its complement $`(t,1]`$. Retain the choice of tail when computing asymmetric losses. For zero tests both choices agree. The full and empty events contribute zero regret. Loops can be omitted.

Let $`M`$ be any finite positive measure of edges, counting each instance once. It may be atomic or singular. Assume measurable binary losses strictly proper on the closed probability interval with expectations that can be integrated and finite integrated truthful risk. Bounded continuous losses qualify, as does nonnegative binary log loss allowing infinite penalties and the usual zero-mass convention. Use positive weights absorbed into $`M`$. For truth $`P`$, report $`Q`$, and event $`A_e`$, regret equals

```math
D_M(P,Q)=\int d_e(P(A_e),Q(A_e))\,dM(e)
```

by linearity and Tonelli or integrability, where $`d_e`$ is the corresponding binary regret. A Bregman binary loss gives precisely an integrated binary Bregman divergence. Write $`h(t)=F_P(t)-F_Q(t)`$ on $`T`$, $`h(*)=0`$. The event probability discrepancy is up to sign $`h(t)-h(s)`$. Thus zero regret is equivalent to equality at almost every sampled pair. Brier regret is the integral of the squared difference.

## 2. A finite-witness characterization

Let $`\mathcal A`$ consist of finite unions of half-open intervals $`[a,b)`$ with $`0\le a<b\le1`$, including $`T`$ itself. Write $`c_M(A)`$ for the mass of edges having exactly one endpoint in $`A`$. The exterior vertex is always outside.

**Theorem 1.** The following are equivalent.

1. The score is strictly proper on all Borel probability laws on $`[0,1]`$.
2. It is strictly proper on finitely supported laws.
3. Every nonempty $`A\in\mathcal A`$ satisfies $`c_M(A)>0`$.

In fact any failure is witnessed by two equally weighted finite empirical laws with disjoint alternating supports.

**Proof.** If the cut of $`A=\bigcup_{j=1}^r[a_j,b_j)`$ has mass zero, merge touching pieces and put equal masses $`1/r`$ at the $`a_j`$ for $`P`$ and at the $`b_j`$ for $`Q`$. Then $`h=1_A/r`$ on $`T`$. This proves 2 implies 3. The implication 1 to 2 is immediate.

Conversely if strictness fails, take the resulting nonzero right-continuous $`h`$ of bounded variation. Interchange the laws if necessary so $`h`$ is positive on some nondegenerate interval. For almost every positive level $`u`$, the set $`\{h>u\}`$ agrees with a member of $`\mathcal A`$ up to a null set for the sum $`\nu`$ of Lebesgue measure and the two endpoint marginals restricted to $`T`$. This last qualification matters for singular edge measures.

To see this, sample $`h`$ on nested dyadic grids in $`T`$. The number of changes of the bit $`1_{\{h>u\}}`$ along a grid is nondecreasing under refinement. Its integral over positive levels is bounded by the variation of $`h`$, by integrating each neighboring bit difference. Hence for almost every $`u`$ the bit on the dense union has finitely many changes. Its right limits define a right-continuous step function with finitely many pieces (a value confined to one grid point is discarded). Right continuity of $`h`$ gives agreement everywhere except possibly at $`h=u`$. For all but countably many levels that equality set has $`\nu`$-mass zero. This proves the assertion.

Choose such a level low enough that the superlevel set contains an interval. The step representative is nonempty and excludes $`\ast`$. Its cut mass vanishes because $`h`$ agrees across almost every edge and replacing endpoint-null sets changes no comparisons. This contradicts 3. $`\square`$

**Scope.** This is a test over arbitrary real breakpoints, not a finite algorithm or a claim that rational breakpoints suffice. For a restricted class the exact criterion is absence of a nonzero difference of two admissible CDFs constant across almost every edge. The step witness need not belong to that class. In finite categories one obtains the usual connectivity criterion after identifying the two exterior cuts. Each interior coordinate is free up to small perturbations of a positive law.

## 3. What uniform all-subranges scoring converges to

For $`K`$ categories take cuts $`0,\ldots,K`$ and write $`h_0=h_K=0`$, $`h_i=\sum_{j\le i}(p_j-q_j)`$. All contiguous nonempty blocks correspond to pairs $`i<j`$. Brier regret is

```math
\sum_{0\le i\lt j\le K}(h_j-h_i)^2
=(K+1)\sum_i h_i^2-(\sum_i h_i)^2.
```

Expand the squares. Use normalization $`K^{-2}`$ throughout. Averaging over blocks instead multiplies the limit by two. Place interior cuts at $`i/K`$, binning both laws with ties to the left. For each fixed pair of laws the interior sum converges by Riemann integration to

```math
D_0=\int_{0\lt s\lt t\lt 1}(h(t)-h(s))^2\,ds\,dt
=\int_0^1 h^2-(\int_0^1 h)^2.
```

The two exterior rows contribute only $`O(1/K)`$. The same Riemann argument applies to bounded continuous binary losses and their regrets because monotone CDFs have only countably many discontinuities. For a single observation include its step CDF.

**Exact defect.** For any admissible strictly proper binary loss in the continuum construction with Lebesgue pair weights, equality means $`h`$ constant almost everywhere by Fubini. Right continuity makes this pointwise on $`T`$. Hence the entire ambiguity is

```math
P-Q=c(\delta_0-\delta_1).
```

The limit remains proper. It is strict precisely on classes containing no such distinct pair. Fixing either endpoint mass suffices, including atomless laws. On a circle the two endpoints represent the same point. On the real line with a full-support finite product measure on finite cuts the constant must vanish by the CDF limits at infinity. Full support works because a discrepancy between two cuts persists on right neighborhoods.

**Ordinal distance can still fail.** Two point masses separated by $`d`$ give Brier regret $`d(1-d)`$. Moving the wrong forecast farther beyond half the domain reduces the loss. This is a separate issue from uniqueness of the truthful distribution. The centered formula has Watson's geometry with Lebesgue weighting. A null-CDF weighting or a shortest-arc distance is a different convention.

### Sampling convergence and unbounded log loss

For any fixed finite cut-pair measure, round each ordinary cut to a grid point on its right converging to it, leaving $`\ast`$ unchanged. One can use $`\lceil Kt\rceil/K`$, treating 1 as the actual right boundary with CDF 1. Use consistent tail choices and the same binary loss for each sampled event. Right continuity and dominated convergence prove convergence for bounded continuous losses. Ordinary weak convergence of sampling measures alone can fail at atoms. For instance thresholds just below an interior point miss an atom that the limiting threshold includes.

For log regret, if $`\mathrm{KL}(P\Vert Q)<\infty`$, the same convergence holds. For events converging in indicator pointwise, both probabilities converge. At a common vanishing tail, Jensen bounds $`p\log(p/q)`$ above by the integral of $`f\log f`$ on that event for $`f=dP/dQ`$, and below by $`-q/e`$. The integral tends to zero by absolute integrability, with the complement treated identically. Interior terms converge by continuity. Data processing bounds each binary KL by the full KL, giving domination. On the uniform mesh, Riemann convergence follows at all cut pairs avoiding atoms by the same argument. The exterior terms are uniformly bounded in regret. Truthful binary entropy is bounded, giving expected loss convergence too. No general finite convergence claim for singular log comparisons is intended.

### Keeping boundary information

Give each exterior row weight $`b_K`$ before normalization, each interior pair weight one. If $`b_K/K\to\beta<\infty`$, Brier regret converges to

```math
D_\beta=D_0+2\beta\int h^2.
```

For other losses add $`\beta`$ times each of the two integrated tail regrets. These statements use the preceding convergence hypotheses. For $`\beta>0`$ strictness returns. If $`b_K/K`$ diverges the normalized Brier regret diverges for distinct fixed laws. For the two endpoint masses finite Brier regret is exactly $`2b_K(K-1)/K^2`$. Thus linear growth is the critical scale for this normalization. Multiplying every pair by the same factor cannot alter the relative boundary weight.

Even a single positive-mass edge joining $`\ast`$ to one ordinary cut suffices if the interior part already forces constancy. In contrast, an anchor cannot repair every interior sampling scheme. Theorem 1 tests the remaining components. For point masses the repaired Brier discrepancy is $`d(1+2\beta-d)`$, increasing on the full unit interval exactly for $`\beta\ge1/2`$. This last threshold concerns point forecasts alone.

## 4. Uniform survival along a sequence

Take finite measures $`M_n`$ of uniformly bounded total mass on the same cut space, for instance grid samplers applied to all laws. Write $`E_n`$ for Brier regret and $`W=\int_T|h(t)|\,dt`$, the one-dimensional Wasserstein distance of order one. A grid cannot see inside its bins, so ask for eventual separation of laws a fixed distance apart.

**Theorem 2.** The following uniform separation property, imposed simultaneously at every scale, is equivalent to the cut condition below. For every $`0<\delta\le1`$, the lower limit of $`\inf_{W\ge\delta}E_n`$ is positive. The equivalent cut condition is that for every integer $`r\ge1`$ and $`0<a\le1`$,

```math
\liminf_n\inf\{c_{M_n}(A): A\in\mathcal A,\ A\text{ has at most }r\text{ pieces},\ |A|\ge a\}>0.
```

**Proof.** Necessity uses the alternating measures of Theorem 1 with $`s\le r`$ pieces. They give $`W=|A|/s\ge a/r`$ and $`E_n=c_{M_n}(A)/s^2`$.

For sufficiency put $`f=|h|`$ with $`f(*)=0`$. If $`W\ge\delta`$, then for $`0<u<\delta/2`$ the superlevel set has length at least $`\delta/2`$ since $`f\le1`$. The integrated number of changes from the dyadic proof is at most 2 because $`h`$ is a difference of CDFs. Outside a set of levels of length at most $`\delta/4`$, there are at most $`\lceil8/\delta\rceil`$ changes. At least $`\delta/4`$ in level length therefore has representatives with at most $`1+\lceil8/\delta\rceil`$ pieces. Use the endpoint marginals for the current $`n`$. If the indicated cut infimum is $`c_n`$ for these parameters, layer integration and Cauchy–Schwarz give

```math
\delta c_n/4\le\int |f(s)-f(t)|\,dM_n
\le\sqrt{M_n(\text{all edges})E_n}.
```

This is the desired uniform bound. $`\square`$

The same equivalence holds for a fixed binary regret continuous and finite on the closed square and positive off the diagonal. Necessity uses its finite maximum on crossing edges. For sufficiency, a fixed lower bound on the integrated absolute difference and a uniform mass bound force positive mass above a fixed discrepancy, where regret has positive minimum. For binary KL, sufficiency follows from Pinsker. For necessity mix each alternating witness half-and-half with the same law giving positive mass to its finitely many endpoints (take the average of the two witnesses). Their event probability ratios and complement ratios are then bounded by three wherever defined, and $`W`$ is halved. On noncrossing edges the loss difference in expectation is zero.

**Strict but unstable.** Use a full Lebesgue interior triangle and a single anchor at $`t_0\in(0,1)`$. Compare the laws equally supported on $`\{0,t_0+\epsilon\}`$ and $`\{t_0,1\}`$. Their difference of CDFs is $`1/2`$ except on $`[t_0,t_0+\epsilon)`$ in $`T`$, where it vanishes. Thus $`W\to1/2`$ and the anchor sees nothing, while interior Brier regret tends to zero. A diffuse full threshold row avoids this defect since $`D_\beta\ge2\beta W^2`$.

## 5. A singular example where single intervals are insufficient

Connect each $`s\in[0,1)`$ to $`(s+1/2)\bmod 1`$ with uniform starting point and add an anchor at 0. No proper nonempty single half-open interval is invariant almost everywhere under half-turn, since an arc of length $`l\in(0,1)`$ overlaps its translate in length $`\max(0,2l-1)<l`$. The whole interval crosses the anchor. Yet $`[1/8,1/4)\cup[5/8,3/4)`$ has zero cut. Thus comparing only pairs of point masses would miss a failure.

For a random shift on the circle with law $`\lambda`$ independent of the uniform start, the zero condition is $`h(s)=h(s+u\bmod 1)`$ almost everywhere. By Parseval the Brier energy is

```math
\sum_{j\in\mathbb Z}|\widehat h(j)|^2\int |1-e^{2\pi iju}|^2\,d\lambda(u).
```

Only constants survive exactly when no integer $`j\ge1`$ has $`ju\in\mathbb Z`$ almost surely. With one anchor this gives strictness on the interval. If a frequency is missing, subtract the value at the anchor from its cosine to obtain an invisible nonconstant BV function. After scaling this is a CDF difference by taking the signed derivative with its initial atom at 0 and compensating terminal atom at 1, then normalizing its positive and negative parts. Without the anchor the constant ambiguity always remains on the closed interval.
