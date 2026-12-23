# Ordinalization and cumulative Bregman regret

Research note · Christopher D. Long research program · 23 December 2026

We minimize losses. The [gambling note](../gambling/THEORY.md) maximizes rewards, so its score is the negative of ours. Results concern finite real losses on the open simplex unless otherwise specified. The [audit](AUDIT.md) separates classical constructions and the deductions below.

## 1. A recognition theorem using only neighboring outcomes

For $`m+1`$ ordered categories let $`u_k=P(Y\le k)`$ and $`v_k=Q(Y\le k)`$. The open simplex becomes $`0<v_1<\cdots<v_m<1`$. Write $`z_k(y)=1_{\{y\le k\}}`$. A ranked loss sums binary losses at these cuts, including any positive weights in the summands.

**Theorem 1.** A strictly proper loss $`L`$ is a sum of strictly proper cut losses, up to outcome constants, if and only if

```math
L(v,k+1)-L(v,k)=g_k(v_k)
```

for every $`k`$. No differentiability, continuity or unique supporting slope is required. Each $`g_k`$ is strictly increasing. The corresponding convex generators are unique modulo affine terms when only regret is fixed.

**Proof.** Only cut $`k`$ changes its observed bit between the two outcomes. Conversely put $`\Phi(u)=-E_u L(u,Y)`$. Telescoping gives

```math
-E_u L(v,Y)=-L(v,m+1)+\sum_k u_k g_k(v_k).
```

This supports the strictly convex supremum $`\Phi`$ at $`v`$. On any coordinate line, the two supporting inequalities squeeze the secant slope between the selected endpoint slopes. Equality at different endpoints would contradict strict propriety. Any two interior scalar values fit on such a line by choosing the other cuts outside their interval. Hence each $`g_k`$ increases strictly. Summing the secant bounds on partitions proves that all increments along this line are integrals of $`g_k`$, including at jumps. Set $`\phi_k(t)=\int_{1/2}^t g_k(s)\,ds`$. Then $`\Phi-\sum\phi_k`$ is locally constant by small rectangular moves, hence constant on the connected domain. Substitution gives, up to a common constant,

```math
L(v,y)=\sum_k[-\phi_k(v_k)+(v_k-z_k(y))g_k(v_k)].
```

Here $`g_k(t)\in\partial\phi_k(t)`$. Each summand is strictly proper by strict convexity. Two losses with identical regret differ by outcome constants since expected differences between any two reports agree under every interior truth. Thus the slopes differ by constants and their primitives by affine terms. This proves the claim.

The regret $`D(u,v)=E_u[L(v,Y)-L(u,Y)]`$ is therefore

```math
D(u,v)=\sum_k B_k(u_k,v_k),\qquad
B_k(a,b)=\phi_k(a)-\phi_k(b)-(a-b)g_k(b).
```

Regret commutes with summation over cuts by linearity of expectation. Conversely if the regret has this form the loss differs from the displayed construction only by outcome constants. Each kernel is observable by varying one cut between truth and report and keeping all other cuts identical. For a twice continuously differentiable potential, diagonality of its Hessian in cumulative coordinates is equivalent to separability by connectedness of each coordinate slice. The selected slopes are then unique.

## 2. Which symmetries survive?

Three involutions on cut kernels clarify the ambiguity of “symmetric”. All formulas refer to regret. They ignore outcome offsets.

* Complement $`C`$ replaces $`B_k(a,b)`$ by $`B_k(1-a,1-b)`$.
* Index reflection $`I`$ replaces $`k`$ by $`m+1-k`$.
* Exchange $`E`$ interchanges truth and forecast.

They commute and square to the identity. Reversing the actual category order is $`IC`$. Averaging with any involution is an idempotent projection and the projections commute. Complementing a cut uses $`\phi(1-t)`$ with slope $`-g(1-t)`$. Thus complement averaging is realized by averaging binary losses with their relabelings. A full binary Brier or log loss already counts its complementary event. Repeating it and adding doubles it.

**Exact reversal test.** Order invariance is equivalent to $`B_k(a,b)=B_{m+1-k}(1-a,1-b)`$ for every cut and all interior $`a,b`$, by isolation of a cut. Equivalently the generators agree after reflection modulo affine terms, with the corresponding slope shifts also required at kinks. Indeed identical kernels imply equality of the generators modulo affine functions by fixing the second argument. For a common nonzero complement-symmetric kernel with positive weights this means precisely palindromic weights.

**Exchange rigidity.** Exchange averaging gives a proper-score regret on the same simplex exactly when every cut kernel is quadratic $`c_k(a-b)^2`$, $`c_k>0`$. In particular the average of a divergence and its transpose need not be a regret.

To prove this, restrict to a line changing one cut. For every score regret the difference between two fixed reports is affine in truth. For a symmetric zero-diagonal regret $`A`$ on an interval, centering at $`o`$ gives $`A(a,b)-A(a,o)-A(o,b)`$ separately affine, zero when either argument is $`o`$, hence $`\lambda(a-o)(b-o)`$. The diagonal forces $`A(a,b)=-\lambda(a-b)^2/2`$. But the averaged kernel is $`(a-b)(g_k(a)-g_k(b))/2`$. Its being quadratic forces $`g_k`$ affine on the line, hence globally by overlapping intervals. The converse is immediate. This proof also excludes nonseparable scoring rules as a possible realization of a nonquadratic exchange average.

## 3. Brier, log and the two tails

With unit weights, $`\phi(t)=t^2`$ gives RPS after adding outcome constants. Its regret is squared Euclidean distance in cumulative coordinates. The one-sided generator $`t\log t`$ gives the binary loss $`b-z\log b`$ up to an outcome term and regret

```math
d_+(a,b)=a\log(a/b)-a+b.
```

Adding its complement cancels the linear corrections and gives Bernoulli KL. The paired generator is $`t\log t+(1-t)\log(1-t)`$. The score is ranked log loss up to constants. Adding the transpose of the paired regret gives cumulative Jeffreys divergence, with summands $`(a-b)(\mathrm{logit}\,a-\mathrm{logit}\,b)`$. By Section 2 this last divergence is not a score regret. Complement pairing and argument exchange have different consequences.

**Intersection with cumulative f-divergences.** Suppose each kernel also has the form $`b f_k(a/b)+(1-b) f_k((1-a)/(1-b))`$ with convex finite $`f_k`$ on positive arguments and $`f_k(1)=0`$. For twice continuously differentiable generators and twice continuously differentiable $`f_k`$, the only possibilities are positive multiples of Bernoulli KL cut by cut, a smooth instance of the intersection theorem of Jiao et al. This follows directly by differentiating twice in $`a`$ at $`a=b`$, giving $`\phi_k''(b)=f_k''(1)/[b(1-b)]`$. Integrate twice. The converse uses $`f(t)=t\log t`$. This statement concerns cutwise divergences, not ordinary categorical f-divergences.

## 4. Coherence across arbitrary grids

Suppose each finite ordered grid $`x_1<\cdots<x_n`$ in the real line has a separable regret with kernels defined for interior cumulative probabilities. Require unchanged regret when a zero-mass category is inserted in an interior gap of both distributions. Evaluate the formula at the resulting repeated interior cut. No endpoint extension is needed.

**Theorem 2.** Exactly the coherent families have gap kernels $`B_{s,t}`$ depending only on the adjacent locations and satisfying

```math
B_{s,t}=B_{s,r}+B_{r,t}\qquad(s\lt r\lt t),
```

provided grids with different outer endpoints are also compatible under adjoining empty extreme categories with zero contribution at the new common cut. If the family is translation invariant, necessarily $`B_{s,t}=(t-s)B_{0,1}`$, without any location smoothness.

**Proof.** Start with the two points $`s,t`$ and add outer points with zero probability to see the same kernel in a larger grid by isolating the gap. More explicitly, for an insertion in any grid, isolating each old cut shows unchanged kernels on unsplit gaps and additivity on the split one. For an extreme insertion the same argument uses the stipulated zero term at $`(0,0)`$ or $`(1,1)`$. Thus the kernel of any gap is obtained by growing its two-point grid outward. Conversely these identities preserve every insertion. For a fixed pair of probabilities the translation-invariant gap value is nonnegative and additive in positive length, hence monotone and linear by rational approximation. Apply this pointwise. $`\square`$

Thus on equally spaced integer labels unit cut sums arise naturally. Inserting an empty intermediate label while retaining old locations requires partitioning a gap weight. Giving every new gap unit weight generally changes the regret. Invariance under **all** strictly increasing coordinate changes together with insertion coherence would force a single constant kernel equal to twice itself, contradicting strictness. Pure ranks and metric spacing encode different requirements.

## 5. Continuous distributions and goodness of fit

On a bounded interval $`[A,B]`$ integrate a common binary proper loss against a finite positive measure $`\mu`$ with full support. Assume Borel measurability, integrability of the losses used, and strict binary propriety including the endpoint comparisons used. For log loss take the usual infinite penalty at an impossible observation and allow infinite expected loss with finite truthful risk. Tonelli for nonnegative losses or Fubini under absolute integrability gives

```math
D(F,G)=\int B_\phi(F(t),G(t))\,d\mu(t).
```

Distinct CDFs differ on a right interval by right continuity, hence strictness. For step CDFs and Lebesgue measure this is exactly Theorem 2. For a general measure the gap weight is $`\mu([s,t))`$. Conversely any interval missing from the support permits indistinguishable distinct point masses inside it. On an unbounded line check integrability separately, especially for one-sided losses with nonzero constant tails.

For a fixed forecast $`G`$ and empirical CDF $`F_n`$, the average excess over forecasting $`F_n`$ is exactly this divergence at $`(F_n,G)`$ by empirical expectation. Brier with a fixed reference measure $`dF_0`$ gives the Cramér–von Mises discrepancy at forecast $`F_0`$ up to the sample-size factor. Replacing the weight by the candidate forecast's own measure throughout an optimization changes the scoring problem.

**A limitation on distribution-free calibration.** Assume a common binary closed-interval loss with bounded continuous concave Bayes risk $`h`$ and finite truthful risk, and fixed finite full-support $`\mu`$. For each fixed $`n\ge1`$, the law of $`D(F_n,F)`$ under iid sampling cannot be the same for every continuous null $`F`$ on the interval.

Indeed its mean is the integral of

```math
h(F(t))-E\,h(\mathrm{Bin}(n,F(t))/n)
```

by the empirical identity. This bounded continuous gap is zero at the endpoints and strictly positive inside by strict concavity. A uniform null on the full interval gives positive mean. Uniform nulls on shrinking subintervals around a nonatom of $`\mu`$ give means tending to zero. Even restricting to full-support nulls works by mixing in a vanishing uniform component and using dominated convergence. A null-specific probability integral transform avoids this fixed-measure obstruction.

## 6. Complete-market impossibility, including outcome shifts

**Theorem 3.** For three or more categories no strictly proper loss satisfying even the first neighboring contrast condition $`L(v,2)-L(v,1)=g(v_1)`$ can be represented, even up to positive scaling and arbitrary outcome constants, by maximizing a common nondecreasing concave utility with one fixed budget in a complete market at positive prices. Here $`v_1=q_1`$. This also rules out representing the regret. No smoothness, interior optimum or uniqueness assumption is needed.

**Proof.** Let $`S=-L`$ after any allowed rescaling and offsets. At an optimum, $`q_i/r_i>q_j/r_j`$ forces $`S_i\ge S_j`$. Otherwise replacing the two wealths by their common price-weighted mean weakly raises their price-weighted utility by concavity. It strictly raises belief-weighted utility since the larger relative belief currently receives the lower utility. This uses only a common interval and feasibility of the replacement.

Fix any $`0<q_1<r_1/(r_1+r_2)`$. By varying $`q_2`$ on opposite sides of $`q_1r_2/r_1`$ and distributing the remaining mass positively, the order of the two relative beliefs reverses. Their reward difference is independent of $`q_2`$, so must vanish. This happens throughout a nonempty interval of $`q_1`$. The first contrast must be strictly increasing there by the coordinate-line argument of Theorem 1, a contradiction. Equality of regrets would only add state constants and therefore cannot help. $`\square`$

**What separate accounts realize.** For a common symmetric strictly proper binary loss, the equal-price binary theorem in the [companion note](../gambling/THEORY.md) realizes its negative on each threshold. Use one separately funded binary account per cut, no transfers between accounts, and add realized utilities with positive weights. Under a single belief the independently optimal cut reports are automatically monotone. This realizes the ranked reward. Fungible wealth and utility of the aggregate would be a different model. Complete self-financing trees with terminal utility reduce to the single budget by backward conditional pricing.

### Quantitative corollary

For fixed prices let $`\rho=r_1/(r_1+r_2)`$. If a single-budget optimal reward approximates the target reward $`-L`$ plus any outcome constants with uniform error at most $`\epsilon`$ per coordinate over interior reports, then

```math
4\epsilon\ \ge\ \sup_{0\lt a\lt b\lt \rho}[g(b)-g(a)].
```

Indeed each reversal pair traps the shifted target contrast between $`-2\epsilon`$ and $`2\epsilon`$. Subtract at two first-cut levels. For unit RPS this gives $`\epsilon\ge\rho/2`$. For ranked log loss the right side diverges for every positive price vector. No bounded uniform error is possible even if the approximating market chooses its own prices and the offsets are free. These statements fix the scale of the target.

There is a price-independent RPS bound as well. For any interior cut $`k`$ with $`2\le k\le m-1`$, at **every** fixed $`v_k\in(0,1)`$ the probability of category $`k`$ can be made arbitrarily small within the left block and that of $`k+1`$ arbitrarily small within the right block, independently. Thus the same argument on that cut gives $`\epsilon\ge1/2`$ for unit RPS on at least four categories. No corresponding price-independent claim for three categories is needed here.
