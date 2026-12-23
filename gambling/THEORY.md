# Which scores are utilities of optimal bets?

Research note · 22 December 2026

## Model

Let $`P`$ be the open simplex on $`n\ge2`$ states. Scores are finite rewards. Write $`H(p)=p\cdot S(p)`$ and assume $`p\cdot S(q)<H(p)`$ whenever $`p\ne q`$. Then $`H`$ is convex as the supremum of linear forms and strictly convex because equality on a chord would make the report at an interior point optimal at both ends. It is continuous on $`P`$. We require exact scores, including their state-dependent constants.

A representation uses fixed prices $`r\in P`$, wealth $`W`$, and a finite increasing concave utility $`U`$ on a common real interval $`I`$. At every $`p`$ there must be an optimizer $`x`$ of $`\sum p_i U(x_i)`$ over $`I^n`$ with $`r\cdot x=W`$ such that $`U(x_i)=S_i(p)`$. We allow selection among ties. Here increasing can even mean nondecreasing. Nothing requires existence of an optimizer for beliefs with zeros.

## 1. Automatic regularity of the utility

**Lemma.** We may restrict the model to an open interval on which $`U`$ is strictly increasing and continuously differentiable with positive derivative, without changing any selected portfolio. After this restriction every feasible coordinate lies in the differentiable, positive-slope region.

**Proof.** Wealth $`W`$ must be interior or the only feasible vector is constant. A flat tail containing $`W`$ would attain the global maximum in every state, forcing every selected score to be constant. Thus $`U`$ increases strictly near $`W`$. No optimal portfolio can use a point strictly inside a flat tail, since some coordinate lies below the tail and can receive a transfer.

For any optimal portfolio, the value as a function of the budget is concave and finite near $`W`$. Use finiteness at $`W`$ itself. An infinite value at any other budget would yield infinite value at $`W`$ by mixing with a fixed constant portfolio on the opposite side. Take a finite supporting slope $`\mu`$ at $`W`$. Varying one coordinate at a time shows $`\mu r_i/p_i`$ is a supergradient of $`U`$ at $`x_i`$. At least one coordinate is at or below $`W`$ with room to increase, so $`\mu>0`$.

At **any** feasible vector admitting positive finite supporting slopes $`g_i`$, the positive weights $`w_i=r_i/g_i`$ support that portfolio as an optimum. If one slope admits two positive choices, vary just that weight between its two values. The portfolio maximizes both linear objectives and their midpoint. The selected score at the normalized midpoint must therefore also maximize both endpoints. This violates strict propriety since the normalized beliefs differ. Thus no selected coordinate can be an included endpoint (a supporting slope there can be varied outward), a kink, or the start of a flat tail.

Any feasible interior vector with strictly positive supporting slopes is consequently smooth there. If the domain includes a feasible interior point in a flat tail, move linearly from the constant vector until first reaching the start of the tail. A positive left derivative there contradicts the two-slope argument. If the left derivative is zero, the following restriction suffices instead. Restrict to the open interval below the tail, retaining every selected point. On that interval all feasible coordinates have positive supports and the two-slope argument applies. Project the open budget slice onto each axis. These open intervals contain $`W`$, hence their union is an open interval. Restrict to that union. A differentiable concave function there has continuous derivative. $`\square`$

Throughout, feasible ranges refer to this reduced model. A smoothly saturating utility can have additional unselected feasible wealth above saturation in its original domain.

## 2. Exact test without score regularity

Set $`J`$ equal to the interior of the convex hull of all scalar scores. Require all observed scores to belong to $`J`$.

**Range fact.** In the reduced model $`J`$ is exactly the utility image of the feasible wealth range. Every interior feasible score vector $`s`$ has a supporting belief $`p`$ by the lemma. For small $`\epsilon>0`$ the selected scores at normalized $`p\pm\epsilon e_i`$ have coordinate $`i`$ respectively at least and at most $`s_i`$. This follows by subtracting the optimality inequalities at the perturbed and original weights. Thus even coordinates inside an unselected face are bracketed. The reverse inclusion follows from openness and the interval property.

**Theorem A.** A representation exists exactly when the range requirement holds and the following tests succeed.

1. $`H`$ attains its minimum at some $`r\in P`$. Write $`c=H(r)`$.
2. There is a continuous nondecreasing real function $`h`$ on $`J`$ satisfying, for every report and pair,

```math
h(S_i(p))-h(S_j(p))=\log\frac{p_i r_j}{p_j r_i}.
```

3. With $`F(s)=\int_c^s \exp(h(t))\,dt`$, require $`\sum_i r_i F(S_i(p))=0`$ for all reports.

Here $`c\in J`$ by convexity. The recovered utility is $`F^{-1}`$ on $`F(J)`$ with budget zero, and wealth may be rescaled and translated.

**Proof.** Jensen at $`r`$ gives $`H(r)=U(W)`$, a lower bound for every belief by constant investment. Strict convexity identifies $`r`$ uniquely even when constant investment is unselected. Take $`F=U^{-1}-W`$ and $`h=\log F'`$. The first-order conditions give test 2 and feasibility gives test 3. Conversely the reconstructed inverse is increasing and convex. Test 2 gives $`p_i/F'(S_i)=\mu r_i`$ for a common positive multiplier. The supporting lines of the concave utility certify optimality against every feasible alternative. Test 3 ensures feasibility. This also proves completeness of the parametrization. $`\square`$

**A test using only the score data.** Make a graph with scalar scores as vertices and directed edges from $`S_j`$ to $`S_i`$ labelled by the right side of test 2. Include parallel edges. Every finite closed walk must have zero sum. When this holds, path sums from one base per component give all solutions on the vertices up to a constant per component. Retain precisely choices admitting continuous nondecreasing interpolation on $`J`$ and passing test 3. This is an exact infinite criterion, with no claim of a finite decision procedure. Omitting the integral test across jumps would require a separate argument.

## 3. Recovering the full surface and identifying the utility

Define the observable set

```math
M=\{s\in J^n:\ q\cdot s\le H(q)\ (\forall q\in P),\quad p\cdot s=H(p)\text{ for some }p\in P\}.
```

**Lemma.** In a representation $`M`$ equals the full surface $`\sum_i r_i F(s_i)=0`$ in $`J^n`$.

Every point of that surface has a positive supporting belief. For a point strictly below budget interpolate toward a common wealth strictly above both zero and all its coordinates in $`F(J)`$ until hitting budget. For a point above budget interpolate toward a common wealth below both zero and its minimum. At the resulting budget point the supporting positive belief strictly separates the original point. This proves both exclusions.

**Theorem B.** For $`n\ge3`$, the exact score identifies the inverse utility on $`J`$ up to positive affine change. The same holds for $`n=2`$ with unequal prices.

**Proof.** Center two inverse utilities $`F,G`$ at $`c`$. Put $`L=F(J)`$ and $`f=G\circ F^{-1}`$. On the open slice $`r\cdot x=0`$ in $`L^n`$, also $`\sum r_i f(x_i)=0`$. Differentiating along pair transfers gives $`f'(x_i)=f'(x_j)`$. For three or more states vary $`x_i`$ slightly while holding $`x_j`$ fixed and compensating in a third coordinate. Thus $`f'`$ is locally constant at every attainable scalar, hence constant on $`L`$ by the range fact.

For two states order the prices so $`k=r_1/r_2<1`$. Every attainable wealth $`x`$ can occupy the cheaper state. Indeed if it occupies the dearer one then $`-x/k\in L`$, hence $`-kx\in L`$ by convexity. Consequently $`f(-kx)=-kf(x)`$ throughout $`L`$. Iteration and differentiability at zero give $`f(x)=f'(0)x`$. $`\square`$

**Constructive recovery.** For unequal binary prices let $`T(s)`$ be the second coordinate of the point in $`M`$ with first coordinate $`s`$. With $`F'(c)=1`$,

```math
F(s)=\lim_{m\to\infty}\frac{T^m(s)-c}{(-k)^m}.
```

This follows by applying $`F^{-1}`$ at $`(-k)^mF(s)`$. For $`n\ge3`$ use the graph above on **all** of $`M`$, labelling each point by its active belief (unique by strict convexity). Every component contains a neighborhood of each of its vertices by the same third-coordinate transfer. Hence there is one component on $`J`$. Path sums from $`c`$ recover $`h-h(c)`$, then integration recovers $`F`$. These constructions assume representability and can be verified by Theorem A.

## 4. Equal binary prices

**Theorem C.** For two states with equal prices, representability is equivalent to $`H(p)=H(1-p)`$, identifying $`p`$ with its first coordinate. No continuity of the selected scores is required.

Necessity follows by swapping states. For sufficiency let $`d`$ range over the union of the subgradients of $`H`$ on $`(0,1)`$. This is an open interval symmetric about zero by strict convexity, the one-sided derivative limits and symmetry. Each $`d`$ supports a unique $`p=p(d)`$. The map is continuous nondecreasing, with $`p(-d)=1-p(d)`$, by monotonicity, closedness of the subgradient graph and local bracketing by nearby slopes. Define

```math
a(d)=H(p(d))+(1-p(d))d.
```

The other coordinate is $`a(-d)=a(d)-d`$. The envelope derivative $`a'(d)=1-p(d)>0`$ follows by bounding increments using the two minimizers of $`H(t)+(1-t)d`$. All selected scores occur this way because their difference is a supporting slope. Put

```math
h(a(d))=\tfrac12\log\frac{p(d)}{1-p(d)}.
```

This is continuous nondecreasing and gives the required log odds. Since $`a(0)=c`$, differentiation shows $`F(a(d))+F(a(-d))=0`$ for the primitive in Theorem A. This proves the claim directly.

All alternative centered inverses have the form $`f\circ F`$ for increasing odd continuously differentiable $`f`$ on $`L`$ with positive derivative and convex composition. This follows from the full surface and suffices by the budget and the equality of derivatives at opposite wealths. For the binary log score $`S_i=\log(2p_i)`$ take $`F=e^s-1`$ on $`s<\log 2`$ and $`f(x)=x+\epsilon x^3`$. For $`0<\epsilon<1/6`$ the second derivative of the composition is $`(1+x)[1+3\epsilon x^2+6\epsilon x(1+x)]>0`$ on $`(-1,1)`$. Thus the freedom is genuine.

**Brier obstruction.** For $`n\ge3`$, $`S_i=2p_i-\sum_j p_j^2`$ has scalar range $`(-1,1)`$. As the first probability tends to zero and the others equalize, the first two scores tend to $`\mp1/(n-1)`$ respectively. Continuity of $`h`$ contradicts diverging log odds. This excludes even nonsmooth utilities and arbitrary tie selection in our model. The binary case follows from Theorem C.

## 5. Finite scores on the closed simplex with compact wealth

Here require a compact common wealth interval and continuous strictly increasing concave utility on it. Given a strictly proper finite score on the closed simplex, apply the interior test first. For a candidate inverse from that test write $`J=(a,b)`$ and $`L=F(J)=(l,u)`$.

**Extension criterion.** There is a compact representation exactly when some candidate has all four endpoints finite, every boundary score coordinate in $`[a,b]`$, and every boundary report satisfies the budget using the continuous extension of $`F`$ to $`[a,b]`$.

For necessity, the open budget slice is dense in the compact slice by mixing with the constant portfolio. Its coordinate projections thus have closures equal to the compact projections. The range fact gives the four finite endpoints and the claimed budget identity after centering.

For sufficiency use the extended inverse on $`[a,b]`$. It is strictly increasing even at the endpoints by interior strict increase and continuity. Interior optima remain optimal on the compact slice by density. Its value function is continuous in beliefs because the utility vectors are bounded. At a boundary belief $`p`$, let $`p_t=(1-t)p+tr`$ for $`0<t<1`$. Convexity gives $`\limsup H(p_t)\le H(p)`$, and the supporting score at $`p`$ gives the reverse lower bound. Thus the compact value equals $`H`$ also on the boundary. The specified scores are feasible there and attain that value. This argument permits ties and imposes no continuity on boundary selections.

The criterion concerns finite scores. A logarithmic score taking minus infinity on impossible events requires a separate convention.
