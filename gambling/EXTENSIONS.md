# Differential tests, geometry, trading and regret

All references to the model and theorems are to [the main note](THEORY.md).

## Differential recognition without solving for utility

Suppose $`n\ge3`$, $`S`$ is $`C^1`$ of rank $`n-1`$, and the target inverse utility is $`C^2`$ with positive derivative. Require the minimum and range conditions in Theorem A, and $`S(r)=c\mathbf1`$. This last condition is necessary because differentiability of $`H=p\cdot S`$ makes its supporting score unique, including at the minimum.

At each belief solve the following linear equations in $`b_i`$ for every pair and simplex tangent $`v`$ (a basis suffices).

```math
b_i\,dS_i[v]-b_j\,dS_j[v]=v_i/p_i-v_j/p_j.
```

There is at most one solution. The image of $`dS`$ is $`p^\perp`$ by propriety and rank. In the homogeneous system take an image vector with coordinate $`i`$ nonzero and $`j`$ zero, compensating in a third coordinate. This kills each unknown.

The test is that solutions exist everywhere, are nonnegative and agree whenever scalar scores agree, even across different states and reports. Indeed the scalar ranges are open intervals by submersion and meet at $`c`$. The solutions vary continuously by local inversion of a nonsingular minor. Local sections of each coordinate show that the common function $`b(s)`$ is continuous on $`J`$. Integrate $`h'=b`$. The pair equations integrate to test 2 by evaluation at $`r`$. Then $`\sum r_iF'(S_i)dS_i`$ is proportional to $`p\cdot dS=0`$, giving test 3 at once. Conversely $`b=(\log F')'`$ works in any such representation. Requiring $`b>0`$ characterizes strictly negative utility curvature within this class.

## Risk tolerance and the local metric

Assume $`U\in C^2`$, $`U'>0>U''`$. Put $`T=-U'/U''`$, $`a_i=r_iT(x_i)`$, $`A=\sum a_i`$, $`z_i=v_i/p_i`$ and $`p_iU'(x_i)=\mu r_i`$. The implicit function theorem applies since the diagonal utility Hessian is negative definite and the constraint has full row rank. Log differentiation and budget balance yield

```math
dx_i=T(x_i)(z_i-\bar z),\qquad d\log\mu=\bar z=\sum a_i z_i/A.
```

Since $`dH=S\cdot dp`$, this gives

```math
D^2H[v,v]=\mu\left(\sum a_i z_i^2-(\sum a_i z_i)^2/A\right).
```

This is positive definite on the tangent space. More directly, on covectors $`u`$ modulo constants the inverse quadratic form is

```math
\frac1\mu\sum_i\frac{p_i^2}{a_i}(u_i-p\cdot u)^2.
```

Indeed for $`u=dS[v]`$ the centered coordinates are $`\mu a_i(z_i-\bar z)/p_i`$. For log utility $`x_i=Wp_i/r_i`$, $`\mu=1/W`$ and the metric is Fisher.

## Sequential trading

Take a finite rooted tree with positive conditional prices summing to one at each node. Use only self-financing trades, a complete market at every node, the same interval at every date, and terminal utility alone. A terminal vector is feasible exactly when its leaf-price mean equals initial wealth, using products of conditional prices. Necessity follows by substitution. For sufficiency assign each internal node its conditional leaf-price mean. These means stay in the interval by convexity and satisfy every budget. Under positive beliefs a globally optimal portfolio is conditionally optimal at every node by replacement.

Thus any number of such periods yields exactly the static class on the leaves. This conclusion changes with intermediate utility. For example allow choice of capital $`z=r\cdot x`$ with linear cost $`z`$ and terminal utility $`2\sqrt{x}`$. Maximizing $`\sum 2p_i\sqrt{x_i}-r\cdot x`$ gives $`x_i=(p_i/r_i)^2`$. With uniform prices the realized net utility divided by $`n`$ is exactly the multinomial Brier reward. This is a special case of the quasilinear framework of Jose, Nau and Winkler. It explains the importance of specifying the budget.

## An intrinsic regret test

For arbitrary finite functions $`D(p,q)`$, require zero diagonal, strict positivity off it, and affine dependence on $`p`$ of $`D(p,q)-D(p,q_0)`$ for each $`q`$ and one fixed $`q_0`$. These are necessary and sufficient for strictly proper score regret. Indeed write the difference as $`-p\cdot S(q)`$, uniquely possible on the simplex. The diagonal gives $`D(p,q_0)=p\cdot S(p)`$. Any other solution differs by a fixed vector of outcome constants.

Consequently a full gambling test for regrets is to allow exactly those shifts and apply Theorem A. If $`H`$ is differentiable, each candidate market $`r`$ fixes the shift up to a common constant by centering $`S(q)-S(r)`$. This follows from uniqueness of the supporting score at $`r`$. For KL, $`S_i=\log(p_i/r_i)`$ realizes every positive market. Thus exact-score price identification cannot extend to regret alone.

### Data processing across alphabets

Suppose a family of regrets on all finite open simplices has $`C^2`$ generators and contracts under all stochastic maps with positive output beliefs. Then the family is a single positive multiple of KL. Here is a short verification in this smooth setting.

Second-order expansion transfers contraction to the Hessian metrics. Splitting each state into fixed positive proportions preserves the metric exactly since merging reverses it. Permutations likewise preserve it. At the uniform law on $`m`$ states the Hessian must therefore be $`c_m\sum v_i^2`$ on tangents (extend by projection, then diagonal and off-diagonal entries are constant separately). Equal splitting gives $`c_{mk}=k c_m`$, so $`c_m/m=C`$ by common multiples. At rational $`p_i=m_i/M`$ split each state into $`m_i`$ equal pieces. This yields $`C\sum v_i^2/p_i`$ and continuity gives all points. Subtracting $`C\sum p_i\log p_i`$ leaves an affine generator, and strict propriety forces $`C>0`$. Conversely the log-sum inequality gives contraction.

For $`n\ge3`$ this identifies logarithmic utility up to wealth units and origin and a score constant. Indeed the scores must be $`C\log p_i+d_i`$, so at their minimizing market they equal a common constant, fixing $`d_i`$ up to that constant. Apply Theorem B to the explicit log realization. The same argument works for unequal binary prices. At equal binary prices Theorem C supplies nonlogarithmic utilities with identical KL regret.

This is a smooth family argument related to classical Fisher metric uniqueness. For fixed-alphabet sufficiency and binary exceptions see Jiao et al., Theorem 4. No fixed binary uniqueness follows from that result.
