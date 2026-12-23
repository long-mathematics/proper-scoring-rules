# Proof audit · 22 December 2026

Separate mathematical rederivation and adversarial checks by the authoring assistant. No external referee or separate reviewing agent participated. These checks establish internal consistency within the stated models. Priority and publication readiness remain unassessed.

## Independent checks of the central arguments

**Regularity.** There is also a local argument for the multiplier at an optimum. For every coordinate that can receive wealth and every different coordinate that can give it, transferring an infinitesimal price amount bounds the weighted right slope of the recipient by the weighted left slope of the donor, with weights $`p_i/r_i`$. The same-index inequality is concavity. Thus the maximum receiving slope is at most the minimum giving slope. Some donor has finite left slope or is an upper endpoint with finite left slope, since the budget is interior and a finite concave nondecreasing function has bounded left slope away from its lower end. Some recipient at or below the budget has positive right slope. A jump at a lower endpoint would give infinite receiving slope, so it cannot occur at the optimum. Any intermediate multiplier supplies positive supporting slopes. This checks the global value-function proof and covers one-sided constraints.

**Kinks and unobserved ties.** The two endpoint weight vectors in the lemma must be combined before normalization, or with adjusted convex weights. Homogeneity justifies that step. Strict propriety only compares selected scores. The proof uses the selected midpoint optimizer as a common maximizer, so it works even if the portfolio at the kink was never selected.

**Direct regret certificate.** With $`s=S(p)`$ and any competing feasible score $`t`$, write $`p_i=\mu r_i F'(s_i)`$. Then

```math
p\cdot(s-t)=\mu\sum_i r_i [F(t_i)-F(s_i)-F'(s_i)(t_i-s_i)]\ge0.
```

This independently checks sufficiency and the direction of the log-odds ratio. Convexity alone permits equality along linear pieces. Strict propriety is an input. It cannot be inferred for an arbitrary parametrized menu from the budget alone.

**Identification without the observable-set construction.** For two representations every feasible score $`s`$ of the first lies in the common scalar interval by the perturbation argument. In the second, if it costs too little it can be increased in all coordinates, violating its active support in the first. If it costs too much a feasible coordinatewise smaller vector in the second is supported by a positive belief, contradicted by feasibility of $`s`$ in the first. Thus the two level surfaces agree. Alternatively, their positive normals at each point coincide because the active belief is unique. Consequently $`G'/F'`$ takes equal values at all coordinates that occur together. Third-coordinate transfers propagate equality locally, while unequal binary prices propagate it by contraction to the center. Equal prices give only reflection, as the cubic counterexample confirms. No implication is drawn beyond attainable wealth or after changing score offsets.

**Binary envelope.** At a jump of $`H'`$ the intervening slopes all correspond to one belief. The constructed $`h`$ is constant there. The equality of transformed costs follows from the derivative ratio $`p/(1-p)`$, including on these intervals. An open endpoint of the slope range cannot be attained at an interior belief by strict convexity. This avoids differentiating a discontinuous selection.

**Closed simplex.** The full compact slice is approximated by portfolios mixed with the constant portfolio. At a zero-probability state, first-order conditions from the interior cannot be used directly. Continuity of the compact optimum and radial continuity of the supported convex entropy suffice. A different wealth domain or infinite rewards require revisiting this step.

## Stress cases

- For a concrete discontinuous selection use zero budget, equal binary prices and utility $`x-(x+1)^2`$ below $`-1`$, $`x`$ on $`[-1,1]`$, and $`1+\log x`$ above $`1`$. At $`p=1/2`$ every $`(x,-x)`$ with $`|x|\le1`$ is optimal. Select $`(1,-1)`$. For $`p>1/2`$ the optimum solves $`p/x=(1-p)(2x-1)`$ with $`x>1`$. Reflect below one half. Concavity and the unique supporting belief at each portfolio give strict propriety. The selected score at the minimizing belief is asymmetric. This refutes identifying prices by requiring equal selected rewards in the nonsmooth setting.
- Rank is essential to the stated linear recovery argument. In two dimensions one equation has two coefficients. The unequal-price contraction avoids this issue.
- The Hessian formula agrees with direct differentiation of $`H=(\sum p_i^2/r_i)^{1/2}`$ for square-root utility at unit wealth. The dual formula uses centering by beliefs, not prices. In the information argument splitting requires a family on all alphabet sizes.
- Terminal-only dynamic replication uses convexity of admissible wealth and full node markets. The separate capital charge breaks the fixed-budget assumption. The Brier examples therefore agree.
- The finite grid checks do not establish universal claims. Run `python3 gambling/check.py` for 1,521 ordered binary pairs, two inverse constructions and 171 rational ternary portfolios. The nonuniform square-root budget, Hessian, capital-charge identity and tree recursion are checked in exact arithmetic.

## Literature boundaries

Jose, Nau and Winkler already derive weighted power and pseudospherical scores in related market models. Chen and Pennock use a constant expected utility surface on the market maker side. Jiao et al. establish strong Bregman sufficiency results. See the [references](README.md#related-work) for sources. The remaining priority question is overlap of the inverse and tie-selection arguments with additive measurement, implicit market costs and revealed preference theory.
