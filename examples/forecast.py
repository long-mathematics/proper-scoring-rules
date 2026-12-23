"""Run from the repository root with python3 -m examples.forecast."""
from math import isclose, log

import proper_scoring_rules as ps


def river_levels():
    levels = [.10, .25, .35, .20, .10]
    medium = 2
    print("River levels, medium observed")
    print("Threshold       Forecast  Observed  Brier")
    for j, name in enumerate(["Very low", "Low", "Medium", "High"]):
        prob = sum(levels[:j+1])
        bit = int(medium <= j)
        print(f"<= {name:<11} {prob:>9.0%}  {bit:>8}  {ps.brier(prob, bit):.4f}")
    print(f"RPS {ps.rps(levels, medium):.4f}")
    print(f"Ranked log loss {ps.ranked_log_loss(levels, medium):.4f}")

    flood = ps.ordinalize(weights=[0, 0, 1, 0], direction="upper")
    assert not flood.identifies(5)
    assert isclose(flood(levels, medium), .30**2)
    # Preserve every cut and put extra weight on the high-water warning.
    weighted = ps.ordinalize(weights=[1, 1, 4, 1], normalize=True)
    assert weighted.identifies(5)
    print(f"Weighted mean Brier {weighted(levels, medium):.4f}")


def match():
    truth = [.6, .2, .2]
    print("\nMatch result, loss observed")
    singletons = ps.all_subranges(weights=lambda i, j: int(j-i == 1))
    for name, q in [("A", [.4, .1, .5]), ("B", [.3, .6, .1])]:
        print(f"{name}  log {-log(q[0]):.3f}  Brier {singletons(q, 0):.2f}"
              f"  RPS {ps.rps(q, 0):.2f}  ranked log {ps.ranked_log_loss(q, 0):.3f}")
        lower = ps.cumulative_kl(truth, q)
        upper = ps.cumulative_residual_kl(truth, q)
        regret = ps.ordinalize(ps.log_loss).regret(truth, q)
        assert isclose(regret, lower + upper)
        print(f"   Ranked log regret {lower:.5f} + {upper:.5f} = {regret:.5f}")
        print(f"   All-subranges Brier {ps.all_subranges()(q, 0):.2f}")


def calibration():
    reports = [[.5, .5], [.5, .5], [.8, .2], [.8, .2]]
    observed = ps.decompose(reports, [0, 1, 0, 0])
    print(f"\nObserved RPS {observed.loss:.4f} = refinement {observed.refinement:.4f}"
          f" + reliability {observed.reliability:.4f}")
    # In a simulation, each case can have its own known outcome law.
    laws = [[.25, .75], [.75, .25], [.6, .4], [.9, .1]]
    d = ps.decompose_population(reports, laws, rule=ps.ordinalize(ps.log_loss))
    print(f"Expected log loss {d.loss:.6f} across {d.groups} forecast groups")
    print(f"  adjustment {d.adjustment:.6f}, remaining calibration error"
          f" {d.post_adjustment:.6f}, grouping {d.grouping:.6f},"
          f" irreducible {d.irreducible:.6f}")
    assert isclose(d.loss, d.adjustment + d.post_adjustment + d.grouping + d.irreducible)


if __name__ == "__main__":
    river_levels()
    match()
    calibration()
