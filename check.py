"""Deterministic model checks. Run with Python 3 without -O."""
from fractions import Fraction as Q
from math import expm1, log1p, log, sqrt, isclose
from itertools import product


def close(a, b):
    assert isclose(a, b, abs_tol=2e-10, rel_tol=2e-10), (a, b)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


# Equal prices, linear middle. Choose the right endpoint at indifference.
def utility(x):
    return x-(x+1)**2 if x < -1 else x if x <= 1 else 1+log(x)


def tied(p):
    if p < .5:
        return tied(1-p)[::-1]
    x = (1+sqrt(1+8*p/(1-p)))/4
    return utility(x), utility(-x)


grid = [i/40 for i in range(1, 40)]
for p, q in product(grid, repeat=2):
    expected = lambda v: dot((p, 1-p), v)
    assert p == q or expected(tied(p)) > expected(tied(q))
    close(expected(tied(p)), dot((1-p, p), tied(1-p)))
assert tied(.5) == (1, -1)

# Equal-price nonidentification, then unequal-price iteration.
for p in grid:
    x = 2*p-1
    f = lambda y: y + y**3/10
    close(f(x)+f(-x), 0)
    close((1+x)*(1+.3*x*x)/(1-x)/(1+.3*x*x), p/(1-p))
    k = .5
    s = log(3*p)
    t = s
    for m in range(24):
        t = log1p(-k*expm1(t))
    assert abs(t/(-k)**24-expm1(s)) < 2e-7

# Square-root utility with nonuniform prices, exact rational comparisons.
r = (Q(1,6), Q(1,3), Q(1,2))
for i in range(1, 19):
    for j in range(1, 20-i):
        p = (Q(i,20), Q(j,20), Q(20-i-j,20))
        v = (Q(2), Q(-3), Q(1))
        B = sum(t*t/u for t,u in zip(p,r))
        D = sum(t*w/u for t,w,u in zip(p,v,r))
        E = sum(w*w/u for w,u in zip(v,r))
        x = [t*t/u**2/B for t,u in zip(p,r)]
        assert dot(x,r) == 1
        a = [2*u*y for u,y in zip(r,x)]
        z = [w/t for w,t in zip(v,p)]
        # H=sqrt(B). Compare twice the Hessian times sqrt(B) to
        # the weighted variance times B.
        assert 2*(E-D*D/B) == B*(dot(a,[y*y for y in z])-dot(a,z)**2/sum(a))
        brier = [2*t-dot(p,p) for t in p]
        capital = sum((3*t)**2 for t in p)/3
        assert [(6*t-capital)/3 for t in p] == brier
        # Tree grouping leaves 1 and 2.
        assert (r[0]+r[1])*dot(x[:2],r[:2])/sum(r[:2])+r[2]*x[2] == 1

print("Passed: ties, binary inverse transforms, iteration, budget, metric, Brier, tree")
