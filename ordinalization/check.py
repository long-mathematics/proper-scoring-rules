"""Deterministic checks of the ordinalization note. Run without -O."""
from fractions import Fraction as R
from itertools import combinations, product
from math import log, isclose, comb

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def check(a,b):
    assert isclose(a,b,rel_tol=1e-11,abs_tol=1e-12), (a,b)

def masses(u):
    return [b-a for a,b in zip((0,)+u,u+(1,))]

def phi(x):
    return x*x+abs(x-R(1,2))

def slope(x):
    return 2*x+((x>R(1,2))-(x<R(1,2)))

def loss(v,y):
    return sum(-phi(b)+(b-int(y<=j))*slope(b) for j,b in enumerate(v))

def kernel(a,b):
    return phi(a)-phi(b)-(a-b)*slope(b)

def tail(a,b):
    return a*log(a/b)-a+b

def kl(a,b):
    return a*log(a/b)+(1-a)*log((1-a)/(1-b))

def jeff(a,b):
    return kl(a,b)+kl(b,a)

def reverse(v):
    return tuple(1-x for x in reversed(v))

grid=[R(i,8) for i in range(1,8)]
reports=list(combinations(grid,3))
for u,v in product(reports,repeat=2):
    costs=[loss(v,y) for y in range(4)]
    excess=dot(masses(u),[c-loss(u,y) for y,c in enumerate(costs)])
    assert excess==sum(map(kernel,u,v))
    assert (excess>0)==(u!=v)
    assert [b-a for a,b in zip(costs,costs[1:])]==list(map(slope,v))
    check(sum(map(kl,u,v)),sum(map(kl,reverse(u),reverse(v))))
    for a,b in zip(u,v):
        check(kl(a,b),tail(a,b)+tail(1-a,1-b))
        check(jeff(a,b),(a-b)*log(a*(1-b)/(b*(1-a))))
    # Split the middle gap of length 5 into 2 and 3.
    d=list(map(kernel,u,v))
    assert dot(d,[1,5,2])==dot([d[0],d[1],d[1],d[2]],[1,2,3,2])
    assert dot(d,[1,5,2])-sum(d)==4*d[1]+d[2]

# A score regret's report difference is affine in truth.
def gap(t):
    return jeff(t,.25)-jeff(t,.75)
assert abs(gap(.1)-2*gap(.2)+gap(.3))>1e-4

# For a fixed measure on [0,1], Brier's mean empirical regret under
# a uniform null on a subinterval of length h is h/(6n).
for n in (1,3,7):
    for t in grid:
        mean=sum(comb(n,k)*t**k*(1-t)**(n-k)*(R(k,n)-t)**2 for k in range(n+1))
        assert mean==t*(1-t)/n

# Two reports straddle the market ratio at each fixed first cut.
for r1,r2 in combinations(grid,2):
    if r1+r2>=1:
        continue
    for a in grid:
        b=a*r2/r1
        if b>=1-a:
            continue
        assert (b/2)/r2<a/r1<((b+1-a)/2)/r2
        assert loss((a,a+b/2),1)-loss((a,a+b/2),0)==slope(a)
        assert loss((a,a+(b+1-a)/2),1)-loss((a,a+(b+1-a)/2),0)==slope(a)
# Middle cut of four categories, straddling any chosen price ratio.
for t,r in product(grid,grid):
    a=min(t,1-t)*r/4
    for b in (a/(2*r),2*a/r):
        assert 0<a<t and 0<b<1-t
        v=(t-a,t,t+b)
        assert loss(v,2)-loss(v,1)==slope(t)
    assert a/(a/(2*r))>r>a/(2*a/r)
assert 2*(1-R(1,100))-2*R(1,100)==R(49,25)
print(len(reports)**2,"report pairs passed, including kinks, plus exchange, binomial and price checks")

# Worked football example in the top-level README. Loss, draw, win.
def match_losses(p, y):
    cumulative = (p[0], p[0] + p[1])
    brier = sum((q - int(y == j))**2 for j, q in enumerate(p))
    rps = sum((q - int(y <= j))**2 for j, q in enumerate(cumulative))
    ranked_log = -sum(log(q if y <= j else 1-q) for j, q in enumerate(cumulative))
    return -log(p[y]), brier, rps, ranked_log

def match_check():
    a, b, truth = [tuple(R(x, 10) for x in row)
                   for row in ((4,1,5), (3,6,1), (6,2,2))]
    for report, realised, regrets in (
        (a, (0.916, 62, 61, 1.609), (14, 13)),
        (b, (1.204, 86, 50, 1.309), (26, 10)),
    ):
        ll, bs, rps, rll = match_losses(report, 0)
        assert (round(ll, 3), 100*bs, 100*rps, round(rll, 3)) == realised
        for index, expected in enumerate(regrets, start=1):
            excess = [match_losses(report, y)[index] - match_losses(truth, y)[index]
                      for y in range(3)]
            assert dot(truth, excess) == R(expected, 100)

match_check()
print("README match losses and expected regrets passed")
