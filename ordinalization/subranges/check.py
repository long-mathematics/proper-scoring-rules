"""Standalone checks, standard Python 3. Run without -O."""
from fractions import Fraction as F
from itertools import combinations, product

def rank(rows):
    # Rational rank by integer row operations, no graph library.
    basis = {}
    for row in rows:
        row = list(row)
        for j in range(len(row)):
            if row[j] == 0:
                continue
            if j not in basis:
                basis[j] = row
                break
            r = basis[j]
            row = [r[j]*x-row[j]*y for x,y in zip(row,r)]
    return len(basis)

def finite(k):
    # The last cut k is identified with 0. One interval per cut pair
    # suffices because complementing an event keeps its zero test.
    pairs = list(combinations(range(k),2))
    rows = [[int(i<=x<j) for x in range(k)] for i,j in pairs]
    cuts = []
    for s in range(2,1<<k,2):
        cuts.append(sum((1<<m) for m,(i,j) in enumerate(pairs)
                        if ((s>>i)^(s>>j))&1))
    for graph in range(1<<len(rows)):
        observed = [r for i,r in enumerate(rows) if graph>>i&1]
        direct = rank([[1]*k]+observed)==k
        assert direct == all(graph & cut for cut in cuts)
    return 1<<len(rows)

def mass_laws(k,n):
    return [p for p in product(range(n+1), repeat=k) if sum(p)==n]

def all_ranges(k,n):
    laws=mass_laws(k,n)
    for p,q in product(laws,repeat=2):
        h=[sum(p[:i])-sum(q[:i]) for i in range(k+1)]
        direct=sum((sum(p[i:j])-sum(q[i:j]))**2
                   for i,j in combinations(range(k+1),2))
        assert direct==(k+1)*sum(x*x for x in h)-sum(h)**2
        assert (direct==0)==(p==q)
    return len(laws)**2

def step_test():
    for k in range(3,25):
        for b in (1,k,2*k):
            h=[0]+[1]*(k-1)+[0]
            raw=sum((b if i==0 or j==k else 1)*(h[j]-h[i])**2
                    for i,j in combinations(range(k+1),2))
            assert raw==2*b*(k-1)
        for m in range(1,k):
            # Ground an additional single cut in the gap.
            h=[F(1,2)]*(k-m)+[F(0)]*m
            assert h[-1]==0
            e=sum((a-b)**2 for a,b in combinations(h,2))/k**2
            assert e==F(m*(k-m),4*k*k)

def halfturn():
    def energy(A):
        return int(0 in A)+sum((i in A)!=((i+4)%8 in A) for i in range(8))
    assert all(energy(set(range(i,j)))>0 for i,j in combinations(range(9),2))
    assert energy({1,5})==0

if __name__=="__main__":
    print("Edge selections:",sum(finite(k) for k in range(2,7)))
    print("Ordered law pairs:",sum(all_ranges(k,4) for k in range(2,6)))
    step_test()
    halfturn()
    print("Boundary, instability and half-turn checks passed.")
