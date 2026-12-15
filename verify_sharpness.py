"""Exact finite checks of the equality and uniform-threshold results."""
import argparse
from collections import Counter
from functools import lru_cache
from math import comb

import networkx as nx

from nsc_utils import greedy_values, minimum_nsc


@lru_cache(None)
def partitions(total, parts):
    """Number of unordered partitions of total into exactly parts positive parts."""
    if parts == 0:
        return int(total == 0)
    if total < parts or parts < 0:
        return 0
    return partitions(total - 1, parts - 1) + partitions(total - parts, parts)


def check_slope(max_n):
    checks = equalities = 0
    for n in range(3, max_n + 1):
        for p in range(2, n):
            g = greedy_values(n, p)
            for u in range(1, n):
                for v in range(max(u + 1, p + 1), n + 1):
                    actual = g[u] - g[v] - (v - u)
                    expected = n <= 2*p and u == n-p and v == p+1
                    assert actual >= 0 and (actual == 0) == expected, (n,p,u,v)
                    checks += 1
                    equalities += actual == 0
    return checks, equalities


def check_threshold(max_n):
    checks = 0
    for n in range(6, max_n + 1):
        p, b = (n+1)//2, n//2
        star, other = (1,p+1), (1,b)
        assert sum(x*(n-x) for x in star) == minimum_nsc(n,p)
        assert sum(x*(n-x) for x in other) - minimum_nsc(n,p) == p-b+1
        for k in range(p+2,n+1):
            def f(x):
                return comb(n,k)-comb(x,k)-comb(n-x,k)
            assert f(b-1) == f(b) == comb(n,k)
            assert sum(map(f,star)) == sum(map(f,other))
            checks += 1
    return checks


def check_trees(max_order):
    total = equalities = classes = gap_one = 0
    for n in range(3,max_order+1):
        found = Counter()
        for T in nx.nonisomorphic_trees(n):
            p = sum(d==1 for _,d in T.degree())
            ecc = list(nx.eccentricity(T).values())
            c = ecc.count(min(ecc))
            levels = [ecc.count(x) for x in range(min(ecc),max(ecc)+1)]
            S = [sum(levels[:i+1]) for i in range(len(levels))]
            N = sum(abs(a-b) for i,a in enumerate(ecc) for b in ecc[i+1:])
            assert N == sum(x*(n-x) for x in S[:-1])
            D = sum(min(x+p,n)-y for x,y in zip(S,S[1:]))
            G = greedy_values(n,p)[c]
            eq = D>0 and N-G==D
            pred = 3<=n-p<=p and levels==[1,n-p-1,p]
            assert eq==pred,(n,p,levels)
            found[p]+=int(eq)
            total+=1
            equalities+=eq
            unit=N-minimum_nsc(n,p)==1
            assert unit==(n==2*p and p>=3 and levels==[1,p-1,p])
            gap_one+=unit
        for p in range(2,n):
            expected=partitions(p,n-p-1) if 3<=n-p<=p else 0
            assert found[p]==expected,(n,p,found[p],expected)
            classes+=1
    return total,classes,equalities,gap_one


def run(max_n=60, threshold_max_n=150, trees_up_to=15):
    if not __debug__:
        raise RuntimeError('Verification requires assertions; do not use python -O.')
    if min(max_n,threshold_max_n,trees_up_to)<3:
        raise ValueError('All maxima must be at least 3.')
    checks,eq=check_slope(max_n)
    threshold=check_threshold(threshold_max_n)
    trees,classes,sharp,unit=check_trees(trees_up_to)
    return '\n'.join([
        f'Parameters: slope n <= {max_n}; range construction n <= {threshold_max_n}; trees n <= {trees_up_to}',
        'PASS: exact-integer verification (not a proof)',
        f'Linear-separation equality checks: {checks}',
        f'Linear-separation equality instances: {eq}',
        f'Uniform-threshold construction (n,k) checks: {threshold}',
        f'Nonisomorphic trees: {trees}',
        f'Partition-count (n,p) comparisons: {classes}',
        f'Nontrivial packing equality trees: {sharp}',
        f'Unit-gap trees: {unit}',
        'PASS: slope equality, packing equality and enumeration, uniform threshold, unit gap',
    ])+'\n'


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--max-n',type=int,default=60)
    ap.add_argument('--threshold-max-n',type=int,default=150)
    ap.add_argument('--trees-up-to',type=int,default=15)
    args=ap.parse_args()
    print(run(args.max_n,args.threshold_max_n,args.trees_up_to),end='')

if __name__=='__main__':
    main()
