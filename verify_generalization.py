"""Exact finite verification of the symmetric-concave packing and cut-vector theorems.
Run with Python 3 and NetworkX. These finite checks supplement, not replace, proofs.
"""
import argparse
from collections import defaultdict
from itertools import accumulate
from math import comb

import networkx as nx

from nsc_utils import minimum_nsc, expected_extremal_trees


def check_dp(limit=65):
    """Compare independent Bellman recurrences to greedy costs."""
    checks = 0
    cases = 0
    unique = 0
    for n in range(3, limit + 1):
        for p in range(2, n):
            # Truncated distance-to-boundary kernels generate the cost cone.
            for j in range(1, n // 2 + 1):
                f = [min(x, n - x, j) for x in range(n + 1)]
                H = [0] * (n + 1)
                for s in range(n - 1, 0, -1):
                    H[s] = f[s] + min(H[s + 1:min(s + p, n) + 1])
                    checks += 1
                    assert H[s] == sum(f[s:n:p]), (n, p, j, s)
                cases += 1
            # Count optimal continuations for a strictly concave cost.
            f = [x * (n - x) + min(x, n - x, max(1, n // 4)) for x in range(n + 1)]
            H = [0] * (n + 1)
            ways = [0] * (n + 1)
            ways[n] = 1
            for s in range(n - 1, 0, -1):
                v = min(s + p, n)
                b = min(H[s + 1:v + 1])
                H[s] = f[s] + b
                ways[s] = sum((ways[u] for u in range(s + 1, v + 1) if H[u] == b))
                assert H[s] == sum(f[s:n:p]) and ways[s] == 1 and (H[v] == b)
                unique += 1
    return (cases, checks, unique)


def check_trees(limit=15):
    """Enumerate all nonisomorphic trees and compare exact cut objectives."""
    total = 0
    groups = 0
    range_checks = 0
    tent_checks = 0
    stability_checks = 0
    folded_checks = 0
    replacement_checks = 0
    formula_checks = 0
    for n in range(3, limit + 1):
        by = defaultdict(list)
        for T in nx.nonisomorphic_trees(n):
            p = sum((d == 1 for _, d in T.degree()))
            # Obtain levels from eccentricity multiplicities independently of verify_nsc.
            ecc = list(nx.eccentricity(T).values())
            rad = min(ecc)
            q = [ecc.count(rad + i) for i in range(max(ecc) - rad + 1)]
            S = list(accumulate(q))[:-1]
            c = q[0]
            N = sum((abs(a - b) for i, a in enumerate(ecc) for b in ecc[i + 1:]))
            assert N == sum((x * (n - x) for x in S))
            a, r = divmod(n - 1, p)
            expected = (2,) + (p,) * a if r == 1 else (1,) + (p,) * a + ((r,) if r else ())
            opt = q == list(expected)
            D = sum((min(x + p, n) - y for x, y in zip(S, S[1:] + [n])))
            G = sum((x * (n - x) for x in range(c, n, p)))
            assert N - G >= D
            stability_checks += 1
            F = minimum_nsc(n, p)
            assert F == min((sum((x * (n - x) for x in range(i, n, p))) for i in (1, 2)))
            assert N >= F and (N == F) == opt
            formula_checks += 1
            if opt:
                assert any((nx.is_isomorphic(T, U) for U in expected_extremal_trees(n, p)))
            # Tent kernels and sample-range kernels without replacement.
            fs = [lambda x, j=j: min(x, n - x, j) for j in range(1, n // 2 + 1)]
            fs += [lambda x, k=k: comb(n, k) - comb(x, k) - comb(n - x, k) for k in range(2, n + 1)]
            vals = [sum((f(x) for x in S)) for f in fs]
            # With replacement: multiply expected ranges by n**k for exactness.
            for k in range(2, 9):

                def f(x):
                    return n ** k - x ** k - (n - x) ** k
                val = sum((f(x) for x in S))
                m = min((sum((f(x) for x in range(i, n, p))) for i in (1, 2)))
                assert val >= m and (val == m) == opt
                replacement_checks += 1
            for f, z in zip(fs, vals):
                assert z >= min((sum((f(x) for x in range(i, n, p))) for i in (1, 2)))
                kappa2 = min((2 * f(x) - f(x - 1) - f(x + 1) for x in range(1, n)))
                assert 2 * (z - sum((f(x) for x in range(c, n, p)))) >= kappa2 * D
            tent_checks += n // 2
            range_checks += n - 1
            # Increasing partial sums of the zero-padded cut vectors.
            X = sorted([min(x, n - x) for x in S] + [0] * (n - 1 - len(S)))
            Sstar = list(accumulate(expected))[:-1]
            Y = sorted([min(x, n - x) for x in Sstar] + [0] * (n - 1 - len(Sstar)))
            assert all((x >= y for x, y in zip(accumulate(X), accumulate(Y))))
            folded_checks += 1
            by[p].append((opt, N, vals))
            total += 1
        # Compare with the actual minima of each enumerated tree class.
        for p, rows in by.items():
            groups += 1
            mins = [min((row[2][i] for row in rows)) for i in range(len(rows[0][2]))]
            Nmin = min((row[1] for row in rows))
            a, r = divmod(n - 1, p)
            assert sum((row[0] for row in rows)) == (p // 2 if r == 1 else 1)
            for opt, N, vals in rows:
                assert opt == (N == Nmin)
                if opt:
                    assert vals == mins
                for k in range(2, (n + 1) // 2 + 2):
                    assert (vals[n // 2 + k - 2] == mins[n // 2 + k - 2]) == opt
    return (total, groups, tent_checks, range_checks, stability_checks, folded_checks, replacement_checks, formula_checks)


def run(max_n=65, trees_up_to=15):
    """Run all generalized checks and return the verification report."""
    if not __debug__:
        raise RuntimeError('Verification requires assertions; do not use python -O.')
    if min(max_n, trees_up_to) < 3:
        raise ValueError('Both maxima must be at least 3.')
    cases, states, unique = check_dp(max_n)
    trees, groups, tents, ranges, stability, folded, replacement, formulas = check_trees(trees_up_to)
    return '\n'.join([
        f'Parameters: 3 <= n <= {max_n} (DP); 3 <= n <= {trees_up_to} (trees)',
        'PASS: exact-integer verification (not a proof)',
        f'Tent-kernel parameter instances: {cases}',
        f'Greedy DP state comparisons: {states}',
        f'Strict uniqueness DP states: {unique}',
        f'Nonisomorphic trees: {trees}',
        f'(n,p) classes: {groups}',
        f'Tent-kernel comparisons: {tents}',
        f'Without-replacement range comparisons: {ranges}',
        f'Curvature-stability comparisons (tent and range kernels): {tents + ranges}',
        f'NSC stability checks: {stability}',
        f'Weak supermajorization checks: {folded}',
        f'With-replacement range comparisons: {replacement}',
        f'Explicit NSC formula checks: {formulas}',
        'PASS: symmetric concave costs, majorization, equality cases, ranges and stability',
    ]) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=65, help='Max n for DP tests (default: 65)')
    parser.add_argument('--trees-up-to', type=int, default=15, help='Largest tree order (default: 15)')
    args = parser.parse_args()
    if min(args.max_n, args.trees_up_to) < 3:
        parser.error('Both maxima must be at least 3')
    print(run(args.max_n, args.trees_up_to), end='')

if __name__ == '__main__':
    main()
