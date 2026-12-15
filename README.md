# Greedy Packing, Majorization and Stability of Trees with a Prescribed Number of Leaves

Online Resource 1 — Computational verification accompanying the manuscript.

Author: Thu-Huong Nguyen, Faculty of Mathematics and Informatics, Teacher College, Can Tho University, Can Tho, Vietnam. Corresponding author: nthuong@ctu.edu.vn.

The scripts provide exact finite checks of the mathematical results, not substitutes for the proofs.

## Requirements and execution

Python 3.11 or later and NetworkX, pinned in `requirements.txt`. The included reports were generated with Python 3.13.5 and NetworkX 3.6.1.

```sh
python -m pip install -r requirements.txt
python verify_all.py --output-dir results
```

This runs all four verification suites and writes the four reports after successful completion. Without `--output-dir`, it prints results without changing the bundled reports.

## Files

| File | Purpose |
| --- | --- |
| `nsc_utils.py` | Shared exact NSC formula, greedy costs, center-distance profiles and extremal tree constructors. |
| `verify_nsc.py` | Quadratic-cost algebra, independent greedy DP, NSC minimum and all extremal isomorphism classes, stability and near-minimizer bounds. |
| `verify_generalization.py` | Symmetric concave costs, independent Bellman recurrence, strict uniqueness, weak supermajorization, sample ranges and curvature-dependent stability. |
| `verify_sharpness.py` | Equality in linear separation, packing stability equality profiles and partition counts, uniform sharpness of the sample-size threshold, and unit-gap classification. |
| `verify_r1.py` | Constructive leaf-preserving rotations, structural stability bounds, exact center-conversion distances via canonical forest encodings, sharpness families, and fixed-gap obstruction. |
| `verify_all.py` | Unified command-line entry point. |
| `results/verification_*.txt` | Four reports from the full verification run. |

Independent profile constructions and selected overlapping checks are deliberately retained as cross-checks. The rotation suite also checks the common endpoint of every edge replacement and the order, leaf count and tree property after every rotation.

## Default parameter ranges

- NSC algebra and equality in linear separation: all `3 <= n <= 60`, `2 <= p < n`.
- Generalized packing DP: all `3 <= n <= 65`, `2 <= p < n`, every truncated kernel `1 <= j <= floor(n/2)`, plus a strictly concave test cost.
- All tree suites: every nonisomorphic tree of order 3 through 15 (13,186 trees, 91 order/leaf-count classes). These are repeated checks on the same population, not four disjoint populations.
- Ranges without replacement: every sample size `2 <= k <= n`; with replacement: `2 <= k <= 8`.
- Uniform-threshold construction: all `6 <= n <= 150` with `p = ceil(n/2)` and `p+2 <= k <= n`.
- Exact center-conversion distance: every nonextremal greedy bicentral tree in the enumeration (129 cases). The canonical forest method compares exact isomorphism encodings, not heuristic hashes.
- Structural sharpness and obstruction families: parameter samples `3 <= t <= 30`, `4 <= p <= 100`, and odd `3 <= p <= 101` as appropriate.

Run the suites individually if desired:

```sh
python verify_nsc.py --max-n 60 --trees-up-to 15
python verify_generalization.py --max-n 65 --trees-up-to 15
python verify_sharpness.py --max-n 60 --threshold-max-n 150 --trees-up-to 15
python verify_r1.py --trees-up-to 15 --exact-up-to 15
```

Quick installation check (not the full manuscript verification):

```sh
python verify_all.py --nsc-max-n 8 --general-max-n 8 --threshold-max-n 12 --trees-up-to 7 --exact-up-to 7
```

Increasing the order can greatly increase runtime, especially for exact forest comparisons. A failed assertion or invalid argument causes a nonzero exit status. The reports count finite comparisons only.

