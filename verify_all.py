"""Run all finite verification suites with a single command."""
import argparse
from pathlib import Path

import verify_nsc
import verify_generalization
import verify_sharpness
import verify_r1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nsc-max-n', type=int, default=60)
    parser.add_argument('--general-max-n', type=int, default=65)
    parser.add_argument('--threshold-max-n', type=int, default=150)
    parser.add_argument('--trees-up-to', type=int, default=15)
    parser.add_argument('--exact-up-to', type=int, default=15)
    parser.add_argument('--output-dir', type=Path, default=None,
                        help='Optional directory for the four verification reports')
    args = parser.parse_args()
    if min(args.nsc_max_n, args.general_max_n, args.threshold_max_n,
           args.trees_up_to, args.exact_up_to) < 3:
        parser.error('All maxima must be at least 3')
    if not __debug__:
        parser.error('Verification requires assertions; do not use python -O')
    suites = [
        ('nsc', verify_nsc.run, (args.nsc_max_n, args.trees_up_to)),
        ('generalization', verify_generalization.run, (args.general_max_n, args.trees_up_to)),
        ('sharpness', verify_sharpness.run, (args.nsc_max_n, args.threshold_max_n, args.trees_up_to)),
        ('r1', verify_r1.run, (args.trees_up_to, args.exact_up_to)),
    ]
    reports = {}
    for name, run, params in suites:
        print(f'\nRunning {name} verification...', flush=True)
        reports[name] = run(*params)
        print(reports[name], end='', flush=True)
    if args.output_dir is not None:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for name, report in reports.items():
            (args.output_dir / f'verification_{name}.txt').write_text(report, encoding='utf-8')
    print('\nPASS: all four verification suites completed.', flush=True)


if __name__ == '__main__':
    main()
