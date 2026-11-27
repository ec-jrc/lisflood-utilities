"""Benchmark for the decumulate tool.

Times only the call to ``main(argv)`` (no interpreter start-up, no test-data
setup) using the same arguments and output checks as
``TestDecumulate.test_decumulate_kiwis``. The name deliberately does not match
pytest's ``test_*.py`` pattern, so it is not collected by pytest.

Usage (from the repository root):

    PYTHONPATH=src conda run -n lisflood-3.12 python tests/benchmark_decumulate.py

Options:
    --runs N    number of timed runs (default 5); the median is reported.

Exit status is non-zero, and no elapsed time is printed, if ``main()`` returns
non-zero or the output differs from the reference files.
"""
import argparse
import os
import statistics
import sys
import time
from pathlib import Path

cur_folder = os.path.dirname(os.path.realpath(__file__))
if cur_folder not in sys.path:
    sys.path.insert(0, cur_folder)

from lisfloodutilities.gridding.decumulate_daily_grids import main  # noqa: E402
from test_decumulate import TestDecumulate  # noqa: E402


def run_once(checker: TestDecumulate) -> float:
    """Run one decumulation, verify the output and return the elapsed seconds of main()."""
    configuration_base_folder = Path(os.path.join(cur_folder, '../src/lisfloodutilities/gridding/configuration'))
    checker.base_data_folder = os.path.join(cur_folder, 'data/decumulate/')
    input_folder = Path(os.path.join(checker.base_data_folder, 'meteo_in'))
    reference_folder = Path(os.path.join(checker.base_data_folder, 'reference/pr6'))
    output_folder = Path(os.path.join(checker.base_data_folder, 'meteo_out/pr6'))

    # Setup (not timed)
    output_folder.mkdir(parents=True, exist_ok=True)
    for filename_kiwis in output_folder.rglob('*.kiwis'):
        os.remove(filename_kiwis)

    argv = ['--conf', '1arcmin', '--pathconf', f'{configuration_base_folder}',
            '--var24h', 'pr', '--var6h', 'pr6', '--out', f'{output_folder}',
            '--pr24h', f'{input_folder}/pr/', '-s', '20051226000000', '-e', '20051226060001',
            '--pr6h', f'{input_folder}/pr6/']

    start = time.perf_counter()
    retval = main(argv)
    elapsed = time.perf_counter() - start

    # Verification (not timed)
    assert retval == 0, f'Got return value {retval}. Some error occurred while processing.'
    for filename_kiwis in reference_folder.rglob('*.kiwis'):
        out_file = str(filename_kiwis).replace(str(reference_folder), str(output_folder))
        assert os.path.exists(out_file), f'File [{out_file}] was not generated.'
        checker.check_file_content(filename_kiwis, Path(out_file))
    return elapsed


def cli(argv=None) -> int:
    parser = argparse.ArgumentParser(description='Benchmark the decumulate tool.')
    parser.add_argument('--runs', type=int, default=5, help='number of timed runs (default 5)')
    args = parser.parse_args(argv)
    if args.runs < 1:
        parser.error('--runs must be >= 1')

    checker = TestDecumulate()
    times = []
    for i in range(args.runs):
        try:
            elapsed = run_once(checker)
        except BaseException as e:  # includes SystemExit from argparse and AssertionError
            print(f'BENCHMARK FAILED on run {i + 1}: {e!r}', file=sys.stderr)
            return 1
        times.append(elapsed)
        print(f'run {i + 1}/{args.runs}: {elapsed:.3f} s')

    print(f'median elapsed: {statistics.median(times):.3f} s (runs={args.runs})')
    return 0


if __name__ == '__main__':
    sys.exit(cli())
