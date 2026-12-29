"""Additional certificates for .3615 <= R^2/D^2 <= .362.

Run python -I -B corridor.py --workers 2 for all new groups.
Coverage and sample runs do not verify all diameter bounds.
See the accompanying text for the earlier results also used here.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import altitude
import blends
import end_ranges
import two_marks
import edge_cases
import flanks
import matching_cases
import mixtures
import threshold as th

FILES = {
    'altitude': '686766f754d5244a38188de8819538bfdf9de81ff90ec6033c2734f791de9e11',
    'mixtures': 'd3f3d5698700ef8e7c40bac4285df201773f03efddead0f8e95430adadcde759',
    'edge_cases': '31f838b41b3dc7e486f3b2f5ddfb05419f32965aced2d68a204cc7ce61f2bb58',
    'matching_cases': 'dde5b0ea902e782f4420e32693bb3d7b54a7cc629523b1dff025a931208b45ac',
    'blends': 'd703e604befbe5f1cf763326e56c7cdeeebef9e5c8968b2deb9cd03bd9b0d1f8',
    'end_ranges': '6dfb94c542df57aa4b4ab168ef73363fb81ef4d43a2803b5ae068279ba61b0e2',
    'two_marks': 'd299cbd54662957ec4f396ba3158c638d33c6dad47250593435ecbeeda742b52',
}
MODULES = (altitude, mixtures, edge_cases, matching_cases, blends, end_ranges, two_marks)
COUNTS = ((14, 15, 98), (31, 6, 12, 3), edge_cases.COUNTS, matching_cases.COUNTS,
          blends.COUNTS, end_ranges.COUNTS, two_marks.COUNTS)
SAMPLES = (((0,), (0,), (0,)), ((0,), (3,), (6,), (0,)),
           ((0,), (0, 15), (0,), (0,), (0,), (0,), (0,)), ((0, 20), (0,)),
           ((11,), (4,)), ((0,), (0,)), ((0,), (0, 1), (0,)))


def check_interfaces():
    """Match lower-height table entries to both sets of middle bands."""
    assert mixtures.EPS == edge_cases.EPS
    low = [*mixtures.TARGET[0], *mixtures.TARGET[1]]
    available = [(a, b) for l, u, a, b, U, W in low
                 if l <= 36180000 and u >= 36200000 and U >= 15000000 and W >= 30000000]
    assert Q('.3618')-Q('.0424')**2 >= Q('.360')
    edge_cases.spans(available, 4240000, 5200000)
    stop = 5200000
    for a, b, q, cap in matching_cases.BANDS:
        assert stop == a < b and 0 < q < 150
        stop = b
        assert cap == {(5220000, 5400000): 135, (5400000, 5600000): 130}.get((a, b), 150)
        available = [(x, y) for l, u, x, y, U, W in [*mixtures.TARGET[2], *mixtures.TARGET[3]]
                     if l <= 36180000 and u >= 36200000 and min(U, W) >= q*100000]
        edge_cases.spans(available, a, b)
    assert stop == 8000000

    # The lower radius interval uses the new alternating tests and
    # additional records from the first group of mixtures.
    low = [*mixtures.TARGET[0], *(r[:6] for r in blends.TARGET)]
    low = [r for r in low if r[0] <= 36150000 and r[1] >= 36180000]
    assert Q('.3615')-Q('.03872')**2 >= Q('.360')
    available = [(a, b) for _, _, a, b, U, W in low if U >= 15000000 and W >= 30000000]
    edge_cases.spans(available, 3872000, 5050000)
    stop = 5050000
    for a, b, q in two_marks.BANDS:
        assert a == stop < b and 0 < q <= 150
        available = [(x, y) for _, _, x, y, U, W in low if min(U, W) >= q*100000]
        edge_cases.spans(available, a, b)
        stop = b
    assert stop == 8000000


def prepare():
    source = flanks.dual_source()
    batches = {}
    for module, counts, samples in zip(MODULES, COUNTS, SAMPLES, strict=True):
        name = module.__name__
        assert module.HERE == HERE and len(samples) == len(counts) == len(module.EXPECTED)
        raw = (HERE/(name+'.json')).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == FILES[name]
        data = json.loads(raw)
        if module in (edge_cases, matching_cases, end_ranges, two_marks):
            jobs = module.prepare(data, source)
        else:
            jobs = module.prepare(data)
        assert tuple(map(len, jobs)) == counts
        batches[name] = list(zip(jobs, module.EXPECTED, samples, strict=True))
    check_interfaces()
    cost = edge_cases.transfer()
    assert cost == 99999243 <= 10**8
    print('Height transfer: 20 intervals, largest ratio rounded up', cost, '/', 10**8)
    assert sum(map(len, COUNTS)) == 23 and sum(map(sum, COUNTS)) == 1230
    print('Coverage: 23 groups, 1230 records', flush=True)
    return batches


def run(part, workers, sample, group=None, span=None):
    start = time.monotonic()
    batches = prepare()
    if part == 'coverage':
        return
    if group is not None:
        assert part in FILES and 0 <= group < len(batches[part])
        if span is not None:
            first, stop = span
            assert not sample and 0 <= first < stop <= len(batches[part][group][0])
            print('Slice', part, group, first, stop, '(zero based, stop excluded)', flush=True)
    kind = 'SAMPLE' if sample else 'SLICE' if span is not None else 'GROUP' if group is not None else 'PASS'
    if part in ('altitude', 'all'):
        weight = altitude.weights()
        assert weight == 99897495 < th.UNIT
        print("Weight check: 25 intervals,", weight, '/', th.UNIT, flush=True)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        lib = Path(tmp)/('threshold.dll' if os.name == 'nt' else 'threshold.so')
        env = dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', str(lib)], check=True, env=env, cwd=tmp)
        with ProcessPoolExecutor(max_workers=workers, initializer=th.load_engine,
                                 initargs=(lib.resolve(strict=True),)) as pool:
            for module in MODULES:
                name = module.__name__
                if part not in (name, 'all'):
                    continue
                for i, (rows, expected, indices) in enumerate(batches[name]):
                    if group is not None and group != i:
                        continue
                    if sample:
                        rows = [rows[j] for j in indices]
                    elif span is not None:
                        rows = rows[first:stop]
                    peak = n = 0
                    before = time.monotonic()
                    for n, value in enumerate(pool.map(module.replay, rows), 1):
                        assert type(value) is int and 0 < value < th.DENOM
                        peak = max(peak, value)
                        if n % 20 == 0:
                            print("Progress", name, i, n, '/', len(rows), peak, flush=True)
                    assert n == len(rows)
                    if not sample and span is None:
                        assert peak == expected, (name, i, peak, expected)
                    elapsed = time.monotonic()-before
                    if peak > expected:
                        raise ValueError(('unexpected numerator', name, i, peak, expected))
                    print(kind, name, i, n, 'rows, max numerator',
                          peak, 'denominator', th.DENOM, format(elapsed, '.3f'), 'seconds', flush=True)
    elapsed = time.monotonic()-start
    print(kind, 'corridor', part,
          format(elapsed, '.3f'), 'seconds', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('part', choices=['all', 'coverage', *FILES], nargs='?', default='all')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 9))
    parser.add_argument('--sample', action='store_true', help='replay selected rows only')
    parser.add_argument('--group', type=int, help='zero-based group number in one named module')
    parser.add_argument('--rows', type=int, nargs=2, metavar=('START', 'STOP'),
                        help='only a slice of --group, zero based with STOP excluded')
    args = parser.parse_args()
    if args.group is not None and args.part not in FILES:
        parser.error('--group requires one named module')
    if args.rows is not None and (args.group is None or args.sample):
        parser.error('--rows requires --group and excludes --sample')
    run(args.part, args.workers, args.sample, args.group, args.rows)
