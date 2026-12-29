"""Additional certificates for .361 <= R^2/D^2 <= .3615.

Run python -I -B matching.py --workers 2 for all new groups.
Coverage and sample runs do not verify all diameter bounds.
See the accompanying text for the earlier results also used here.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import argparse
import gzip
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
import edge_cases
import flanks
import mixtures
import threshold as th

import bottom
import crest
import crossing
import infill
import interior
import limits
import pairs
import refined
import span
import thin

MODULES = (crest, thin, limits, pairs, interior, bottom, refined, crossing, infill)
COUNTS = ((54, 110, 12, 39), (6, 7, 9), (147, 40, 69), (28, 24, 17, 35), (320,),
          (7, 2, 2, 1), (17, 20), (115,), (386,))
FILES = {
    'crest': '74272dc748a7bad550a6705f2b45cefbb2b3d2f39f29911e0f5f408a587f1045',
    'thin': '325e351d554799052168ddbb76bb1eb3734549eff5b263315977614ea360b4a7',
    'limits': '5866dce6e96cca4bcd89affefcab3949cea11018a6c4a4913b39f56a626330b5',
    'pairs': '3d830d6ab956770c16815e1085c1ff2fda7efef1b11cd146103a0e08733fd910',
    'interior': '06922087bd20f21baa229777332514460cb58834da80242caef4b33d7a7c0510',
    'bottom': 'd1f6a87819809ee93e11fa8e95a499a5878537a9f0cbd32edefc464387e74aaa',
    'refined': '9e01a9e999122e3a2224405e2174e8eb81b5de673068fe3b867d5b51fc345e23',
    'crossing': '5f5b9e9b987637be3ee258b36dcefeabae778290228ccfe1b90306d3b0832f5b',
    'infill': '86abc750bc83ac0194d14a3877d7240473ec9ead9b1c1ab3e2714d5aed15060e',
}
BASE = {
    'edge_cases.json': '31f838b41b3dc7e486f3b2f5ddfb05419f32965aced2d68a204cc7ce61f2bb58',
    'mixtures.json': 'd3f3d5698700ef8e7c40bac4285df201773f03efddead0f8e95430adadcde759',
    'threshold.json': '916713ba7f97bfced98503ab5e1f1e63e90e2d376bbf64133e1ff90ac348f4cc',
    'threshold.rs': '08abb716eb5ebeda07b19b10790629f8de5261ca27725875749d1e888734a19b',
}


def check_interfaces():
    """Check that the thin regions meet the requested matching floors."""
    assert Q('.361')-Q('.03162')**2 >= Q('.360')
    for lo, hi, lower, bands, start, old in (
            (3613, 3615, thin.TARGET[1:], ((4900000, 5050000, 135),)+interior.BANDS,
             ((4400000, 4600000, 175), (4600000, 4800000, 160), (4800000, 4900000, 150)), 15),
            (3610, 3613, bottom.TARGET, crossing.BANDS+infill.BANDS,
             ((4400000, 4500000, 160), (4500000, 4700000, 150)), 10)):
        low = [row[:6] for group in (thin.TARGET[0], *lower) for row in group]
        low.extend(mixtures.TARGET[0][old:17])
        low = [row for row in low if row[0] <= lo*10000 and row[1] >= hi*10000]
        stop = 3162000
        for a, b, q in ((3162000, 4150000, 200), (4150000, 4400000, 175))+start:
            assert a == stop < b
            edge_cases.spans([(x, y) for _, _, x, y, u, w in low
                              if u >= q*100000 and w >= 2*q*100000], a, b)
            stop = b
        for a, b, q in bands:
            assert a == stop < b and 0 < q <= 150
            edge_cases.spans([(x, y) for _, _, x, y, u, w in low
                              if min(u, w) >= q*100000], a, b)
            stop = b
        assert stop == 8000000


def prepare():
    assert th.DENOM == 2**56 and th.UNIT == 10**8
    for path, digest in BASE.items():
        assert hashlib.sha256((HERE/path).read_bytes()).hexdigest() == digest
    source = flanks.dual_source()
    raw = json.dumps(source, separators=(',', ':')).encode('ascii')
    assert len(source) == 34
    assert hashlib.sha256(raw).hexdigest() == '4da0e4dc6f15849e550090853787706a9d44d6b47347409e678c1e92b39a4f55'
    batches = {}
    for module, counts in zip(MODULES, COUNTS, strict=True):
        name = module.__name__
        samples = module.SAMPLES
        assert module.HERE == HERE and module.COUNTS == counts
        assert len(samples) == len(counts) == len(module.EXPECTED)
        for selection, n, peak in zip(samples, counts, module.EXPECTED, strict=True):
            assert selection and len(selection) == len(set(selection))
            assert all(type(j) is int and 0 <= j < n for j in selection)
            assert type(peak) is int and 0 < peak < th.DENOM
        if module is infill:
            raw = gzip.decompress((HERE/'infill.json.gz').read_bytes())
        else:
            raw = (HERE/(name+'.json')).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == FILES[name]
        jobs = module.prepare(json.loads(raw), source)
        assert tuple(map(len, jobs)) == counts
        batches[name] = list(zip(jobs, module.EXPECTED, samples, strict=True))
    check_interfaces()
    cost = span.ratios()
    assert len(cost) == 24 and max(cost) == 99999934 < th.UNIT
    print('Height transfer: 24 intervals, largest ratio rounded up', max(cost), '/', th.UNIT)
    weight = altitude.weights()
    assert weight == 99897495 < th.UNIT
    print('Weight check: 25 intervals,', weight, '/', th.UNIT)
    assert tuple(batches) == tuple(FILES)
    assert sum(map(len, COUNTS)) == 23 and sum(map(sum, COUNTS)) == 1467
    print('Coverage: 23 groups, 1467 records', flush=True)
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
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp)/('threshold.dll' if os.name == 'nt' else 'threshold.so')
        env = dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', str(lib)], check=True, env=env, cwd=tmp)
        with ProcessPoolExecutor(max_workers=workers, initializer=th.load_engine,
                                 initargs=(lib.resolve(strict=True),)) as pool:
            work = []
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
                    assert rows
                    work.append((name, i, len(rows), expected, pool.map(module.replay, rows)))
            assert work
            for name, i, size, expected, results in work:
                peak = n = 0
                for n, value in enumerate(results, 1):
                    assert type(value) is int and 0 < value < th.DENOM
                    peak = max(peak, value)
                    if n % 20 == 0:
                        print("Progress", name, i, n, '/', size, peak, flush=True)
                assert n == size and peak <= expected, (name, i, n, peak, expected)
                if not sample and span is None:
                    assert peak == expected, (name, i, peak, expected)
                print(kind, name, i, n, 'rows, max numerator', peak,
                      'denominator', th.DENOM, flush=True)
    elapsed = time.monotonic()-start
    print(kind, 'matching', part, format(elapsed, '.3f'), 'seconds', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('part', choices=['all', 'coverage', *FILES], nargs='?', default='all')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 9))
    parser.add_argument('--sample', action='store_true', help='replay selected rows only')
    parser.add_argument('--group', type=int, help='zero-based group number in one named module')
    parser.add_argument('--rows', type=int, nargs=2, metavar=('START', 'STOP'),
                        help='only a slice of --group, zero based with STOP excluded')
    parser.add_argument('--row', type=int, metavar='I', help='shorthand for --rows I I+1')
    args = parser.parse_args()
    if args.part == 'coverage' and args.sample:
        parser.error('coverage excludes --sample')
    if args.group is not None:
        if args.part not in FILES:
            parser.error('--group requires one named module')
        sizes = COUNTS[tuple(FILES).index(args.part)]
        if not 0 <= args.group < len(sizes):
            parser.error('group out of range')
    if args.row is not None:
        if args.rows is not None:
            parser.error('--row excludes --rows')
        args.rows = (args.row, args.row+1)
    if args.rows is not None:
        if args.group is None or args.sample:
            parser.error('row selections require --group and exclude --sample')
        if not 0 <= args.rows[0] < args.rows[1] <= sizes[args.group]:
            parser.error('empty or out-of-bounds row selection')
    run(args.part, args.workers, args.sample, args.group, args.rows)
