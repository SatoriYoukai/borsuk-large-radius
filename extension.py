"""Replay the first five groups of the supplement. Python 3.10+ and rustc, Rust edition 2021.

Run python -I -B extension.py for the first five groups and
python -I -B advance.py for the other five. Both are needed.
The original three certificates can be checked separately. See EXTENSION.md.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import threshold
import middle
import poles
import flanks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('part', nargs='?', default='all',
                        choices=['sample', 'poles', 'low', 'dual', 'high', 'middle', 'all'])
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 9))
    args = parser.parse_args()
    part = args.part
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        lib = str(Path(tmp)/('threshold.dll' if os.name == 'nt' else 'threshold.so'))
        env = dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', lib], check=True, env=env, cwd=tmp)
        if part == 'sample':
            middle.run(lib, args.workers, sample=True)
            return
        if part in ('poles', 'all'):
            # Release the library in the worker before the temporary folder is removed.
            with ProcessPoolExecutor(max_workers=1, initializer=threshold.load_engine,
                                     initargs=(lib,)) as pool:
                peak = pool.submit(poles.run).result()
            assert 0 < peak < (3*threshold.GRID)**2
        if part in ('low', 'dual', 'high', 'all'):
            peaks = flanks.run(lib=lib, workers=args.workers, section=part)
            assert len(peaks) == (3 if part == 'all' else 1)
            assert all(0 < x < threshold.DENOM for x in peaks.values())
        if part in ('middle', 'all'):
            peak = middle.run(lib, args.workers)
            assert 0 < peak < threshold.DENOM
    if part == 'all':
        print('PASS extension: all five groups', flush=True)


if __name__ == '__main__':
    main()

