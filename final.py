"""Verify the last three tables, for the interval 0.362 <= r <= 0.3623.

The full supplement needs extension.py, advance.py and final.py.
See EXTENSION.md for the complete list of commands.
"""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit('Keep assertions enabled.')
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import threshold
import directed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('part', nargs='?', default='all', choices=['sample', 'all'])
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 9))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        lib = str(Path(tmp)/('threshold.dll' if os.name == 'nt' else 'threshold.so'))
        env = dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', lib], check=True, env=env, cwd=tmp)
        peaks = directed.run(lib=lib, workers=args.workers, sample=(args.part == 'sample'))
        assert len(peaks) == 3 and all(type(v) is int and 0 < v < threshold.DENOM for v in peaks)
    if args.part == 'all':
        assert tuple(peaks) == (72057575406806316, 72057593513159760, 72057592181853648)
        print('PASS final: all three groups', flush=True)


if __name__ == '__main__':
    main()
