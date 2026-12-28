"""Verify the second part of the supplement after checking extension.py.

Run python -I -B advance.py --workers 2 or use the default single worker.
Each part is independently runnable. See EXTENSION.md for the full procedure.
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
import marked
import layers
import strip


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('part', nargs='?', default='all',
                        choices=['sample', 'marked', 'layers', 'strip', 'all'])
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 9))
    args = parser.parse_args()
    part = args.part
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        lib = str(Path(tmp)/('threshold.dll' if os.name == 'nt' else 'threshold.so'))
        env = dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', lib], check=True, env=env, cwd=tmp)
        for module in (marked, layers, strip):
            if part in ('sample', 'all', module.__name__):
                peaks = module.run(lib, args.workers, sample=(part == 'sample'))
                if module is strip:
                    peaks = (peaks,)
                assert len(peaks) == (1 if module is strip else 2)
                assert all(type(v) is int and 0 < v < threshold.DENOM for v in peaks)
    if part == 'all':
        print('PASS advance: all five groups', flush=True)


if __name__ == '__main__':
    main()
