"""Seven height bands with mixed rows and complementary offsets."""
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import crossing
import interior
from crossing import replay

assert HERE == crossing.HERE == interior.HERE
COUNTS = (386,)
EXPECTED = (72057594024318780,)
SAMPLES = ((0,),)
BANDS = ((5050000, 5200000, 123), (5200000, 5400000, 120),
         (5400000, 5500000, 120), (5500000, 5800000, 120),
         (5800000, 6000000, 110), (6000000, 7200000, 102),
         (7200000, 8000000, 110))


def prepare(data, source):
    assert type(data) is list and len(data) == COUNTS[0]
    counts = interior.check_cover(data, BANDS, 3610, 3613)
    assert sum(counts) == 153
    print('Infill closed cells by band', counts, flush=True)
    return [[crossing.prepare_interior(r, source) for r in data]]
