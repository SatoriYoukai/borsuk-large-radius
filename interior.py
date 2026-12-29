"""Six height bands with two marks and a single orientation."""
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import pairs
from pairs import replay

assert HERE == pairs.HERE
COUNTS = (320,)
EXPECTED = (72057593612972448,)
SAMPLES = ((0,),)
BANDS = ((5050000, 5200000, 130), (5200000, 5500000, 125),
         (5500000, 6100000, 120), (6100000, 6200000, 117),
         (6200000, 6500000, 115), (6500000, 8000000, 110))


def check_cover(table, bands, lo, hi):
    records = []
    for row in table:
        _, a, b, P, U, W, E, J, l, u = row[:10]
        assert all(type(v) is int for v in row[:10])
        assert (l, u, U) == (lo, hi, 150) and 5050000 <= a < b <= 8000000
        assert min(f for _, _, f in bands) <= P <= W <= 180 and 0 <= J <= E <= U
        E, J = max(E, P//2), max(J, P-U)
        assert 0 <= 2*J <= P and J <= E <= U
        records.append((a, b, P, W, E, J))
    counts = []
    cursor = 5050000
    for start, stop, floor in bands:
        assert start == cursor < stop and 0 < floor < 180
        cursor = stop
        active = [(max(start, a), min(stop, b), *rest)
                  for a, b, *rest in records if a < stop and b > start]
        counts.append(pairs._grid(active, start, stop, floor, 150))
    assert cursor == 8000000 and min(counts) > 0
    return tuple(counts)


def prepare(data, source):
    assert type(data) is list and len(data) == COUNTS[0]
    counts = check_cover(data, BANDS, 3613, 3615)
    assert sum(counts) == 136
    print('Interior closed cells by band', counts, flush=True)
    return [[pairs.prepare_interior(r, source) for r in data]]
