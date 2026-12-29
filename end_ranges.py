"""Additional cases for r in [.3615,.3618] in corridor.py.

Group 0 marks the larger edge of a maximum matching. Group 1 marks
a largest single deficit and distinguishes its ends. The latter cover
also uses the seven low-height intervals checked by blends.py.
"""
from itertools import pairwise
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import blends
import edge_cases
import layers
import matching_cases
import threshold as th

assert HERE == edge_cases.HERE == layers.HERE == matching_cases.HERE == th.HERE
assert Path(blends.__file__).resolve().parent == HERE
COUNTS = (32, 66)
EXPECTED = (72057576600949584, 72057593827007216)


def matching_cover(rows):
    cuts = sorted({5000000, 8000000} | {t for row in rows for t in row[1:3]})
    for a, b in pairwise(cuts):
        # In thousandths, y' = min(y,80) lies in [10,80] and x >= 160-y'.
        active = (row for row in rows if row[1] <= a and b <= row[2])
        ranges = ((max(row[7], 10), 160-max(row[6], 80)) for row in active)
        edge_cases.spans(ranges, 10, 80)
    return len(cuts)-1


def edge_cover(rows):
    # With p <= .18, the alternating tests give [.15,U] at low heights.
    widths = blends.WIDTHS
    assert len(widths) == 7
    for i, a, b, cap in widths:
        assert all(type(x) is int for x in (i, a, b, cap))
        assert 3872000 <= a < b <= 4500000 and 150 <= cap <= 175
    intervals = [(a, b, 150, cap) for _, a, b, cap in widths]
    intervals.extend((r[1], r[2], r[3], r[5]) for r in rows)
    cuts = sorted({3872000, 8000000} | {t for row in intervals for t in row[:2]})
    for a, b in pairwise(cuts):
        active = ((E, U) for l, h, E, U in intervals if l <= a and b <= h)
        edge_cases.spans(active, 150, 175)
    return len(cuts)-1


def prepare(data, source):
    """Validate both tables before selecting any sample or worker."""
    assert tuple(map(len, data)) == COUNTS and len(source) == 34
    jobs = [[], []]
    for group, rows in enumerate(data):
        for row in rows:
            assert len(row) == (12, 11)[group]
            assert all(type(t) is int for t in row[:-2])
            i, a, b = row[:3]
            l, u, vec, prices = row[-4:]
            assert 0 <= i < len(source) and (l, u) == (3615, 3618)
            assert len(vec) == (100, 196)[group] and all(type(t) is int for t in vec)
            w = source[i][2]  # Only the ordinary multipliers are reused.
            layers.matrix(w, 9, 29)
            if group == 0:
                P, U, W, E, J = row[3:8]
                assert 5000000 <= a < b <= 8000000
                assert (P, U, W) == (160, 150, 180) and 0 <= J <= E <= U
                assert max(E, 80)+max(J, 10) <= W
                assert len(prices) == 6
                for table in prices:
                    layers.matrix(table, 13, 70)
            else:
                E, J, U, W = row[3:7]
                assert 3872000 <= a < b <= 8000000
                assert 150 <= E <= U <= 175 and (J, W) == (0, 180)
                assert len(prices) == 12
                for table in prices:
                    layers.matrix(table, 9, 104)
            jobs[group].append((group, row, w))
    heights = matching_cover(data[0]), edge_cover(data[1])
    assert heights == (17, 64)
    return jobs


def replay(job):
    group, row, w = job
    if group == 0:
        # All six positions have thirteen multiplier vectors.
        value = matching_cases.replay((0, row, w))
    else:
        assert group == 1
        # Branch 4 uses the directed single-edge rows, both signs and
        # the sharper lower bound for T. No matching maximality is used.
        value = edge_cases.replay((4, row[:9], row[9], row[10], w, None))
    assert type(value) is int and 0 < value < th.DENOM
    return value
