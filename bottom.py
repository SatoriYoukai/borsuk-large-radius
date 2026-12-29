"""Further low-height boxes for the squared-radius interval [.361,.3613].

These are checked by the same replay procedure as thin.py. The narrower
boxes in the last three groups allow fourteen alternating tests.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import layers
import mixtures as mix
import threshold as th
import thin
from thin import replay

assert HERE == layers.HERE == mix.HERE == th.HERE == thin.HERE
assert th.N == 6 and th.UNIT == 10**8 and th.DENOM == 2**56
COUNTS = (7, 2, 2, 1)
EXPECTED = (72057575748058176, 72057558132028224, 72057408035584304, 72057056888070496)
SAMPLES = ((3,), (0,), (0,), (0,))

# Rows are (l,u,a,b,U,W,S,eta) in units of 1e-8.
TARGET = (
    [[36100000, 36150000, 4400000, 4500000, 16000000, 100000000, 27600706, 11000000],
     [36100000, 36150000, 4500000, 4600000, 15000000, 100000000, 27740339, 12000000],
     [36100000, 36150000, 4800000, 4900000, 13000000, 13000000, 28048655, 10000000],
     [36100000, 36150000, 4900000, 5000000, 12500000, 12500000, 28141225, 10000000],
     [36100000, 36150000, 5000000, 5050000, 12500000, 12500000, 28227789, 10000000],
     [36100000, 36150000, 5050000, 5200000, 12300000, 12300000, 28466732, 10000000],
     [36100000, 36150000, 5200000, 5400000, 12000000, 12000000, 28800517, 10000000]],
    [[36100000, 36130000, 4600000, 4700000, 15000000, 100000000, 27912263, 11500000],
     [36100000, 36130000, 5500000, 5800000, 12000000, 12000000, 29588703, 10000000]],
    [[36100000, 36130000, 4700000, 4800000, 13500000, 13500000, 27972781, 11500000],
     [36100000, 36130000, 4700000, 4750000, 13700000, 13700000, 27931067, 11500000]],
    [[36100000, 36130000, 5400000, 5500000, 12000000, 12000000, 28991591, 10000000]],
)

# Positive levels, gap in units of 1e-8, number of alternating tests.
GRIDS = (
    [(12, 80000, 10), (8, 120000, 12), (6, 180000, 10), (6, 200000, 10),
     (6, 180000, 10), (6, 200000, 10), (6, 250000, 10)],
    [(7, 135000, 14), (7, 200000, 14)],
    [(7, 135000, 14)]*2,
    [(7, 200000, 14)],
)


def _check(row, goal, grid):
    assert type(row) is list and mix._integers(row)
    box, par, sg, w, p, prices, levels, gap, start, table = row
    assert len(box) == 6 and len(par) == len(sg) == 2
    assert box[:4]+par+sg == goal
    U, W = th.rats(par)
    assert 0 < U <= Q('.16') and W in (U, 1)
    mix._height([box[0], 36200000, *box[2:]])
    l, u, a, b, _, _, S0, n, _, L = th.reduced(box, W)
    assert l == Q('.361') and Q('.3613') <= u <= Q('.3615')
    assert Q('.044') <= a < b <= Q('.058') and Q(1, 3) < L == l-b*b < Q(3, 8)
    assert th.upper(u) < Q('.61') and Q('.61')+b < Q('.8')
    assert 0 < n == S0 <= Q('.35') and S0 <= 3*U
    S, eta = th.rats(sg)
    assert 0 < th.paircap(S0, U, L) <= S <= Q('.35')
    assert 0 < 16*(Q(3, 8)-u+a*a) <= S and 16*eta*(1-S) >= 1
    assert sg[1] % 10000 == 0 and 0 < eta*S <= Q(1, 2)
    assert max(abs(94500+t*S) for t in (0, 52000, -68000)) <= 500000
    layers.matrix(w, 9, 29)
    assert len(p) == 2
    for mat in p:
        layers.matrix(mat, 9, 1+6*(U < S0)+21*(W < S0))
    layers.matrix(prices, 24, 197+6*(U < S)+21*(W < S))
    assert (levels, gap, len(table)) == grid and start == 0
    assert levels > 0 and gap > 0 and len(table) in (10, 12, 14)
    for i, step in enumerate(table):
        assert len(step) == 20
        rho, tilt, c, _ = th.rats(step)[16:]
        assert rho >= 0 and 0 <= 2*c <= tilt
        assert (tilt > 0) == (i < len(table)-2)
    assert table[-1][-1]+table[-2][-1] == th.UNIT


def prepare(data, source):
    """Validate all rows and the two joins with earlier intervals."""
    assert type(data) is list and tuple(map(len, data)) == COUNTS
    for group, goals, grids in zip(data, TARGET, GRIDS, strict=True):
        assert type(group) is list
        for row, goal, grid in zip(group, goals, grids, strict=True):
            _check(row, goal, grid)

    # In group 2 the shorter interval has the stronger conclusion.
    first, second, third, fourth = TARGET
    assert third[1][2:6] == [4700000, 4750000, 13700000, 13700000]
    assert third[0][2:6] == [4700000, 4800000, 13500000, 13500000]
    cover = [*thin.TARGET[0], *first[:2], second[0], third[0], *first[2:],
             fourth[0], second[1], *mix.TARGET[0][10:17]]
    stop = 3162000
    for l, u, a, b, U, W, *_ in cover:
        assert l == 36100000 and u >= 36130000 and stop == a < b
        if a >= 5800000:
            assert U == W == (10250000 if 6000000 <= a < 7200000 else 11000000)
        stop = b
    assert stop == 8000000
    return tuple(data)
