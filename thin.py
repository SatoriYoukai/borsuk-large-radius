"""Alternating tests with an edge cap and a bound on complementary projections.

Use prepare(data, source) before selecting rows. Load the overflow-checked
threshold engine in each worker before calling replay.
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

assert HERE == layers.HERE == mix.HERE == th.HERE
assert th.N == 6 and th.UNIT == 10**8 and th.DENOM == 2**56
COUNTS = (6, 7, 9)
EXPECTED = (72057570323452556, 72057587763811840, 72057576642414064)
SAMPLES = ((0,), (0,), (6,))


def _cover(l, nodes, caps, totals, slopes):
    """Positive caps constrain M alone. Negative entries give minus the cap on p."""
    for a, b, cap, total, slope in zip(nodes[:-1], nodes[1:], caps, totals, slopes,
                                       strict=True):
        assert a < b and cap
        U = abs(cap)*10000
        W = th.UNIT if cap > 0 else U
        yield [l*10000, 36150000, a*1000, b*1000, U, W, total, slope*100000]


# Rows are (l,u,a,b,U,W,S,eta) in units of 1e-8.
TARGET = (
    list(_cover(3610, [3162, 3500, 3800, 4000, 4150, 4300, 4400],
                [2000, 2000, 2000, 2000, 1750, 1750],
                [26467431, 26849154, 27122088, 27336576, 27355751, 27512396],
                [100]*6)),
    list(_cover(3613, [4400, 4600, 4700, 4800, 4900, 5050, 5200, 5500],
                [1750, 1600, 1600, 1500, -1350, -1300, -1250],
                [27296406, 27388869, 27562321, 27712641, 27882158, 28053768, 28529549],
                [110, 110, 110, 115, 110, 110, 115])),
    list(_cover(3613, [5500, 5800, 6000, 6100, 6200, 6400, 6500, 6800, 7000, 7200],
                [-1200, -1200, -1200, -1175, -1150, -1150, -1100, -1100, -1100],
                [29060068, 29475646, 29689530, 29885809, 30318746, 30551046,
                 31254809, 31762197, 32287468], [100]*9)),
)

# Positive levels, gap in units of 1e-8, number of alternating tests.
GRIDS = (
    [(n, 150000, 10) for n in (5, 5, 6, 6, 6, 7)],
    [(7, 130000, 10)]*2 + [(8, 120000, n) for n in (10, 12, 10, 10, 12)],
    [(6, 250000, 12)]*2 + [(7, 220000, 12)]*2 + [(7, 200000, 12)]*2
    + [(6, 450000, 10)]*3,
)


def _check(row, goal, grid):
    assert type(row) is list and mix._integers(row)
    box, par, sg, w, p, prices, levels, gap, start, table = row
    assert len(box) == 6 and len(par) == len(sg) == 2
    assert box[:4]+par+sg == goal
    U, W = th.rats(par)
    assert 0 < U <= Q('.20') and W in (U, 1)
    # Only the pole transfer uses the larger upper endpoint.
    mix._height([box[0], 36200000, *box[2:]])
    l, u, a, b, _, _, S0, n, _, L = th.reduced(box, W)
    assert Q('.361') <= l <= Q('.3613') < u == Q('.3615')
    assert Q('.03162') <= a < b <= Q('.072') and Q(1, 3) < L == l-b*b < Q(3, 8)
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
    assert levels > 0 and gap > 0 and len(table) in (10, 12)
    for i, step in enumerate(table):
        assert len(step) == 20
        rho, tilt, c, _ = th.rats(step)[16:]
        assert rho >= 0 and 0 <= 2*c <= tilt
        assert (tilt > 0) == (i < len(table)-2)
    assert table[-1][-1]+table[-2][-1] == th.UNIT


def prepare(data, source):
    """Check the full height cover and all rows. No dual source is needed."""
    assert type(data) is list and tuple(map(len, data)) == COUNTS
    assert 3162000**2 < (36100000-36000000)*th.UNIT
    stop = 3162000
    for group, goals, grids in zip(data, TARGET, GRIDS, strict=True):
        assert type(group) is list
        for row, goal, grid in zip(group, goals, grids, strict=True):
            _check(row, goal, grid)
            assert stop == goal[2]
            stop = goal[3]
    assert stop == 7200000
    # The two remaining intervals use the earlier result for p <= .11.
    assert mix.TARGET[0][15:17] == [
        [36100000, 36200000, a, a+400000, 11000000, 11000000]
        for a in (stop, 7600000)]
    return tuple(data)


def replay(job):
    """Return the maximum squared-distance numerator for one checked record."""
    box, par, sg, w, p, prices, levels, gap, start, table = job
    U, W = th.rats(par)
    S, eta = th.rats(sg)
    l, u, a, b = th.rats(box[:4])
    L = l-b*b
    # Keep the original fifth-ball rows and the third anchor at their
    # original scales. Only the additional objectives use the new cap S.
    f, _, _ = th.free_rows(box, (U, W), w, th.frozen(p))
    fifth = (f[-4], f[4])
    assert all(r[3] <= 0 for r in fifth)
    more = [(*r[:3], r[3]-a-b, r[4]-r[3]*a+a*a-Q('.8')*(b-a)) for r in fifth]

    # Same expansion as in blends. The placeholder third anchor is
    # replaced below. The equal-weight projections are discarded.
    width = 1+6*(U < S)+21*(W < S)
    zero = [0]*(width+196)
    base = prices[:6]+[zero]*3+prices[6:9]+[zero]+[[0]*width]*2
    extra = [[k, *prices[i:i+3]] for k, i in zip((15, 18, 22), (9, 12, 15))]
    affine = [94500, 52000, -68000, prices[18:21]]
    expanded = [box, par, w, p, base, extra, affine, sg[1]//10000,
                prices[21:], levels, gap, start, table]
    coef, A, mid, C, tilted = mix._coefficients(expanded, S, L, U, W)
    assert tilted and len(coef) == 8
    coef[2] = f[-1][:3]

    # The stronger covariance inequality holds on every listed box.
    s0 = 16*(Q(3, 8)-u+a*a)
    assert 16*eta*(1-S) >= 1 and 0 < s0 <= S
    low = max(-S/2, -W, s0/2-2*W)
    assert 1+low > 0
    mid = max(mid, th.root(1+low)/th.upper(2))
    anchor = [(*v, 0, L-1) for v in coef]
    sides = []
    for sign in (1, -1):
        ball = (0, 0, 0, -sign*(a+b), a*a-u-Q('.61')*(b-a))
        sides.append([ball, *anchor]+[(*r[:3], sign*r[3], r[4]) for r in more])
    positive = []
    for j in range(1, levels+1):
        v = mid+Q(gap*(2*j-1-levels), 2*th.UNIT)
        positive.append((v/2+A, v, v/2+C, 0, L-1))
    value = layers.alternating(start, table, sides, positive)
    assert type(value) is int and 0 < value < th.DENOM
    return value
