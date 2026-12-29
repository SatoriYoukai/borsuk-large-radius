"""Two more alternating tests, using the same engine as mixtures.py.

The first group uses an edge cap for the total deficit and a covariance
bound for the middle projection. The second reuses seven subintervals
of three records with new edge and matching caps.
"""
from copy import deepcopy
from fractions import Fraction as Q
import json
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
COUNTS = (13, 7)
EXPECTED = (72057593118450880, 72057441893788332)

# Record in mixtures group 0, endpoints in 1e-8, edge cap in 1e-3.
WIDTHS = (
    (17, 3872000, 3940000, 165),
    (17, 3940000, 4010000, 165),
    (17, 4010000, 4100000, 160),
    (18, 4100000, 4200000, 160),
    (18, 4200000, 4300000, 159),
    (19, 4300000, 4400000, 160),
    (19, 4400000, 4500000, 155),
)

# Each entry is (l,u,a,b,U,W,S,eta), in units of 1e-8.
TARGET = [
    [36150000, 36180000, 4500000, 4700000, 15000000, 100000000, 26991619, 10000000],
    [36150000, 36180000, 4700000, 4800000, 15000000, 100000000, 27165845, 10000000],
    [36150000, 36180000, 4800000, 4900000, 15000000, 100000000, 27350000, 10000000],
    [36150000, 36180000, 4900000, 4950000, 15000000, 100000000, 27434702, 10000000],
    [36150000, 36180000, 4950000, 5000000, 15000000, 100000000, 27526332, 10000000],
    [36150000, 36180000, 5000000, 5050000, 15000000, 100000000, 27618977, 10000000],
    [36150000, 36180000, 5050000, 5150000, 13500000, 13500000, 27717184, 9000000],
    [36150000, 36180000, 5150000, 5300000, 13500000, 13500000, 27981223, 9000000],
    [36150000, 36180000, 5300000, 5400000, 13000000, 13000000, 28074227, 7000000],
    [36150000, 36180000, 5400000, 5500000, 13000000, 13000000, 28260276, 7000000],
    [36150000, 36180000, 5500000, 5600000, 12700000, 12700000, 28404262, 7000000],
    [36150000, 36180000, 5600000, 5800000, 12700000, 12700000, 28797653, 7000000],
    [36150000, 36180000, 5800000, 6100000, 12000000, 12000000, 29336294, 6000000],
]


def _check(row, goal):
    assert type(row) is list and mix._integers(row)
    box, par, sg, w, p, prices, levels, gap, start, table = row
    assert len(box) == 6 and len(par) == len(sg) == 2
    assert box[:4]+par+sg == goal
    # The pole transfer is valid up to .362, but all other calculations
    # use the actual upper endpoint .3618.
    mix._height([box[0], 36200000, *box[2:]])
    U, W = th.rats(par)
    l, u, a, b, _, _, S0, n, _, L = th.reduced(box, W)
    assert l == Q('.3615') and u == Q('.3618') and Q('.045') <= a < b <= Q('.061')
    assert 0 < U <= Q('.15') and U <= W <= 1
    assert 0 < n == S0 <= Q('.35') and S0 <= 3*U
    S, eta = th.rats(sg)
    # This second use of paircap needs only a single-edge cap U.
    assert 0 < th.paircap(S0, U, L) <= S <= Q('.35')
    assert sg[1] % 10000 == 0 and 0 <= eta*S <= Q(1, 2)
    assert max(abs(94500+t*S) for t in (0, 52000, -68000)) <= 500000
    if a >= Q('.056'):
        s0 = 16*(Q(3, 8)-u+a*a)
        assert 0 < s0 <= S and W <= S and 1+s0/2-2*W > 0

    layers.matrix(w, 9, 29)
    assert len(p) == 2
    for price in p:
        layers.matrix(price, 9, 1+6*(U < S0)+21*(W < S0))
    layers.matrix(prices, 24, 197+6*(U < S)+21*(W < S))
    assert levels > 0 and gap > 0 and start in (0, 1)
    assert len(table) == 10 and all(len(step) == 20 for step in table)
    for j, step in enumerate(table):
        rho, slope, c, _ = th.rats(step)[16:]
        assert rho >= 0 and 0 <= 2*c <= slope
        assert (slope > 0) == (j < len(table)-2)
    assert table[-1][-1]+table[-2][-1] == th.UNIT


def _subinterval(source, key):
    i, a, b, cap = key
    row = deepcopy(source[i])
    box, par, w, p, mp, diff = row[:6]
    assert box[:2] == [36150000, 36200000] and box[4:] == [0, 61000000]
    assert box[2] <= a < b <= box[3] and par == [15000000, 100000000]
    box[2:4] = [a, b]
    par[:] = [cap*100000, 18000000]
    U, W = th.rats(par)
    S, n, _, L = th.reduced(box, W)[6:]
    assert L > Q('.359') and Q('.15') <= U <= Q('.165') < W < S == n <= Q('.35')
    for price in (*p[0], *p[1], *mp, *diff):
        assert len(price) == 7
        price.extend([0]*21)
    return row


def prepare(data):
    """Validate all boxes, even for a sample run."""
    assert type(data) is list and len(data) == 2
    rows, widths = data
    assert type(rows) is list and len(rows) == len(TARGET) == COUNTS[0]
    assert mix._integers(widths) and tuple(map(tuple, widths)) == WIDTHS
    assert len(widths) == COUNTS[1]
    for row, goal in zip(rows, TARGET, strict=True):
        _check(row, goal)
    source = mix.prepare(json.loads((HERE/'mixtures.json').read_text(encoding='ascii')))[0]
    return [[(0, row) for row in rows],
            [(1, _subinterval(source, key)) for key in widths]]


def _blend(row):
    box, par, sg, w, p, prices, levels, gap, start, table = row
    U, W = th.rats(par)
    S, eta = th.rats(sg)
    l, u, a, b = th.rats(box[:4])
    L = l-b*b
    # The fifth-ball interpolation and the third anchor row use S0.
    f, _, _ = th.free_rows(box, (U, W), w, th.frozen(p))
    fifth = (f[-4], f[4])
    assert all(r[3] <= 0 for r in fifth)
    more = [(*r[:3], r[3]-a-b, r[4]-r[3]*a+a*a-Q('.8')*(b-a)) for r in fifth]

    # Expand 24 vectors into the layout of mixtures group 3. Discard
    # the placeholder third anchor and the equal-weight level bounds.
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
    if a >= Q('.056'):
        # Nonnegative covariance preserves the untilted bound on the mean.
        s0 = 16*(Q(3, 8)-u+a*a)
        assert eta >= 0 and 0 < s0 <= S and W <= S
        mid = max(mid, th.root(1+s0/2-2*W)/th.upper(2))
    anchor = [(*v, 0, L-1) for v in coef]
    sides = []
    for sign in (1, -1):
        ball = (0, 0, 0, -sign*(a+b), a*a-u-Q('.61')*(b-a))
        sides.append([ball, *anchor]+[(*r[:3], sign*r[3], r[4]) for r in more])
    positive = []
    for j in range(1, levels+1):
        v = mid+Q(gap*(2*j-1-levels), 2*th.UNIT)
        positive.append((v/2+A, v, v/2+C, 0, L-1))
    return layers.alternating(start, table, sides, positive)


def replay(job):
    kind, row = job
    assert kind in (0, 1)
    value = _blend(row) if kind == 0 else layers.low(row)
    assert type(value) is int and 0 < value < th.DENOM
    return value
