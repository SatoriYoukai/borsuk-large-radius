"""Low-height certificates with mixtures and complementary projection levels.

prepare(data) validates all four covers, including unsampled boxes.
Call replay(row) after threshold.load_engine() in each worker.
Build threshold.rs with overflow checks.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import layers
import threshold as th
from threshold import N, UNIT, aboveroot, belowroot, dot, falls, rats

assert th.HERE == layers.HERE == HERE
assert N == 6 and UNIT == 10**8 and th.DENOM == 2**56
EXPECTED = (72057554453399344, 72057484472430176,
            72057567190363824, 72057583435733388)

# Pole transfer at l = .361. The j-th interval starts at (12+j)/400.
EPS = (132, 145, 155, 185, 185, 180, 196, 202, 207, 210,
       203, 205, 207, 207, 198, 197, 193, 190, 181, 176)


def _cover(l, nodes, caps):
    """Consecutive closed boxes. Units 1e-4 for l,caps and 1e-5 for h.
    A zero cap specifies M <= .15 without a matching restriction.
    """
    for a, b, p in zip(nodes[:-1], nodes[1:], caps, strict=True):
        assert a < b
        U, W = (p, p) if p else (1500, 10000)
        yield [l*10000, 36200000, a*1000, b*1000, U*10000, W*10000]


TARGET = (
    [*_cover(3610, [3162, 3800, 4000, 4250, 4500, 4750, 4950, 5200, 5400,
                    5600, 5800, 6000, 6400, 6800, 7000, 7200, 7600, 8000],
             [0, 1500, 1300, 1250, 1250, 1200, 1150, 1150, 1100, 1100,
              1100, 1025, 1025, 1025, 1025, 1100, 1100]),
     *_cover(3615, [3800, 4100, 4300, 4500, 4750, 4950, 5200, 5400, 5600,
                    5800, 6000, 6400, 6800, 7000, 7200],
             [0, 0, 0, 1450, 1300, 1250, 1200, 1200, 1150, 1150,
              1050, 1050, 1050, 1050])],
    [*_cover(3616, [4500, 4750, 4900], [0, 0]),
     *_cover(3617, [4900, 5050], [0]),
     *_cover(3618, [5050, 5125, 5200], [0, 0]),
     *_cover(3618, [5125, 5220], [1400])],
    list(_cover(3618, [5200, 5400, 5600, 5800, 6000, 6200, 6400, 6600,
                       6800, 7000, 7200, 7600, 8000],
                [1350, 1300, 1275, 1250, 1250, 1200, 1200, 1150,
                 1150, 1150, 1200, 1200])),
    list(_cover(3618, [5200, 5400, 5600, 5800], [1400, 1350, 1300])),
)


def _height(box):
    l, u, a, b, m0, H = rats(box)
    assert Q('.361') <= l <= u == Q('.362') and 0 <= m0 <= H == Q('.61')
    assert Q('.03162') <= a < b <= Q('.08') and len(EPS) == 20
    if m0:
        G = 1-2*l
        end = a
        for j, e in enumerate(EPS):
            x, y = max(a, Q(12+j, 400)), min(b, Q(13+j, 400))
            if x < y:
                assert end == x
                end = y
                C = G/2+x*x/(G+2*x*x)
                assert m0 <= x*(1/C-1+Q(e, 1000))
        assert end == b


def _integers(x):
    return type(x) is int or (type(x) is list and all(map(_integers, x)))


def _validate(row, goal, family, index):
    assert type(row) is list and _integers(row)
    # Only the indicated records add further mixtures.
    length = (10, 9, 11 if index in (0, 6) else 9, 13 if index < 2 else 11)
    assert len(row) == length[family]
    box, par, w, p = row[:4]
    levels, gap, start, table = row[-4:]
    assert len(box) == 6 and len(par) == 2 and box[:4]+par == goal
    _height(box)
    U, W = rats(par)
    assert 0 < U <= Q('.15') and U <= W <= 1
    S, n, _, L = th.reduced(box, W)[6:]
    assert Q('.3546') <= L < Q(3, 8) and 0 < n == S <= Q('.35')
    width = 1+6*(U < S)+21*(W < S)
    layers.matrix(w, 9, 29)
    assert len(p) == 2
    for t in p:
        layers.matrix(t, 9, width)
    if family == 0:
        layers.matrix(row[4], 3, width)
        layers.matrix(row[5], 2, width)
        assert (levels, gap) == ((5, 450000) if index in (4, 22) else (3, 900000))
    else:
        layers.matrix(row[4][:13], 13, width+196)
        layers.matrix(row[4][13:], 2, width)
    if len(row) >= 11:
        assert [m[0] for m in row[5]] == [15, 18, 22]
        for mix in row[5]:
            layers.matrix(mix[1:], 3, width+196)
        layers.matrix(row[-5], 0 if family == 2 and index == 6 else 3, width+196)
    if family == 3:
        slope = 600
        if len(row) == 13:
            gamma, alpha, beta, price = row[6]
            assert [gamma, alpha, beta] == [(94500, 92200)[index], 52000, -68000]
            assert max(abs(gamma), abs(gamma+alpha*S), abs(gamma+beta*S)) <= 500000
            layers.matrix(price, 3, width+196)
            slope = row[7]
        assert 0 <= slope*S <= 5000
        assert (levels, gap, slope) == ((5, 150000, 1200), (7, 180000, 700),
                                        (5, 250000, 600))[index]
    assert levels > 0 and gap > 0 and start in (0, 1)
    assert len(table) == 10 and all(len(step) == 20 for step in table)
    assert table[-1][19]+table[-2][19] == UNIT
    for j, step in enumerate(table):
        rho, width, c, _ = rats(step[16:])
        assert rho >= 0 and 0 <= 2*c <= width
        assert (width > 0) == (j < len(table)-2)
        rats(step[:16])


def prepare(data):
    """Check every record before selecting jobs, including in sample mode."""
    assert type(data) is list and len(data) == len(TARGET) == 4
    assert tuple(map(len, TARGET)) == (31, 6, 12, 3)
    assert 3162000**2 < (36100000-36000000)*UNIT  # four-anchor shortcut
    for family, (group, goals) in enumerate(zip(data, TARGET, strict=True)):
        assert type(group) is list and len(group) == len(goals)
        for i, (row, goal) in enumerate(zip(group, goals, strict=True)):
            _validate(row, goal, family, i)
    return tuple(data)


# Same six-draw moments as layers.low.
TAU = Q(3, 50)
D = 3000000  # integral scale for all objectives, including the affine row


def _scales(S, L, U, W):
    root = belowroot(1-S)
    rem, inv = 1-root, 1/root
    a = Q(1)
    base, tilt = [], []
    for j in range(N+1):
        if j:
            a *= Q(3-2*j, 2*j)
            rem -= abs(a)*S**j
            inv -= 2*j*abs(a)*S**(j-1)
        x = a*(S/4)**j/falls(N, j)
        base.append(x/(12 if j else 48))
        if j < N:
            tilt.append(x*TAU*S/(N-j))
    assert min(rem, inv) >= 0
    geom = [t*S**j/falls(N, j) for t, k in ((4-8*L, 3), (-4, 4))
            for j in range(k+1)]
    sc, nums = th.common_scale(base+tilt+geom+[U/N, W/N, S/falls(N, 2)])
    return sc, nums[:7], nums[7:13], nums[13:22], nums[22:], (rem, inv, rem+abs(a)*S**N)


@lru_cache(None)
def _partial(z):
    """Falling-factorial sums for the adjugate and determinant on four draws."""
    h = [0]*9
    for kind, monomial, value in th.monomials():
        counts = list(z)
        for edge in monomial:
            value *= counts[edge]
            counts[edge] -= 1
        h[4*kind+len(monomial)] += value
    return h


def _corrections(m, h, G, scales, S, U, W):
    """Return all corrections at scale 60*sc, with 28 blocks of seven."""
    u, w, x = scales
    original = [dot(h, G)]
    if U < S:
        original.extend(m[k]*(u-(m[k]-1)*x) for k in range(6))
    if W < S:
        for i in range(3):
            original.extend(m[k]*(w-(m[i]+m[5-i]-int(k in (i, 5-i)))*x)
                            for k in range(7))
    out = [60*t for t in original]
    for i, j in combinations_with_replacement(range(7), 2):
        A = m[i]*(m[j]-int(i == j))
        if not A:
            out.extend([0]*7)
            continue
        z = list(m)
        z[i] -= 1
        z[j] -= 1
        # G already divides each degree d by (6)_d. Reserve two more draws.
        h4 = _partial(tuple(z))
        out.append(A*sum(t*g*(60//((6-d)*(5-d)))
                         for t, g, d in zip(h4, G, (0, 1, 2, 3, 0, 1, 2, 3, 4),
                                            strict=True)))
        out.extend(A*(12*u-15*z[k]*x) for k in range(6))
    assert len(out) == len(original)+196
    return out


def _errors(tails, S, weights, affine, slope):
    """Absolute errors in objective order, before the final -sqrt(2)."""
    rem, inv, tail5 = tails
    norms = [aboveroot(Q(j*(4-j), 4)) for j in (1, 2, 3)]
    level = [aboveroot(Q(1, 2)), aboveroot(1), aboveroot(Q(1, 2))]
    tilt = [aboveroot(Q(j*(4-j), 2))*TAU*S*tail5 for j in (1, 2, 3)]
    common = rem/2+inv*S/4
    err = []
    for k in (1, 2, 3):
        for j, norm in enumerate(norms):
            v = norm*(rem*aboveroot(Q(1, k)-Q(1, 4))+inv*S/4)
            err.append(v+tilt[j] if k == 2 else v)

    def mixture(k):
        bound = rem*(aboveroot(Q(1, 4))+Q(k, 100)*aboveroot(Q(3, 4)))+inv*S/4
        err.extend(norm*bound+tilt[j] for j, norm in enumerate(norms))

    mixture(12)
    err.extend(level[j]*common for j in (1, 0, 2))  # mean first
    for k in weights:
        mixture(k)
    if affine:
        g, a, b = affine
        bound = common+aboveroot(2)*(abs(g)*rem+max(abs(a), abs(b))*S*tail5)/10**6
        err.extend(norm*bound for norm in norms)
    if slope:
        bound = common+aboveroot(2)*Q(slope, 10000)*S*tail5
        err.extend(norm*bound for norm in level)  # mean second
    return err


def _coefficients(row, S, L, U, W):
    """New anchor rows and the three bounds used at positive levels."""
    prices = list(row[4])
    weights, affine, slope = [], (), 0
    if len(row) >= 11:
        for k, *p in row[5]:
            weights.append(k)
            prices.extend(p)
        if len(row) == 13:
            g, a, b, p = row[6]
            affine, slope = (g, a, b), row[7]
            prices.extend(p)
        elif row[-5]:
            slope = 600
        prices.extend(row[-5])
    nz = [[(i, t) for i, t in enumerate(p) if t] for p in prices]
    peaks = [None]*len(nz)
    sc, B, T, G, scales, tails = _scales(S, L, U, W)
    samples = list(zip(th.parts(7, N), th.moments(), strict=True))
    assert len(samples) == 924
    # u is the untilted two-anchor objective. odd contains the terms
    # proportional to tau*(Delta_13+Delta_23), with tau = 3/50.
    u, odd = {}, {}
    for m, (cells, _, _) in samples:
        u[m] = [dot(c[::2], B) for c in cells[3:6]]
        odd[m] = [dot(c[1::2], T) for c in cells[3:6]]
    J, sym = {}, {}
    if slope:
        for m in u:
            x, y, z = odd[tuple(m[i] for i in (0, 2, 1, 4, 3, 5, 6))]
            J[m] = (x, y, y-z)  # swap ranks 3,4; now proportional to -tau*Y
            sym[m] = [600*u[m][j]+slope*(odd[m][j]+J[m][j]) for j in range(3)]

    for m, (cells, h, _) in samples:
        ext = _corrections(m, h, G, scales, S, U, W)
        rev = tuple(m[i] for i in (5, 4, 2, 3, 1, 0, 6))
        first = [dot(c, B) for c in cells[:3]]
        second = [u[m][j]+odd[m][j] for j in range(3)]
        third = [dot(c, B) for c in cells[6:]]
        obj = [D*v for v in first+second+third]

        def mixture(k):
            obj.extend((D//100)*(k*first[j]+(100-k)*second[j]) for j in range(3))

        mixture(12)
        x, y, z = u[m]
        obj.extend((D//2)*t for t in (y+u[rev][1], 2*x-y, 2*z-y))
        for k in weights:
            mixture(k)
        if affine:
            for j, v in enumerate(u[m]):
                obj.append(D*v+6*g*(first[j]-v)+50*(a*odd[m][j]-b*J[m][j]))
        if slope:
            x, y, z = sym[m]
            obj.extend((D//1200)*t for t in (2*x-y, y+sym[rev][1], 2*z-y))
        # Use direct-order corrections even for an averaged objective.
        for j, (v, p) in enumerate(zip(obj, nz, strict=True)):
            y = 60*v*10**7+D*sum(ext[i]*w for i, w in p)
            if peaks[j] is None or y > peaks[j]:
                peaks[j] = y

    out = []
    errors = _errors(tails, S, weights, affine, slope)
    for peak, err in zip(peaks, errors, strict=True):
        y = -Q(peak, 60*D*sc*10**7)-err
        out.append(layers.fl.down(y*(belowroot(2) if y >= 0 else aboveroot(2))))
    anchor = [out[j:j+3] for j in (0, 3, 6, 9)]
    for j in range(15, 15+3*(len(weights)+bool(affine)), 3):
        anchor.append(out[j:j+3])
    mid, A, C = out[12:15]
    if slope:
        A, mid, C = out[-3:]
    return anchor, A, mid, C, bool(slope)


def _extended(row):
    box, par, w, p = row[:4]
    levels, gap, start, table = row[-4:]
    U, W = rats(par)
    _, u, a, b, _, _, S, _, _, L = th.reduced(box, W)
    # The fifth-ball interpolation uses the original first anchor.
    f, _, _ = th.free_rows(box, (U, W), w, th.frozen(p))
    fifth = (f[-4], f[4])
    assert all(r[3] <= 0 for r in fifth)
    more = [(*r[:3], r[3]-a-b, r[4]-r[3]*a+a*a-(b-a)*Q('.8')) for r in fifth]
    coef, A, mid, C, tilted = _coefficients(row, S, L, U, W)
    anchor = [(*t, 0, L-1) for t in coef]
    sides = []
    for sign in (1, -1):
        ball = (0, 0, 0, -sign*(a+b), a*a-u-Q('.61')*(b-a))
        sides.append([ball, *anchor]+[(*r[:3], sign*r[3], r[4]) for r in more])

    if not tilted and W <= S:
        s0 = 16*(Q(3, 8)-u+a*a)
        assert 0 < s0 <= S and 1+s0/2-2*W > 0
        mid = max(mid, th.root(1+s0/2-2*W)/th.upper(2))
    extra = []
    for j in range(1, levels+1):
        v = mid+Q(gap*(2*j-1-levels), 2*UNIT)
        extra.append((v/2+A, v, v/2+C, 0, L-1))
    return layers.alternating(start, table, sides, extra)


def replay(job):
    """Replay one prepared box, returning its largest squared-distance numerator."""
    value = layers.low(job) if len(job) == 10 else _extended(job)
    assert type(value) is int and 0 < value < th.DENOM
    return value

