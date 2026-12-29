"""High deletion heights and large matching sums for .361 <= r <= .3615.

Use prepare(data, source) before replay. Each worker loads the same
integer engine as threshold.py. Bounds are numerators over 2**56.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import altitude
import directed
import edge_cases
import flanks as fl
import layers
import marked
import matching_cases
import span
import threshold as th
from altitude import vector
from flanks import lo, hi
from threshold import (DENOM, EDGES, N, UNIT, aboveroot, belowroot,
                       common_scale, dot, falls, moments, parts, rats, root, upper)

assert all(m.HERE == HERE for m in (altitude, directed, edge_cases, fl, layers,
                                    marked, matching_cases, th))
assert Path(span.__file__).resolve().parent == HERE
assert UNIT == 10**8 and DENOM == 2**56 and N == 6
COUNTS = (54, 110, 12, 39)
EXPECTED = (72057582685233568, 72057584859192204, 72057500544902540, 72057589940676480)
SAMPLES = ((0,), (0,), (0,), (0,))
# Height endpoints, required matching lower bound and maximum edge cap.
BANDS = ((4000000, 8000000, 180, 150),
         (8000000, 8250000, 195, 175),
         (8250000, 8375000, 180, 165))


def matrix(table, n, width):
    assert type(table) is list and all(type(r) is list for r in table)
    layers.matrix(table, n, width)


def high_record(row, ordinary):
    box, w, p, eff = row[:4]
    vector(box, 6)
    assert box[:2] == [36100000, 36150000] and box[-1] == 61000000
    a, b = box[2:4]
    assert 8000000 <= a < b <= 12753800
    matrix(w, 9, 29)
    matrix(p, 3, 7)
    vector(eff, 2)
    if ordinary:
        assert len(row) == 5 and a >= 9000000
        vector(row[4], 4)
        low, cap = 0, 1000
    else:
        vector(row[4:6], 2)
        low, cap = row[4:6]
        assert (low, cap) in ((0, 200), (0, 250), (250, 1000))
        if low:
            prices, theta, biases = row[6:]
            assert all(type(t) is list and len(t) == 6 for t in (prices, theta, biases))
            for t, cut, d in zip(prices, theta, biases, strict=True):
                matrix(t, 9, 8)
                vector(cut, 4)
                vector(d, 3)
                assert min(d) >= 0
        else:
            prices, cut, step, levels = row[6:]
            matrix(prices, 9, 13)
            vector(cut, 4)
            assert type(step) is type(levels) is int and (step, levels) == (100000, 26)
    if cap == 200:
        assert 8375000 <= a < b <= 9000000
        # The unshifted weight bound already dominates 33a/7.
        g = 1-2*Q('.361')
        assert g/2+Q('.09')**2/g < Q(7, 40)
        assert box == span.make_box(3610, 3615, a, b)
    else:
        assert box[4] == 33*a//7
    return a, b, low, cap


def check_mark(group, row, source):
    oriented = group == 3
    if oriented:
        i, a, b, E, J, U, W, l, u, vec, prices = row
        assert 8000000 <= a < b <= 9000000
        assert 165 <= E <= U <= 250 and J == 0 and W == 450
    else:
        i, a, b, P, U, W, E, J, l, u, vec, prices = row
        assert 0 < J <= E <= U and P <= W
        if group == 0:
            assert 4000000 <= a < b <= 8000000 and (P, U, W) == (180, 150, 300)
        else:
            assert 8000000 <= a < b <= 8400000 and P in (180, 195) and (U, W) == (175, 350)
    vector(row[:-2], 9 if oriented else 10)
    assert (l, u) == (3610, 3615) and 0 <= i < len(source)
    w = source[i][2]
    matrix(w, 9, 29)
    vector(vec, 196 if oriented else 100)
    assert type(prices) is list and len(prices) == (12 if oriented else 6)
    width = len(prices[0][0])
    assert width in ((83,) if oriented else (49, 70))
    for t in prices:
        matrix(t, 9 if oriented else 11, width)
    return w


def cover_matching(rows, bands):
    for start, stop, need, cap in bands:
        cuts = {start, stop} | {x for r in rows for x in r[1:3] if start < x < stop}
        for a, b in pairwise(sorted(cuts)):
            # Cover twice min(y,need/2), where y is the smaller marked edge.
            ranges = [(2*max(J, P-U), 2*(need-max(E, P//2)))
                      for _, x, y, P, U, W, E, J, *_ in rows
                      if x <= a and b <= y and P <= need and cap <= U and 2*cap <= W]
            edge_cases.spans(ranges, 2*max(0, need-cap), need)


def prepare(data, source):
    assert type(data) is list and len(data) == 4 and len(source) == 34
    assert tuple(map(len, data)) == COUNTS
    assert (33*12753800)**2 > 49*36150000*UNIT and 61000000**2 > 36150000*UNIT
    jobs = ([], [], [], [])
    runs = []
    for group, rows in enumerate(data):
        assert type(rows) is list
        for j, row in enumerate(rows):
            assert type(row) is list
            if group == 1:
                runs.append(high_record(row, j < 32))
                jobs[group].append((group, row, None))
            else:
                jobs[group].append((group, row, check_mark(group, row, source)))
    assert Counter(r[2:] for r in runs) == {(0, 1000): 32, (0, 250): 19,
                                          (0, 200): 13, (250, 1000): 46}
    cover_matching(data[0], BANDS[:1])
    cover_matching(data[2], BANDS[1:])
    # Combine the two remaining groups along the maximum single deficit.
    cuts = {8000000, 8250000, 8375000, 9000000, 12753800}
    cuts.update(x for r in runs for x in r[:2])
    cuts.update(x for r in data[3] for x in r[1:3])
    for a, b in pairwise(sorted(cuts)):
        high = [(x, y) for l, u, x, y in runs if l <= a and b <= u]
        edge_cases.spans(high, 0 if a >= 9000000 else 250, 1000)
        if 8375000 <= a < 9000000:
            edge_cases.spans(high, 0, 200)
        if a < 9000000:
            floor = 175 if a < 8250000 else 165 if a < 8375000 else 200
            ranges = [(r[3], r[5]) for r in data[3] if r[1] <= a and b <= r[2]]
            edge_cases.spans(ranges, floor, 250)
    return jobs


def remainder(z, cap, two_edges=True):
    """Norm bound for series tails only. Retain n for the row sums."""
    S, n = z[6:8]
    v = min(n, Q(3, 2)*max(cap, 2*S/5))
    if two_edges and S <= 2*cap:
        assert 141421357**2 > 2*UNIT**2
        v = min(v, Q(141421357, UNIT)*cap)
    return v


def projections(z, prices, cap):
    """Extend the six bounds in layers.more by a third anchor mixture."""
    l, u, a, b, m, H, S, n, n0, L = z
    t = Q('.10')
    v = Q(1)
    base, mix = [], []
    low = belowroot(1-n)
    U, V = 1-low, 1/low
    for j in range(N+1):
        if j:
            v *= Q(3-2*j, 2*j)
            U -= abs(v)*n**j
            V -= 2*j*abs(v)*n**(j-1)
        y = v*(S/4)**j/falls(N, j)
        base.append(y/(12*(1 if j else 4)))
        if j < N:
            mix.append(y*S/(N-j))
    assert U >= 0 and V >= 0
    G2 = [x*S**j/falls(N, j+1) for x, k in [(4-8*L, 3), (-4, 4)] for j in range(k+1)]
    sc, A = common_scale(base+[x*t for x in mix]+G2+[cap/N, S/falls(N, 2)])
    B, T, g2, E = A[:7], A[7:13], A[13:22], A[22:]
    assert len(E) == 2
    pool = list(parts(7, N))
    pos = {m: i for i, m in enumerate(pool)}
    cost, mult = [], []
    for (_, _, _, bv, tv, uv, mp), (cells, _, _), m in zip(
            fl.basis(), moments(), pool, strict=True):
        row = [dot(x, B) for x in cells[:3]]
        row.extend(dot(b1, B)+dot(t1, T)+dot(d1, T)
                   for b1, t1, d1 in zip(bv, tv, uv, strict=True))
        # T includes .10. The third mixture uses .05 and .07.
        for x, b1, t1, d1 in zip(row[:3], bv, tv, uv, strict=True):
            num = 30*x+70*dot(b1, B)+50*dot(t1, T)+70*dot(d1, T)
            row.append(-(-num//100))
        cost.append(row)
        mult.append([dot(x, g2) for x in mp]+[i*(E[0]-(i-1)*E[1]) for i in m[:6]])
    # Double all numerators. Only column 4 uses the complementary order.
    doubled = []
    for row, m in zip(cost, pool, strict=True):
        dp = [2*x for x in row]
        other = tuple(m[k] for k in (5, 1, 3, 2, 4, 0, 6))
        dp[4] = row[4]+cost[pos[other]][4]
        doubled.append(dp)
    out = []
    for j, p in enumerate(prices):
        hi = max(x[j]*10**7+2*dot(y, p) for x, y in zip(doubled, mult, strict=True))
        i = j % 3+1
        err = aboveroot(Q(i*(4-i), 4))*(
            U*aboveroot(Q(3, 4))+V*n/4 if j < 3 else
            (U/2 if j < 6 else U)+V*n/4+aboveroot(2)*t*S*(U+abs(v)*n**N))
        q = -Q(hi, 2*sc*10**7)-err
        out.append(fl.down(q*(belowroot(2) if q >= 0 else aboveroot(2))))
    return out


def setup(z, co, k, lines, second=False):
    l, u, a, b, m, H, S, n, N, L = z
    G = 1-2*l
    g = 1-2*u
    B = root(1/(1+S/2))
    J = (upper(1/(1-S))-1-S/2)/(2*S*S)
    c = B**3/8-S*max(0, 3*J/8-3*B**5/32)
    k0 = Q(1, 2)-B/4
    assert c > 0 and k0 > c*S and J > 0
    if second:
        assert S <= Q(4, 5)  # Spectral bound for the sign of the second projection.
        k0 = 2*k0-c*16*(Q(3, 8)-u+a*a)
        c = 0
        lines = []
    assert 3/(4*upper(1+S)) > Q(55, 100)
    assert all(lo(t) == t*UNIT for t in (S, co, k)) and k >= 0
    ts = []
    for j in [*range(0, 45, 2), *range(50, 121, 10), *range(135, 210, 15), 300]:
        t = min(H, m+Q(j, 1000))
        v = G*(1+t/a)-1
        assert v > 0
        ts.append([lo(g*(1+t/b)-1), hi(v), lo((g-2*b*t)/(g+2*b*b)),
                   hi((m+b)/(t+b)), hi((2 if second else upper(3))*upper(max(0, u-t*t)))])
        if t == H:
            break
    assert t == H and len(ts) >= 2
    return ([hi(k0), lo(c), hi(J), hi(S), lo(co), lo(k)],
            [[lo(x) for x in line] for line in lines], ts)


def split(row):
    box, w, p, eff, low, cap, prices, cuts, x, *rest = row
    cap = Q(cap, 1000)
    z = altitude.tighten(box, cap)
    S, n, _, L = z[6:]
    assert 0 < n <= S < 1 and Q(1, 3) < L < Q(3, 8)
    nz = remainder(z, cap)
    tail = (*z[:7], nz, *z[8:])
    f, extra = th.build(box, w)
    f.append(th.concentration(f, z))
    k = Q(23, 20)
    c2, lines = fl.coeff(tail, p, t=Q('.05'), d=Q('.04'))
    f.append((*c2, *f[1][3:]))
    if not low:
        A = projections(tail, prices, cap)
        assert min(A[:3]) > 0
        f[1] = (*A[:3], *f[1][3:])
        f.append((*A[6:], *f[1][3:]))
    for j in (1, 2):
        ok, _ = fl.check(*setup(z, f[1][j], k, lines, j == 1), eff[j-1])
        assert ok, (box, j, eff)
    aux = (f[5][0], -Q(eff[0], UNIT), -Q(eff[1], UNIT), *f[5][3:])
    f.append(tuple((a+k*b)/(1+k) for a, b in zip(aux, f[1], strict=True)))
    if not low:
        a, b, c, d = rats(cuts)
        outer = th.Block([*extra, (-a, -b, -c, 1, -d)])
        return (th.compare(outer, outer, (0, 3, 2, 1), f, f),
                layers.central(f, extra, A, cuts, x, rest[0]))

    # A largest edge need not lie in the largest matching.
    par = (Q(low, 1000), 0, cap, 1)
    co = th.marked(S, nz, L, par, th.frozen(prices), matching=False)
    F = []
    for i, C in enumerate(co):
        anchors = [(*r, *f[1][3:]) for r in C]
        swapped = tuple(sorted(5-j if j >= 2 else j for j in EDGES[i]))
        m1, m2, _ = co[EDGES.index(swapped)][0]
        anchors.append((m1, m2, m2-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *anchors])
    theta = [rats(cut) for cut in cuts]
    biases = [(*rats(d), 0) for d in x]
    return tuple(altitude.marked_pairs(F, extra, theta, biases, outer) for outer in (0, 1))


def marked_bounds(group, row, w):
    oriented = group == 3
    if oriented:
        i, a, b, E, J, U, W, l, u, vec, prices = row
        par = tuple(Q(v, 1000) for v in (E, J, U, W))
    else:
        i, a, b, P, U, W, E, J, l, u, vec, prices = row
        par = tuple(Q(v, 1000) for v in (max(E, P//2), max(J, P-U), U, W, P))
    if U <= 200:
        box = span.make_box(l, u, a, b)
    else:
        box = [l*10000, u*10000, a, b, 0, 61000000]
        box[4] = th.parameters(box)[4]*UNIT//1
    assert th.parameters(box)[6] <= 3*par[2]
    z = th.reduced(box, par[2])
    if not oriented:
        z = matching_cases.sharp(z, par)
    S, n, _, L = z[6:]
    assert 0 < n <= S < Q(2, 5) and Q(1, 3) < L < Q(3, 8)
    nz = remainder(z, par[2], not oriented)
    if oriented:
        assert Q('.35') < S < par[3] and par[1] == 0
        co = edge_cases.projections(S, nz, L, par, prices)
    else:
        assert n <= S-par[1]
        co = directed.coefficients(S, nz, L, par, prices, True, False)
    F, extra = edge_cases.anchors(box, w, z, co, par, matching=not oriented,
                                  allow_balance=False)
    edge_cases.averages(F, z)
    if not oriented:
        same, _ = directed.joint(z, par, False)
        Y = {}
        for j in (0, 5):
            c = same+(F[j][6][1]-F[5-j][6][1])/2
            Y[j] = (c/2+co[j][3][0], c, c/2+co[j][3][1])
    size = 12 if oriented else 6
    assert len(F) == size
    for sign, o in ((1, 4), (-1, 4+8*size)):
        f, g = th.part(F, extra, vec[:4], sign)
        theta = [rats(vec[i:i+4]) for i in range(o, o+4*size, 4)]
        bias = [rats(vec[i:i+4]) for i in range(o+4*size, o+8*size, 4)]
        for outer in (0, 1):
            if oriented:
                yield directed.oriented_test(f, g, z, sign, theta, bias, outer)
            elif sign == 1 and not outer:
                yield directed.central(f, g, z, theta, bias, Y, None)
            else:
                yield marked.test(f, g, z, sign, theta, bias, outer)


def replay(job):
    group, row, w = job
    assert type(group) is int and group in range(4)
    if group == 1:
        values = (fl.high(row),) if len(row) == 5 else split(row)
    else:
        values = tuple(marked_bounds(group, row, w))
        assert len(values) == 4
    assert all(type(v) is int and 0 < v < DENOM for v in values)
    assert max(values) <= EXPECTED[group]
    return max(values)
