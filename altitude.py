"""Exact five-contact checks for large weights and high deletion heights.

Call weights() for the weight bound. For the three certificate tables,
supply decoded data to prepare(), then use threshold.load_engine() in
each worker before calling replay() on a single job.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
from math import ceil
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import flanks as fl
import layers
import marked
import threshold as th
import verify_five as five
from threshold import (DENOM, EDGES, N, UNIT, aboveroot, belowroot,
                       common_scale, dot, falls, moments, parts, rats)

assert HERE == fl.HERE == layers.HERE == marked.HERE == th.HERE
assert Path(five.__file__).resolve().parent == HERE
assert UNIT == fl.D == 10**8 and DENOM == 2**56 and N == 6
EXPECTED = (72056928417021776, 72056225416607500, 72057411277668528)
CAP = Q(22, 100)


def vector(v, length):
    assert type(v) is list and len(v) == length and all(type(x) is int for x in v)


def prepare(data):
    """Check both sides of the defect split and the entire upper interval."""
    assert type(data) is list and len(data) == 3
    assert (33*12763000)**2 > 49*36200000*UNIT and 61000000**2 > 36200000*UNIT
    jobs = ([], [], [])
    for group, rows in enumerate(data):
        assert type(rows) is list and len(rows) == (14, 15, 98)[group]
        end = 8000000 if group < 2 else 8750000
        for row in rows:
            assert type(row) is list and len(row) == (8, 9, 5)[group]
            box, w, p, eff = row[:4]
            vector(box, 6)
            assert box[:2] == [36150000, 36200000]
            assert end == box[2] < box[3] and box[4:] == [33*end//7, 61000000]
            end = box[3]
            layers.matrix(w, 9, 29)
            layers.matrix(p, 3, 7)
            vector(eff, 2)
            if group == 0:
                prices, theta, step, levels = row[4:]
                layers.matrix(prices, 9, 13)
                vector(theta, 4)
                assert type(step) is type(levels) is int and step > 0 and levels > 0
            elif group == 1:
                low, high, prices, theta, biases = row[4:]
                assert type(low) is type(high) is int and (low, high) == (22, 100)
                assert len(prices) == len(theta) == len(biases) == 6
                for table, cut, bias in zip(prices, theta, biases, strict=True):
                    layers.matrix(table, 9, 8)
                    vector(cut, 4)
                    vector(bias, 3)
                    assert min(bias) >= 0
            else:
                vector(row[4], 4)
            jobs[group].append((group, row))
        assert end == (8750000 if group < 2 else 12763000)
    return jobs


def excluded(t, cap, L):
    """Test both possible greedy edge orders for a total mass t."""
    assert 0 < t <= 6*cap and t < 1
    for middle in ((2, 3), (3, 2)):
        # Solve (I+E)x = 1. The off-diagonal row sums are at most t.
        G = [[Q(i == j) for j in range(4)]+[Q(1)] for i in range(4)]
        for k, edge in enumerate((0, 1, *middle, 4, 5)):
            i, j = EDGES[edge]
            G[i][j] = G[j][i] = max(Q(0), min(cap, t-k*cap))
        for i in range(4):
            assert G[i][i] > 0
            G[i] = [x/G[i][i] for x in G[i]]
            for j in range(4):
                if j != i:
                    G[j] = [x-G[j][i]*y for x, y in zip(G[j], G[i], strict=True)]
        if (1-2*L)*sum(row[-1] for row in G) >= 1:
            return False
    return True


def tighten(box, cap):
    z = th.parameters(box)
    assert z is not None
    l, u, a, b, m, H, S, n, n0, L = z
    lo, hi = Q(0), min(S, 6*cap)
    assert 16*(Q(3, 8)-u+a*a) <= hi
    if excluded(hi, cap, L):
        for _ in range(16):
            mid = (lo+hi)/2
            if excluded(mid, cap, L):
                hi = mid
            else:
                lo = mid  # Only the upper endpoint is used as a bound.
    bound = Q(ceil(hi*UNIT), UNIT)
    assert 0 < bound <= S < 1 and L > Q(1, 3)
    return l, u, a, b, m, H, bound, min(n, bound, 3*cap), n0, L


def projections(z, prices):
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
    sc, A = common_scale(base+[x*t for x in mix]+G2+[CAP/N, S/falls(N, 2)])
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


def marked_pairs(F, extra, theta, biases, outer):
    bags = marked.shapes(extra, theta, biases, outer)
    assert len(bags) == (6, 10)[outer]
    peak = count = 0
    for (i, k), (j, w) in combinations_with_replacement(bags, 2):
        # Each block keeps its cuts. Fix traversal order for reproducibility.
        for perm in reversed(list(permutations(range(4)))):
            if outer and perm[k] != w:
                continue
            if {perm[x] for x in EDGES[i]} != set(EDGES[j]):
                continue
            count += 1
            value = th.compare(bags[i, k], bags[j, w], perm, F[i], F[j])
            peak = max(peak, value)
    assert count == (84, 60)[outer]
    return peak


def split(row, group):
    box, w, p, eff = row[:4]
    z = tighten(box, CAP if group == 0 else Q(1))
    # Keep the direct rows from the original parameters. Interpolate
    # before replacing any coefficients of the first anchor.
    f, extra = th.build(box, w)
    f.append(th.concentration(f, z))
    k = Q(23, 20)
    c2, lines = fl.coeff(z, p, t=Q('.05'), d=Q('.04'))
    f.append((*c2, *f[1][3:]))
    if group == 0:
        prices, theta, step, levels = row[4:]
        A = projections(z, prices)
        assert min(A[:3]) > 0
        f[1] = (*A[:3], *f[1][3:])
        f.append((*A[6:], *f[1][3:]))
    for j in (1, 2):
        ok, _ = fl.check(*fl.setup(z, f[1][j], k, lines, j == 1), eff[j-1])
        assert ok, (box, j, eff)
    # Only the mixture is a valid inequality.
    aux = (f[5][0], -Q(eff[0], UNIT), -Q(eff[1], UNIT), *f[5][3:])
    f.append(tuple((x+k*y)/(1+k) for x, y in zip(aux, f[1], strict=True)))

    if group == 0:
        a, b, c, d = rats(theta)
        outer = th.Block([*extra, (-a, -b, -c, 1, -d)])
        return (th.compare(outer, outer, (0, 3, 2, 1), f, f),
                layers.central(f, extra, A, theta, step, levels))

    _, _, prices, cuts, bias = row[4:]
    # A largest edge need not belong to a largest matching.
    co = th.marked(z[6], z[7], z[-1], (CAP, 0, 1, 1), th.frozen(prices), matching=False)
    F = []
    for i, C in enumerate(co):
        anchors = [(*r, *f[1][3:]) for r in C]
        swapped = tuple(sorted(5-j if j >= 2 else j for j in EDGES[i]))
        m1, m2, _ = co[EDGES.index(swapped)][0]
        anchors.append((m1, m2, m2-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *anchors])
    theta = [rats(cut) for cut in cuts]
    biases = [(*rats(d), 0) for d in bias]
    return tuple(marked_pairs(F, extra, theta, biases, outer) for outer in (0, 1))


def replay(job):
    """Return an integer upper numerator for one complete box."""
    group, row = job
    assert group in (0, 1, 2)
    values = (fl.high(row),) if group == 2 else split(row, group)
    assert all(type(v) is int and 0 < v < DENOM for v in values)
    return max(values)



# Large weights. L is the sum of the weights at the first three ranks.
ELL, UPPER = Q('.361'), Q('.3625')
MU, SHIFT = Q('.175'), Q('.027')
G = 1-2*ELL
D = G/MU-1
assert 0 < D < 1 and MU < 1-G-3*MU < G
_, slope, T, P = five.chord(D, D)
gamma = P-slope
assert gamma > 0
E2 = (G-Q(1, 5))**2+3*(MU-Q(1, 5))**2+(1-G-3*MU-Q(1, 5))**2


def corners(k, j, lo, hi):
    """Vertices of the cells for column j of sphere k on [lo,hi]."""
    rate = G if j < 3 else MU
    base = max(j*MU, 1-(5-j)*G)

    def lower(x):
        return max(base, x+(j-3)*rate)

    def rmax(x):
        if k == 0:
            return Q(0)
        if k == 4:
            return D
        return (2*G+x-1)/MU

    def gap(x):
        return (j*G-lower(x))/MU-rmax(x)

    pivots = {lo, hi}
    breaks = [D, Q('.8'), Q('.925'), Q('1.025'), 2*D] if k == j == 3 else []
    for rb in breaks:
        for x in (1-2*G+MU*rb, 3*G-MU*rb):
            if lo < x < hi:
                pivots.add(x)
    turn = base-(j-3)*rate
    if lo < turn < hi:
        pivots.add(turn)
    grid = sorted(pivots)
    for left, right in zip(grid, grid[1:]):
        if gap(left) > 0 > gap(right):
            pivots.add(left+(right-left)*gap(left)/(gap(left)-gap(right)))
    for L in sorted(pivots):
        A = lower(L)
        W = (j*G-A)/MU
        r = rmax(L)
        assert r >= 0 and W >= 0
        for R in sorted({Q(0), r, min(r, W), *(x for x in breaks if x < r)}):
            yield L, A, W, R, min(R, W)


def second_order(lo, L, W, R, Z):
    """Twenty alternate lower bounds for the third gap of sphere 3."""
    V2 = L-Q(3, 10)+E2
    F = (4*W+9*R)/25
    center = (2*(3*G-lo)-3*(2*G+lo-1))/(5*MU)
    assert D > center
    loss = max(Q(0), (R-D)*(2*D-R))
    MM = D*F-2*center*(2*W-3*R)/25+center**2/5-9*loss/25
    r0 = (2*G+lo-1)/MU
    VN = (D/4-Q(1, 5))*R-(2*R*r0-r0**2)/20+E2+2*G-1+L-loss/4
    for i in (95, 90, 85, 80):
        s = Q(i, 100)
        t = s*s-1
        c = 1/(2*s*(s+five.lo(1-D))**2)
        af = MM-2*t*(F-Z)+t*t*Q(6, 5)
        bv = VN-2*t*(Q(1, 2)-G+(R-Z)/4)+(2*t+t*t)*V2
        for j in (35, 45, 55, 65, 75):
            y = Q(j, 100)
            assert 1/(4*s) >= -c*t*(y+1/(4*y))
            yield s*L/2+(Q(3, 5)-(Z-3*R/5)/2)/(2*s)-c*(af*y+bv/y)/2


def entries(k, j, lo, hi):
    q = 1-Q(j, 5)
    n = 5-k
    delta = max(0, j-k)
    out = []
    for L, A, W, R, Z in corners(k, j, lo, hi):
        O = R-delta*D if k else ((5-j)*(1-2*UPPER)-1+A)/G
        if k == j == 4:
            A = 1-G+MU*R  # Keep W and Z from the original lower bound.
        bound = q*W-j*O/5
        shift = SHIFT*(gamma*(A-Q(j, 5))-slope*bound/5-T*five.hi(E2*q*j)/2)
        if k == 0:
            out.append(([shift], UPPER))
            continue
        H2 = Q(k, 5*n)+Q(2, n)*((hi if k == 3 else 1-MU)-Q(k, 5))+E2
        est = gamma*A+slope*j/5-P*delta/n-slope*(Z-j*R/5)/n-T*five.hi(q*j*H2)/2
        values = [est]
        if k == j == 3:
            values.extend(second_order(lo, L, W, R, Z))
        out.append(([val+shift for val in values], 1-ELL-SHIFT*(1+R/n-5*G)/5))
    return out


def plane(candidates, offset, q):
    # Minimise each formula over corners before maximising over formulas.
    scaled = []
    for vals, rhs in candidates:
        assert all(type(v) is Q for v in vals+[rhs, q, offset]) and rhs+q > 0
        scaled.append([(five.scale(v)+offset)/(rhs+q) for v in vals])
    return max(map(min, zip(*scaled, strict=True)))


def poly(lo, hi):
    rows = [tuple(-int(i == j) for i in five.J)+(0,) for j in five.J]
    for k in (0, 3, 4):
        bounds = [entries(k, j, lo, hi) for j in five.J]
        for direction in five.DIRECTIONS[k]:
            t = [Q(i, 1000) for i in direction]
            p = [v/5 for v in five.apply(five.B5, t)]
            q = five.dot(t, p)
            co = [plane(c, 2*x, q) for c, x in zip(bounds, p, strict=True)]
            rows.append(tuple(v*10**7//1 for v in co)+(10**7,))
    assert len(rows) == 20 and any(min(r) > 0 for r in rows)
    assert all(type(a) is int for r in rows for a in r)
    return rows


def weights():
    """Check every pair of feasible bases, including cross-interval pairs."""
    points = []
    step = Q(5, 1000)
    assert 3*MU+25*step == 1-2*MU
    for i in range(25):
        lo = 3*MU+i*step
        points.extend(five.vertices(poly(lo, lo+step)))
    assert len(points) == 1269
    peak = 0
    for i, (z, p, q) in enumerate(points):
        hz = five.apply(five.H5, z)
        for y, t, s in points[:i+1]:
            num = q*t*t+s*p*p-2*t*p*five.dot(hz, y)
            den = 5*p*p*t*t
            peak = max(peak, -(-num*UNIT//den))
    assert peak == 99897495 < UNIT
    return peak
