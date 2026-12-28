"""Matching certificates on the squared-radius interval [.362, .3623].

The caller compiles threshold.rs with integer overflow checks. Heights
and decision vectors use units of 1e-8, squared radii 1e-4, defect bounds
1e-3 and multipliers 1e-7. Each record is replayed with its own bound
on the height of the fifth contact.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, pairwise, permutations
from pathlib import Path
import sys
import time

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import flanks
import marked
import strip
import threshold as th
from matching_data import tables
from threshold import (Block, DENOM, EDGES, GRID, I, N, aboveroot, belowroot,
                       common_scale, dot, falls, moments, parts, rats, root, upper)

assert th.HERE == flanks.HERE == marked.HERE == strip.HERE == HERE
assert N == 6 and DENOM == 2**56 and th.UNIT == 10**8
FAMILIES = ('tail', 'oriented', 'bridge')
COUNTS = (52, 62, 258)
EXPECTED = (72057575406806316, 72057593513159760, 72057592181853648)
BANDS = (
    ((4470000, 160),),
    ((5050000, 140),),
    ((5200000, 135), (5400000, 130), (5600000, 125), (6000000, 120), (6450000, 110)),
)


def coverage(rows, family):
    """Check the continuous matching interval on each closed height strip."""
    bands = BANDS[family]
    start = bands[0][0]
    end = (8000000, 7600000, 7600000)[family]
    top = (300, 160, 140)[family]
    heights = {h for h, _ in bands} | {end}
    for row in rows:
        i, a, b, P, U, W, E, J, lo, hi, vec, prices = row
        assert (lo, hi, U) == (3620, 3623, 150)
        assert 0 <= i < 34 and start <= a < b <= (8000000, 7750000, 7600000)[family]
        assert 0 < P <= W <= top and 0 <= J <= E <= U
        heights.update(t for t in (a, b) if t < end)
    count = 0
    for a, b in pairwise(sorted(heights)):
        active = [r for r in rows if r[1] <= a and b <= r[2]]
        lower = min(p for h, p in bands if h <= a)
        cuts = {lower, top} | {v for r in active for v in (r[3], r[5]) if lower < v < top}
        for c, d in pairwise(sorted(cuts)):
            # Cover y' = min(y,c/2), so y >= y' and x >= c-y'.
            pos = max(0, c-150)
            ranges = sorted((max(J, P-U), c-max(E, P//2))
                            for _, _, _, P, U, W, E, J, *_ in active if P <= c and d <= W)
            for left, right in ranges:
                if left <= pos:
                    pos = max(pos, right)
            assert 2*pos >= c, (family, a, b, c, d, pos)
            count += 1
    assert (len(heights)-1, count) == ((35, 73), (48, 48), (75, 186))[family]


def coefficients(S, n, L, par, prices, layered, oriented):
    """Nine projection coefficients, plus two untilted differences on layers."""
    E, J, U, W, P = par
    assert 0 < n <= S < 1 and Q(1, 3) < L <= Q(3, 8)
    assert 0 <= J <= E <= U and 0 < E <= E+J <= S and 0 < P <= W
    base, mix = [], []
    t = Q(3, 50)
    co = Q(1)
    lower = max(1-n, belowroot(1-n))
    u, v = 1-lower, 1/lower
    for j in range(N+1):
        if j:
            co *= Q(3-2*j, 2*j)
            u -= abs(co)*n**j
            v -= 2*j*abs(co)*n**(j-1)
        x = co*(S/4)**j/falls(N, j)
        base.append(x/(12 if j else 48))
        mix.append(base[-1])
        if j < N:
            mix.append(x*t*S/(N-j))
    assert u >= 0 and v >= 0
    geom = [val*S**j/falls(N, j)
            for val, degree in [(4-8*L, 3), (-4, 4)] for j in range(degree+1)]
    numbers = base + mix + geom + [P/N, E/N, J/N, U/N, W/N, S/falls(N, 2)]
    sc, A = common_scale(numbers)
    assert all(x*sc == y for x, y in zip(numbers, A, strict=True))
    b, z, g = A[:7], A[7:20], A[20:29]
    p0, e0, j0, u0, w0, x0 = A[29:]
    samples = list(parts(7, N))
    V, H = [], []
    for cells, h, _ in moments():
        c1, c2, c3 = [dot(cells[i][::2], b) for i in (3, 4, 5)]
        V.append([dot(a, z if 3 <= i < 6 else b) for i, a in enumerate(cells)]
                 + [2*c1-c2, 2*c3-c2])
        H.append(dot(h, g))
    assert len(H) == len(samples) == 924
    assert len(prices) == (12 if oriented else 6)
    result = []
    for key, group in enumerate(prices):
        e = key % 6
        if oriented:
            first, second = EDGES[e]
            if key >= 6:
                first, second = second, first
            signs = [int(first in edge)-int(second in edge) for edge in EDGES]+[0]
        M = []
        for m, hi in zip(samples, H):
            row = [hi]
            for edge, lo in ((e, e0), (5-e, j0)):
                if lo > 0:
                    row.extend(m[k]*((m[edge]-int(k == edge))*x0-lo) for k in range(7))
            if U < S:
                row.extend(m[k]*(u0-(m[k]-1)*x0) for k in range(6))
            if W < S:
                for a in range(3):
                    row.extend(m[k]*(w0-(m[a]+m[5-a]-int(k in (a, 5-a)))*x0)
                               for k in range(7))
            for a in range(3):
                if e not in (a, 5-a):
                    row.extend(m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))
                                     -(m[a]+m[5-a]-int(k in (a, 5-a))))*x0
                               for k in range(7))
            # Matching sum >= P and first edge defect >= second edge defect.
            row.extend(m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))*x0-p0) for k in range(7))
            row.extend(m[k]*(m[e]-m[5-e]-int(k == e)+int(k == 5-e))*x0 for k in range(7))
            if oriented:
                value = sum(m[k]*signs[k] for k in range(7))
                row.extend(m[k]*(value-signs[k])*x0 for k in range(7))
            M.append(row)
        assert len(group) == (11 if layered else 9)
        out = [[], [], [], []]
        for idx, p in enumerate(group):
            assert len(p) == len(M[0]) and all(type(x) is int and x >= 0 for x in p)
            k, j = idx//3+1, idx%3+1
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(f[idx]*10**7+sum(h[i]*w for i, w in nz) for f, h in zip(V, M))
            if idx >= 9:
                err = aboveroot(Q(1, 2))*(u/2+v*n/4)
                q = -Q(peak, 2*sc*10**7)-err
            else:
                err = aboveroot(Q(j*(4-j), 4))*(u*aboveroot(Q(1, k)-Q(1, 4))+v*n/4)
                if k == 2:
                    err += aboveroot(Q(j*(4-j), 2))*t*S*(u+abs(co)*n**N)
                q = -Q(peak, sc*10**7)-err
            val = q*(belowroot(2) if q >= 0 else aboveroot(2))
            out[k-1].append(Q((val*10**8)//1, 10**8))
        result.append(out)
    return result


def first_two(z, J, t):
    l, u, a, b, m, H, S, n, N, L = z
    G = 1-2*l
    g0 = 1-2*u
    A = (1-S)/(1-t*t)
    R = upper(1/(1-S))-1-S/2
    E = Q(1, 2)-t/8+(S-t)/4+R*Q(3, 4)/S*(t/2+(S-t)/root(2))
    assert t <= S <= Q(7, 20) and J >= 0 and A > 0

    def lines(T):
        d = G*(1+T/a)-1
        U = (G-2*a*T)/(G+2*a*a)
        U0 = (g0-2*b*T)/(g0+2*b*b)
        return d, U/A, (d-U0)/(t*A)

    left, right = lines(m), lines(H)
    cuts = [m, H]
    for i in range(3):
        for j in range(i):
            v = left[i]-left[j]
            w = right[i]-right[j]
            if v*w < 0:
                cuts.append(m+(H-m)*v/(v-w))
    return max((m+b)*(upper(2)*E*max(0, min(lines(T)))+J)/(T+b)-J for T in cuts)


def joint(z, par, bridge):
    """Lower bounds for aligned pairs and, in the bridge, crossing pairs."""
    l, u, a, b, m, H, S, n, n0, L = z
    E, J, U, W, P = par
    assert 0 < S <= Q(2, 5)
    W = min(S, W)
    low = 16*(Q(3, 8)-u+a*a)
    T = max(P, E+J, low/3)
    assert 0 < T <= W and 0 <= J <= E <= U
    same = []
    for j in range(12):
        i = T+(W-T)*j/12
        k = T+(W-T)*(j+1)/12
        s0 = th.paircap(S, k, L)
        r = max(0, s0-i)
        V = min(k, r)
        d2 = V*V+(r-V)**2
        same.append(root(1+i-s0/2-d2/(16*(1-S))))
    if not bridge:
        return min(same)/upper(2), None
    V = max(-W, -S/2, low/2-2*W)
    d = min(U, W-2*J)
    lam = (W**2+d**2)/4
    pen = 1/(root(1-S)+root(1+V))**2
    delta = max(0, 2*E-W)
    assert pen <= 1/(1+S)
    other = root(max(1+V-lam*pen, 1+low/2-2*W+(1/(1+S)-pen)*delta**2/4))
    return min(same)/upper(2), other/upper(2)


def row_data(row, w, oriented, bridge):
    i, a, b, P, U, W, E, J, lo, hi, vec, prices = row
    box = [lo*10000, hi*10000, a, b, 0, 61000000]
    eps = (150 if a >= 6000000 else 145 if a >= 5500000 else
           140 if a >= 5000000 else 130 if a >= 4500000 else 117)
    initial = th.parameters(box)
    assert initial is not None
    box[4] = (initial[4]+Q(eps, 1000)*initial[2])*10**8//1
    E = max(E, P//2)
    J = max(J, P-U)
    par = tuple(Q(x, 1000) for x in (E, J, U, W, P))
    z = th.reduced(box, par[3])
    l, u, a, b, m, H, S, n, N, L = z
    z = (*z[:7], min(n, S-par[1]), *z[8:])
    layered = W <= 190
    eta = None
    if bridge:
        assert layered and len(prices) == 6 and all(len(x) == 12 for x in prices)
        eta = strip.eta_bound(S, z[7], L, par[:4], [x[11:] for x in prices], par[4])
        prices = [x[:11] for x in prices]
    co = coefficients(S, z[7], L, par, prices, layered, oriented)
    f, extra = th.build(box, w)
    fifth = th.concentration(f, z)
    F = []
    for key, C in enumerate(co):
        idx = key % 6
        direct = [(*r, *f[1][3:]) for r in C[:3]]
        swapped = tuple(sorted(5-k if k >= 2 else k for k in EDGES[idx]))
        alt = EDGES.index(swapped)
        if oriented:
            # Carry the distinguished physical endpoint through the swap.
            high = EDGES[idx][key//6]
            high = 5-high if high >= 2 else high
            alt += 6*EDGES[alt].index(high)
        m1, m2, _ = co[alt][0]
        direct.append((m1, m2, m2-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *direct, fifth])
    if S <= Q(7, 20):
        t = par[0]
        cs = [r[:3] for r in f[1:4]]
        c2 = th.coef2(z, cs, t)
        c3 = th.limited(z, cs, par[2])
        if layered and par[3] <= S:
            c3 = min(c3, th.balance(z, cs, par[3]))
        for j, G in enumerate(F):
            v, c, d, t0, q = G[-1]
            v2 = first_two(z, cs[0][1], t) if j % 6 == 0 else c2
            G[-1] = (v, max(c, -v2), max(d, -c3), t0, q)
    for C in F:
        assert len(C) == 10
        anchors = [C[k] for k in (1, 2, 3, 5, 6, 7, 8)]
        assert all(r[3] == a+b for r in anchors)
        C.extend((*(v/2 for v in r[:4]), Q(-1, 2)) for r in anchors)
    Y = {}
    if layered:
        same, other = joint(z, par, bridge)
        for j in range(len(F)):
            idx = j % 6
            if idx in (0, 5):
                # Both orientations share the same offset.
                c = same+(F[idx][6][1]-F[5-idx][6][1])/2
            elif bridge:
                c = other
            else:
                continue
            Y[j] = (c/2+co[j][3][0], c, c/2+co[j][3][1])
    return F, extra, z, Y, eta


def compatible(i, j, perm, oriented):
    if {perm[x] for x in EDGES[i % 6]} != set(EDGES[j % 6]):
        return False
    return not oriented or perm[EDGES[i % 6][i//6]] == EDGES[j % 6][j//6]


def shapes(e, theta, d, outer):
    if len(theta) == 6:
        return marked.shapes(e, theta, d, outer)
    assert len(theta) == len(d) == 12
    # Each set of six positions uses the same rank-pairing rule.
    bags = marked.shapes(e, theta[:6], d[:6], outer)
    reverse = marked.shapes(e, theta[6:], d[6:], outer)
    for (i, k), block in reverse.items():
        bags[i+6, k] = block
    return bags


@lru_cache(maxsize=4000)
def scaled(f):
    return tuple(int(q*10**9) for q in f)


def refine(V, v, rows, oriented, bridge):
    if oriented:
        # Truncation only orders the candidates. Use the exact support.
        x, y, z, t = (int(q*GRID) for q in v)

        def rank(f):
            a, b, c, d, e = scaled(f)
            return a*x+b*y+c*z+d*t+e*GRID

        for f in sorted(rows, key=rank, reverse=True):
            if V.refine(v, [f]):
                return True
        return False
    if bridge:
        a, b, c, t = v
        q = (3*a*a+4*b*b+3*c*c)/4+a*b+b*c+a*c/2+t*t
        return V.refine(v, (r for r in rows if q+r[0]*a+r[1]*b+r[2]*c+r[3]*t+r[4] > 0))
    return V.refine(v, rows)


def planes(C, x, z, sign):
    if len(C) == 17:
        yield from flanks.supports(C, x, z, sign)
        return
    # On a positive level, one or four ordinary rows are inserted
    # immediately before the seven averaged anchors.
    assert sign == 1 and len(C) in (18, 21)
    l, u, a, b = z[:4]
    h = a if x[-1] >= 0 else b
    for j, r in enumerate(C):
        if j in (0, 4, 9):
            yield r
        elif j < len(C)-7:
            yield (*r[:3], 2*h, l-1-(b-a)**2)
        else:
            yield (*r[:3], h, Q(-1, 2)-(b-a)**2/4)


def compare(A, B, C, D, perm, z, sign, oriented, bridge):
    pi = (I*5)(*perm, 4)
    idx = (I*2)()
    for _ in range(300):
        val = th.pair(A.n, A.V, B.n, B.V, pi, idx)
        assert val >= 0
        if val < DENOM:
            return val
        x, y = A.get(idx[0]), B.get(idx[1])
        left = refine(A, x, planes(C, x, z, sign), oriented, bridge)
        right = refine(B, y, planes(D, y, z, sign), oriented, bridge)
        if not (left or right):
            raise ValueError(('strict diameter test failed', perm, val, x, y))
    raise ValueError('supporting plane iteration limit')


def oriented_test(F, e, z, sign, theta, d, outer):
    bags = shapes(e, theta, d, outer)
    assert len(bags) == (12, 20)[outer]
    peak = count = 0
    for (i, k), (j, w) in combinations_with_replacement(bags, 2):
        A, B = bags[i, k], bags[j, w]
        for perm in permutations(range(4)):
            if outer and perm[k] != w:
                continue
            if not compatible(i, j, perm, True):
                continue
            count += 1
            peak = max(peak, compare(A, B, F[i], F[j], perm, z, sign, True, False))
    assert count == (156, 115)[outer] and 0 < peak < DENOM
    return peak


def central(F, e, z, theta, d, Y, eta):
    oriented = len(F) == 12
    bridge = eta is not None
    blocks = shapes(e, theta, d, 0)
    assert len(blocks) == len(F)

    def piece(i, j):
        if j == 0:
            return blocks[i, 0], F[i]
        if (i, j) not in blocks:
            a, b, c, w = theta[i]
            blocks[i, j] = Block([*e, (a, b, c, -1, w)])
            if bridge:
                # Copy once. Further refinements of each level are private.
                blocks[i, j].R = blocks[i, 0].R.copy()
                blocks[i, j].refresh()
        step = Q(3, 500)
        if bridge:
            step = Q(15, 10000) if i in (0, 5) else Q(105, 100000)
        h = step*(j-5)
        u, v, w = Y[i]
        row = (u+h/2, v+h, w+h/2, *F[i][1][3:])
        cuts = [row]
        if bridge:
            for a in (2, 4, 6):
                tau = Q(a, 100)
                t = row[1]-tau*tau/4
                cuts.append((row[0]-Q(22, 10000), t, t/2+eta[i]+Q(113, 200)*tau, *row[3:]))
        return blocks[i, j], F[i][:10]+cuts+F[i][10:]

    peak = count = 0
    for i in range(len(F)):
        for j in range(i, len(F)):
            for perm in permutations(range(4)):
                if not compatible(i, j, perm, oriented):
                    continue
                complementary = min(perm[:2]) >= 2 if bridge else {i % 6, j % 6} == {0, 5}
                levels = 9 if complementary else 0
                for k in range(levels+1):
                    A, C = piece(i, k)
                    B, D = piece(j, levels-k)
                    count += 1
                    peak = max(peak, compare(A, B, C, D, perm, z, 1, oriented, bridge))
    assert count == (210 if bridge else 228 if oriented else 120)
    assert 0 < peak < DENOM
    return peak


def replay(job):
    family, row, w = job
    oriented, bridge = family == 1, family == 2
    F, e, z, Y, eta = row_data(row, w, oriented, bridge)
    vec = row[10]
    size = len(F)
    assert size == (12 if oriented else 6)
    assert len(vec) == 4+16*size
    peak = 0
    for sign in ((1,) if bridge else (1, -1)):
        if bridge:
            # Original vertical coordinate only. No width cut is applied.
            assert vec[:4] == [100000000, 0, 0, 0]
            f, g = F, e
        else:
            f, g = th.part(F, e, vec[:4], sign)
        o = 4 if sign == 1 else 4+8*size
        theta = [rats(vec[i:i+4]) for i in range(o, o+4*size, 4)]
        d = [rats(vec[i:i+4]) for i in range(o+4*size, o+8*size, 4)]
        for outer in (0, 1):
            if sign == 1 and not outer and Y:
                value = central(f, g, z, theta, d, Y, eta)
            elif oriented:
                value = oriented_test(f, g, z, sign, theta, d, outer)
            else:
                value = marked.test(f, g, z, sign, theta, d, outer)
            assert type(value) is int and 0 < value < DENOM
            peak = max(peak, value)
    return peak


def run(lib, workers, sample=False):
    """Check every cover and return the three peak numerators in table order."""
    assert type(workers) is int and workers > 0 and type(sample) is bool
    data = tables()
    assert tuple(map(len, data)) == COUNTS
    source = flanks.dual_source()
    for family, rows in enumerate(data):
        coverage(rows, family)
    if sample:
        # The two tail rows use no layers and nine layers respectively.
        assert data[0][16][5] > 190 >= data[0][18][5]
        data = ([data[0][16], data[0][18]], [data[1][0]], [data[2][0]])
    peaks = []
    with ProcessPoolExecutor(max_workers=workers, initializer=th.load_engine,
                             initargs=(Path(lib).resolve(strict=True),)) as pool:
        for family, rows in enumerate(data):
            start = time.monotonic()
            jobs = [(family, row, source[row[0]][2]) for row in rows]
            peak = count = 0
            for count, value in enumerate(pool.map(replay, jobs), 1):
                assert type(value) is int and 0 < value < DENOM
                peak = max(peak, value)
                if count % 20 == 0:
                    print('PROGRESS', FAMILIES[family], count, 'of', len(rows),
                          'max numerator', peak, flush=True)
            assert count == len(rows)
            if not sample:
                assert peak == EXPECTED[family], (FAMILIES[family], peak, EXPECTED[family])
            print('TIME', FAMILIES[family], format(time.monotonic()-start, '.3f'),
                  'seconds', flush=True)
            print('SAMPLE' if sample else 'PASS', FAMILIES[family], len(rows),
                  'rows max numerator', peak, 'denominator', DENOM, flush=True)
            peaks.append(peak)
    return tuple(peaks)
