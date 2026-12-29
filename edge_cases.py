"""Cases determined by the largest single deficit, for corridor.py.

The fourth group changes the mark to an edge in a maximum matching.
The others mark an edge of largest deficit. In the last three groups it
has a distinguished end and need not belong to a maximum matching.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, pairwise
from math import ceil
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import directed
import flanks
import marked
import poles
import threshold as th
from threshold import (EDGES, N, UNIT, DENOM, aboveroot, belowroot, common_scale,
                       dot, falls, frozen, moments, parts, rats, root)

assert N == 6 and UNIT == 10**8 and DENOM == 2**56 and len(EDGES) == 6
assert HERE == th.HERE == flanks.HERE == marked.HERE == poles.HERE == directed.HERE
COUNTS = (36, 28, 43, 20, 19, 6, 12)
EXPECTED = (72057552784116944, 72057590220025104, 72057478635021024,
            72057586711473632, 72057584058449520, 72057563849017008,
            72057587514915520)
EPS = (132, 145, 155, 185, 185, 180, 196, 202, 207, 210,
       203, 205, 207, 207, 198, 197, 193, 190, 181, 176)


def transfer():
    """Check the sharpened height transfer on [.030, .080]."""
    def up(x):
        return Q(ceil(10**10*x), 10**10)

    def down(x):
        return Q(10**10*x//1, 10**10)

    lo, hi = Q('.361'), Q('.3625')
    g0, G = 1-2*hi, 1-2*lo
    assert len(EPS) == 20 and len(poles.BOUNDS) == 25
    ratios = []
    for j, t in enumerate(EPS):
        a, b, eps = Q(12+j, 400), Q(13+j, 400), Q(t, 1000)
        cap = G/2+b*b/(g0+2*b*b)
        low = g0/(g0/2+b*b/(g0+2*b*b))-1
        high = G/(G/2+a*a/(G+2*a*a))-1
        assert 0 < low <= high < 1
        gap = Q(3, 8)-lo+b*b
        S = 16*gap/(1-8*gap)
        assert 0 < S < Q(1, 2) and lo-b*b > Q(1, 3)
        E = 2*G*eps*(1+cap*eps)
        B = E+S*S
        for _ in range(6):
            B = up(E+B*B/(1-S*S))
        assert 2*B < low*low
        Y, Z = up(B/(low+root(low*low-2*B))), Q(1)
        for _ in range(10):
            Z = max(Z, down(((1+low)*(1-S)-Y/Z)/(1-S*S/3)))
            den = 2*low-(1+2/(Z*Z*(1-S)))*Y
            assert den > 0
            Y = min(Y, up(E/(den+2*g0*eps)))
        L, H = 1-high, 1-low+Y
        assert 4*Q('.10')**2 <= L <= H <= 4*Q('.35')**2
        feasible = [q for i, q in enumerate(poles.BOUNDS, 10)
                    if 4*Q(i, 100)**2 <= H and 4*Q(i+1, 100)**2 >= L]
        assert feasible
        cost = Y/Z/Q(min(feasible), 10000)
        assert 0 < cost <= 1
        ratios.append(ceil(10**8*cost))
    return max(ratios)


def path_test():
    """Exclude a three-edge path using its endpoint values in M."""
    def path(x, P):
        y = P-x
        A, B = 1-x*x, 1-y*y
        assert A*B > x*x
        return 2+(B*(1-x)**2+A*(1-y)**2-2*x*(1-x)*(1-y))/(A*B-x*x)

    for p, c, h in ((195, 150, 80), (180, 150, 77), (180, 163, 80), (187, 150, 80)):
        L = Q('.3615')-Q(h, 1000)**2
        assert max(path(Q(m, 1000), Q(p, 1000)) for m in (c, 175))*(1-2*L) < 1


def make_box(l, u, a, b, improved):
    """Increase the lower bound for the deleted point only for M <= .20."""
    box = [l*10000, u*10000, a, b, 0, 61000000]
    if improved:
        assert 3610 <= l <= u <= 3625 and 3000000 <= a < b <= 8000000
        eps = min(EPS[(a-3000000)//250000:1+(b-3000001)//250000])
        z = th.parameters(box)
        G = 1-2*z[0]
        assert G/2+z[3]**2/G < Q(1, 5)
        box[4] = (z[4]+Q(eps, 1000)*z[2])*UNIT//1
    return box


def spans(ranges, left, right):
    """Union of closed intervals."""
    pos = left
    for a, b in sorted(ranges):
        if a <= pos:
            pos = max(pos, b)
    assert pos >= right, (left, pos, right)


def cover(group, records):
    if group == 0:
        spans(((r[1], r[2]) for r in records), 4470000, 8000000)
        return
    lo = (None, 3160000, 3872000, 3872000, 4240000, 5220000, 5220000)[group]
    hi = 5600000 if group >= 5 else 8000000
    cuts = {lo, hi} | {v for r in records for v in r[1:3]}
    cuts.update(v for v in (4470000, 5400000, 7700000) if lo < v < hi)
    for a, b in pairwise(sorted(cuts)):
        active = [r for r in records if r[1] <= a and b <= r[2]]
        if group == 2:
            assert any(r[3] <= 175 and r[4] == 0 for r in active)
            assert any(r[3] == 150 and r[4] <= 20 for r in active)
        elif group == 3:
            caps = [(175, 195, 160, 5)]
            if a >= 7700000:
                caps.append((163, 187, 90, 20))
            for m, w, x, y in caps:
                assert any(P <= 180 and U >= m and W >= w and E <= x and J <= y
                           for _, _, _, P, U, W, E, J, *_ in active)
        else:
            low, high = {1: (200, 270 if a >= 4470000 else 400),
                         4: (150, 175), 5: (137, 150),
                         6: (135 if a < 5400000 else 130, 137)}[group]
            spans(((r[3], r[5]) for r in active), low, high)


def prepare(data, source):
    assert tuple(map(len, data)) == COUNTS
    assert len(source) == 34
    path_test()
    assert Q('.3615')-Q('.03872')**2 > Q('.360')
    assert Q('.3618')-Q('.0424')**2 > Q('.360')
    jobs = []
    for group, rows in enumerate(data):
        batch = []
        for r in rows:
            if group == 0:
                i, a, b, vec = r
                assert 4470000 <= a < b <= 8000000
                values = [i, a, b, 270, 0, 400, 400, 3610, 3620]
                prices = None
            elif group == 3:
                i, a, b, P, U, W, E, J, l, u, vec, prices = r
                assert 3872000 <= a < b <= 8000000 and (l, u) == (3615, 3620)
                assert 0 < P <= W <= 195 and 0 <= J <= E <= U <= 175
                values = r[:10]
            else:
                i, a, b, E, J, U, W, l, u, vec, prices = r
                values = r[:9]
                if group == 1:
                    assert (l, u) == (3615, 3620) and 3160000 <= a < b <= 8000000
                    assert 200 <= E <= U <= 400 and J == 0 and W == 400
                    if prices is None:
                        assert (E, U) == (200, 400)
                elif group == 2:
                    assert (l, u) == (3615, 3620) and 3872000 <= a < b <= 8000000
                    assert 150 <= E <= U == 200 and 0 <= J <= E and W == 400
                else:
                    assert (l, u) == (3618, 3620) and J == 0
                    if group == 4:
                        assert 4240000 <= a < b <= 8000000 and W == 180
                        assert 150 <= E <= U <= 175
                    else:
                        assert 5220000 <= a < b <= 5600000 and W == 150
                        assert 130 <= E <= U <= 150
            assert all(type(v) is int for v in values) and 0 <= i < len(source)
            assert len(vec) == (196 if group >= 3 else 100) and all(type(v) is int for v in vec)
            if group >= 2:
                assert prices is not None
            if prices is not None:
                assert len(prices) == (12 if group >= 3 else 6)
                assert all(len(pos) == 9 for pos in prices)
            batch.append((group, values, vec, prices, source[i][2], source[i][3] if prices is None else None))
        cover(group, rows)
        jobs.append(batch)
    return tuple(jobs)


def projections(S, n, L, par, prices, paired=False):
    """Return nine directed coefficients, or one extra complementary mean.

    A directed largest edge uses 28 determinant terms and five dominance
    comparisons. For the complementary mean the mark is in a maximum
    matching and the determinant has no additional weight.
    """
    assert 0 < n <= S < 1 and Q(1, 3) < L < Q(3, 8)
    if paired:
        E, J, U, W, P = par
        assert len(prices) == 6 and 0 < P <= W
    else:
        E, J, U, W = par
        P = Q(0)
        assert len(prices) == 12 and J == 0
    assert 0 <= J <= E <= U and 0 < E <= E+J <= S and W > 0
    base, mix = [], []
    rate = Q(3, 50)
    v = Q(1)
    lower = max(1-n, belowroot(1-n))
    rem, inv = 1-lower, 1/lower
    for j in range(N+1):
        if j:
            v *= Q(3-2*j, 2*j)
            rem -= abs(v)*n**j
            inv -= 2*j*abs(v)*n**(j-1)
        x = v*(S/4)**j/falls(N, j)
        base.append(x/(12 if j else 48))
        mix.append(base[-1])
        if j < N:
            mix.append(x*rate*S/(N-j))
    assert rem >= 0 and inv >= 0
    degree = 0 if paired else 2
    det = [val*S**j/falls(N, j+degree)
           for val, top in ((4-8*L, 3), (-4, 4)) for j in range(top+1)]
    nums = base+mix+det+[E/N, J/N, U/N, W/N, S/falls(N, 2), P/N]
    sc, terms = common_scale(nums)
    assert all(x*sc == y for x, y in zip(nums, terms, strict=True))
    B, Z, G = terms[:7], terms[7:20], terms[20:29]
    e0, j0, u0, w0, x0, p0 = terms[29:]
    samples = list(parts(7, N))
    assert len(samples) == len(moments()) == 924
    det_by_type = {m: dot(h, G) for m, (_, h, _) in zip(samples, moments())}
    raw, H = [], []
    if paired:
        center = {m: dot(cells[4][::2], B) for m, (cells, _, _) in zip(samples, moments())}
        for m in samples:
            other = tuple(m[k] for k in (5, 1, 3, 2, 4, 0, 6))
            raw.append([center[m]+center[other]])
            H.append([det_by_type[m]])
    else:
        for m, (cells, _, _) in zip(samples, moments()):
            raw.append([dot(row, Z if 3 <= i < 6 else B) for i, row in enumerate(cells)])
            v2 = []
            for i, j in combinations_with_replacement(range(7), 2):
                weight = m[i]*(m[j]-int(i == j))
                if weight:
                    rest = list(m)
                    rest[i] -= 1
                    rest[j] -= 1
                    # A dummy draw does not change a determinant monomial.
                    rest[6] += 2
                    weight *= det_by_type[tuple(rest)]
                v2.append(weight)
            assert len(v2) == 28
            H.append(v2)

    result = []
    for key, group in enumerate(prices):
        e = key % 6
        a, b = EDGES[e]
        if key >= 6:
            a, b = b, a
        signs = [int(a in r)-int(b in r) for r in EDGES]+[0]
        table = []
        for m, h in zip(samples, H):
            row = h.copy()
            for edge, bound in ((e, e0), (5-e, j0)):
                if bound:
                    row.extend(m[k]*((m[edge]-int(k == edge))*x0-bound) for k in range(7))
            if U < S:
                row.extend(m[k]*(u0-(m[k]-1)*x0) for k in range(6))
            if W < S:
                for j in range(3):
                    row.extend(m[k]*(w0-(m[j]+m[5-j]-int(k in (j, 5-j)))*x0)
                               for k in range(7))
            if paired:
                for j in range(3):
                    if e not in (j, 5-j):
                        row.extend(m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))
                                         -(m[j]+m[5-j]-int(k in (j, 5-j))))*x0
                                   for k in range(7))
                row.extend(m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))*x0-p0) for k in range(7))
                row.extend(m[k]*(m[e]-m[5-e]-int(k == e)+int(k == 5-e))*x0 for k in range(7))
            else:
                for j in range(6):
                    if j != e:
                        row.extend(m[k]*(m[e]-m[j]-int(k == e)+int(k == j))*x0 for k in range(7))
                value = dot(m, signs)
                row.extend(m[k]*(value-signs[k])*x0 for k in range(7))
            table.append(row)

        assert len(group) == (1 if paired else 9)
        out = []
        for idx, p in enumerate(group):
            assert len(p) == len(table[0]) and all(type(t) is int and t >= 0 for t in p)
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(x[idx]*10**7+sum(y[i]*w for i, w in nz)
                       for x, y in zip(raw, table, strict=True))
            if paired:
                q = -Q(peak, 2*sc*10**7)-rem/2
            else:
                k, j = idx//3+1, idx%3+1
                err = aboveroot(Q(j*(4-j), 4))*(rem*aboveroot(Q(1, k)-Q(1, 4))+inv*n/4)
                if k == 2:
                    err += aboveroot(Q(j*(4-j), 2))*rate*S*(rem+abs(v)*n**N)
                q = -Q(peak, sc*10**7)-err
            y = q*(belowroot(2) if q >= 0 else aboveroot(2))
            out.append(Q(y*UNIT//1, UNIT))
        result.append(out[0] if paired else [out[i:i+3] for i in (0, 3, 6)])
    return result


def anchors(box, w, z, co, par, matching, allow_balance=True):
    """Add swapped rows and improve the interpolated fifth ball."""
    l, u, a, b, m, H, S, n, limit, L = z
    E, J, U, W = par[:4]
    assert 0 < n <= S < Q(2, 5) and L > Q(1, 3) and len(co) in (6, 12)
    f, extra = th.build(box, w)
    fifth = th.concentration(f, z)
    F = []
    for key, C in enumerate(co):
        e = key % 6
        direct = [(*row, *f[1][3:]) for row in C[:3]]
        swapped = tuple(sorted(5-k if k >= 2 else k for k in EDGES[e]))
        alt = EDGES.index(swapped)
        if len(co) == 12:
            high = EDGES[e][key//6]
            high = 5-high if high >= 2 else high
            alt += 6*EDGES[alt].index(high)
        m1, m2, _ = co[alt][0]
        direct.append((m1, m2, m2-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *direct, fifth])
    if S <= Q(7, 20) and (matching or (1+limit)*(S-E) < 1):
        cs = [r[:3] for r in f[1:4]]
        c2 = th.coef2(z, cs, E)
        special = directed.first_two(z, cs[0][1], E)
        if matching:
            c3 = th.limited(z, cs, U)
            if allow_balance and W <= S:
                c3 = min(c3, th.balance(z, cs, W))
        else:
            inside = th.coef3(z, cs, E, min(S, U))
            outside = th.limited(z, cs, S-E)
        for j, G in enumerate(F):
            v, c, d, t0, q = G[-1]
            v2 = special if j % 6 == 0 else c2
            if not matching:
                c3 = inside if 3 in EDGES[j % 6] else outside
            G[-1] = (v, max(c, -v2), max(d, -c3), t0, q)
    return F, extra


def averages(F, z):
    for C in F:
        assert len(C) == 10
        rows = [C[i] for i in (1, 2, 3, 5, 6, 7, 8)]
        assert all(r[3] == z[2]+z[3] for r in rows)
        C.extend((*(v/2 for v in r[:4]), Q(-1, 2)) for r in rows)


def replay(job):
    group, data, vec, prices, w, old = job
    if group == 3:
        i, a, b, P, U, W, E, J, l, u = data
        E = max(E, P//2)
        J = max(J, P-U)
    else:
        i, a, b, E, J, U, W, l, u = data
    box = make_box(l, u, a, b, group >= 2)
    z = th.parameters(box)
    assert z is not None and z[6] < Q(2, 5)
    if prices is None:
        # A deficit >= .20 and total < .40 force a maximum matching.
        assert E in (200, 270) and Q(E, 1000) <= z[6]
        small = z[6] <= Q('.35')
        cap = Q('.35') if small else Q('.40')
        par = (Q(E, 1000), 0, cap, cap)
        assert th.reduced(box, cap) == z
        F, extra = th.constraints(box, par, w, old, 'matching' if small else 'concentration')
        if small:
            v, c, d, t, q = F[0][-1]
            improve = directed.first_two(z, F[0][1][1], par[0])
            F[0][-1] = (v, max(c, -improve), d, t, q)
    else:
        par = tuple(Q(x, 1000) for x in (E, J, U, W))
        # Group 1 uses a matching cap. Other groups exploit a single-edge
        # cap, valid here because the previous bound does not exceed 3U.
        if group >= 2:
            assert z[6] <= 3*par[2]
        z = th.reduced(box, par[3] if group == 1 else par[2])
        S, n, _, L = z[6:]
        z = (*z[:7], min(n, S-par[1]), *z[8:])
        if group < 3:
            co = th.marked(S, z[7], L, par, frozen(prices), matching=False)
        elif group == 3:
            par = (*par, Q(P, 1000))
            co = directed.coefficients(S, z[7], L, par, prices, False, True)
        else:
            co = projections(S, z[7], L, par, prices)
        F, extra = anchors(box, w, z, co, par, matching=(group == 3))
    if group < 3:
        return marked.verify(F, extra, z, vec)
    assert len(F) == 12
    averages(F, z)
    peak = 0
    for sign, o in ((1, 4), (-1, 100)):
        f, g = th.part(F, extra, vec[:4], sign)
        theta = [rats(vec[i:i+4]) for i in range(o, o+48, 4)]
        bias = [rats(vec[i:i+4]) for i in range(o+48, o+96, 4)]
        for outer in (0, 1):
            peak = max(peak, directed.oriented_test(f, g, z, sign, theta, bias, outer))
    assert 0 < peak < DENOM
    return peak
