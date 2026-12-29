"""Use an edge of each of the two largest matchings.

All three groups use the same record test, including the height transfer,
the mass bound with the smaller edge, and the second peripheral choice.
No height rectangle is exempt from replay.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, pairwise, permutations
from math import ceil
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import directed
import edge_cases
import layers
import threshold as th
from threshold import (Block, DENOM, EDGES, N, UNIT, aboveroot, belowroot,
                       common_scale, dot, falls, mate, moments, parts, rats, root, upper)

assert HERE == th.HERE == directed.HERE == edge_cases.HERE == layers.HERE
assert N == 6 and UNIT == 10**8 and DENOM == 2**56
COUNTS = (1, 2, 131)
EXPECTED = (72057552083013420, 72057554363398320, 72057593680474012)
# Height endpoints in 1e-8 and lower bounds on the maximum sum in 1e-3.
BANDS = ((5050000, 5300000, 135), (5300000, 5500000, 130),
         (5500000, 5800000, 127), (5800000, 6100000, 120),
         (6100000, 7200000, 105), (7200000, 8000000, 110))


def cover(records):
    heights = cells = 0
    for start, stop, floor in BANDS:
        cuts = {start, stop} | {t for r in records for t in r[:2] if start < t < stop}
        for a, b in pairwise(sorted(cuts)):
            heights += 1
            active = [r for r in records if r[0] <= a and b <= r[1]]
            sums = {floor, 160} | {t for r in active for t in r[2:4] if floor < t < 160}
            for c, d in pairwise(sorted(sums)):
                cells += 1
                ranges = ((2*J, 2*(c-E)) for _, _, P, W, E, J in active if P <= c and d <= W)
                edge_cases.spans(ranges, 2*max(0, c-150), c)
    return heights, cells


def prepare(data, source):
    assert tuple(map(len, data)) == COUNTS and len(source) == 34
    records, jobs = [], []
    for rows in data:
        group = []
        for row in rows:
            i, a, b, P, U, W, E, J, lo, hi, vec, prices = row
            assert all(type(t) is int for t in row[:10]) and 0 <= i < len(source)
            assert (lo, hi, U) == (3615, 3618, 150) and 5050000 <= a < b <= 8000000
            assert 0 < P <= W <= 160 and 0 <= J <= E <= U
            E, J = max(E, P//2), max(J, P-U)
            assert 0 <= J <= E <= U and 2*J <= P and 0 < E <= E+J <= W
            assert len(vec) == 388 and all(type(t) is int for t in vec)
            assert vec[:4] == [UNIT, 0, 0, 0] and len(prices) == 24
            for table in prices:
                layers.matrix(table, 12, 84 if J else 77)
            w = source[i][2]
            layers.matrix(w, 9, 29)
            records.append((a, b, P, W, E, J))
            par = tuple(Q(v, 1000) for v in (E, J, U, W, P))
            group.append((a, b, par, vec, prices, w))
        jobs.append(group)
    counts = cover(records)
    assert counts[1] == 75
    print('Two marks coverage (height intervals, cells)', counts, flush=True)
    return jobs


def stretch(S, i, k, J, L):
    """Bound the total when i <= p <= k and both matching edges are at least J."""
    assert 0 <= 2*J <= i <= k < 1 and 0 < S < 1
    if not J:
        return th.paircap(S, k, L)

    def value(x, y, t):
        p = x+y
        a = min(p, t-p)
        b = t-p-a
        den = 1-x*x-(a*a+b*b-2*y*a*b)/(1-y*y)
        assert den > 0 and 0 <= b <= a <= p
        return 1+2/(1+y)+(1-x-(a+b)/(1+y))**2/den

    def excluded(t):
        left = max(i, t/3)
        ps = [left, k]
        if left < t/2 < k:
            ps.append(t/2)
        return all((1-2*L)*max(value(p-J, J, t), value(J, p-J, t)) < 1 for p in ps)

    lo, hi = k, min(S, 3*k)
    if hi <= lo or not excluded(hi):
        return hi
    for _ in range(18):
        mid = (lo+hi)/2
        if excluded(mid):
            hi = mid
        else:
            lo = mid
    return Q(ceil(hi*UNIT), UNIT)


def joint(z, par):
    """Common lower bounds on the average middle projection."""
    _, u, a, _, _, _, S, _, _, L = z
    E, J, U, W, P = par
    W = min(S, W)
    low = 16*(Q(3, 8)-u+a*a)
    T = max(P, E+J, low/3)
    assert 0 < T <= W and 0 < S <= Q(2, 5)
    same = []
    for j in range(12):
        i = T+(W-T)*j/12
        k = T+(W-T)*(j+1)/12
        s0 = stretch(S, i, k, J, L)
        r = max(0, s0-i)
        v = min(k, r)
        d2 = v*v+(r-v)**2
        den = 4*(root(1-3*k/2)+root(1+i-s0/2))**2
        same.append(root(1+i-s0/2-d2/den))
    V = max(-W, -S/2, low/2-2*W)
    d = min(U, W-2*J)
    pen = 1/(root(1-3*W/2)+root(1+V))**2
    delta = max(0, 2*E-W)
    assert pen <= 1/(1+W/2)
    other = root(max(1+V-(W**2+d**2)*pen/4,
                     1+low/2-2*W+(1/(1+W/2)-pen)*delta**2/4))
    return min(same)/upper(2), other/upper(2)


def ranks(i):
    """Ranks on the first edge, then on the opposite, with the second mark first in each."""
    e, u, v = i % 6, i//12, i//6 % 2
    return EDGES[e][u], EDGES[e][1-u], EDGES[5-e][v], EDGES[5-e][1-v]


RANKS = tuple(map(ranks, range(24)))
assert set(RANKS) == set(permutations(range(4)))
SECOND = tuple(EDGES.index(tuple(sorted((x, y)))) for x, _, y, _ in RANKS)
SWAP = tuple(RANKS.index(tuple(5-r if r >= 2 else r for r in order)) for order in RANKS)


def relative(i, j):
    return tuple(RANKS[j][RANKS[i].index(r)] for r in range(4))


def projections(S, n, L, par, prices):
    """Nine coefficients, two differences and the joint anchor coefficient."""
    E, J, U, W, P = par
    assert 0 < n <= S < 1 and Q(1, 3) < L <= Q(3, 8)
    assert 0 <= J <= E <= U and 0 < E <= E+J <= S and 0 < P <= W
    base, mix = [], []
    t = Q(3, 50)
    co = Q(1)
    n0 = min(n, aboveroot(Q(3))*W)
    n = min(n, 3*W/2)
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
                 + [2*c1-c2, 2*c3-c2, 2*c3-2*c2+dot(cells[1], b)])
        H.append(dot(h, g))
    assert len(H) == len(samples) == 924
    assert len(prices) == 24
    result = []
    for key, group in enumerate(prices):
        e = key % 6
        second = SECOND[key]
        signs = [1 if k in (second, 5-second) else 0 if k in (e, 5-e) else -1
                 for k in range(6)]+[0]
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
            # Second matching >= third. Its marked edge is the larger one.
            value = dot(m, signs)
            row.extend(m[k]*(value-signs[k])*x0 for k in range(7))
            row.extend(m[k]*(m[second]-m[5-second]-int(k == second)
                             +int(k == 5-second))*x0 for k in range(7))
            M.append(row)
        assert len(group) == 12
        out = [[], [], [], []]
        for idx, p in enumerate(group):
            assert len(p) == len(M[0]) and all(type(x) is int and x >= 0 for x in p)
            k, j = idx//3+1, idx%3+1
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(f[idx]*10**7+sum(h[i]*w for i, w in nz) for f, h in zip(V, M))
            if idx >= 9:
                err = aboveroot(Q(1, 2))*(u/2+v*n0/4)
                if idx == 11:
                    err = 2*aboveroot(Q(3, 4))*(u*aboveroot(Q(3, 4))+v*n0/4)
                q = -Q(peak, 2*sc*10**7)-err
            else:
                err = aboveroot(Q(j*(4-j), 4))*(u*aboveroot(Q(1, k)-Q(1, 4))+v*n0/4)
                if k == 2:
                    err += aboveroot(Q(j*(4-j), 2))*t*S*(u+abs(co)*n**N)
                q = -Q(peak, sc*10**7)-err
            val = q*(belowroot(2) if q >= 0 else aboveroot(2))
            out[k-1].append(Q((val*10**8)//1, 10**8))
        result.append(out)
    return result



def row_data(a, b, par, prices, w):
    E, J, U, W, P = par
    box = edge_cases.make_box(3615, 3618, a, b, True)
    z = th.reduced(box, W)
    S, n, _, L = z[6:]
    assert S <= 3*U
    S = stretch(th.paircap(S, U, L), P, W, J, L)
    n = min(n, S-J)
    z = (*z[:6], S, n, *z[8:])
    co = projections(S, n, L, par, prices)
    f, extra = th.build(box, w)
    fifth = th.concentration(f, z)
    F = []
    for i, C in enumerate(co):
        direct = [(*r, *f[1][3:]) for r in C[:3]]
        x, y, _ = co[SWAP[i]][0]
        direct.append((x, y, y-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *direct, fifth])
    if S <= Q(7, 20):
        cs = [r[:3] for r in f[1:4]]
        c2 = th.coef2(z, cs, E)
        special = directed.first_two(z, cs[0][1], E)
        c3 = th.limited(z, cs, U)
        if W <= S:
            c3 = min(c3, th.balance(z, cs, W))
        for i, C in enumerate(F):
            x, y, r, t, q = C[-1]
            v2 = special if i % 6 == 0 else c2
            C[-1] = (x, max(y, -v2), max(r, -c3), t, q)
    edge_cases.averages(F, z)
    same, other = joint(z, par)
    Y = []
    for i, C in enumerate(co):
        e = i % 6
        if e in (0, 5):
            c = same+(F[e][6][1]-F[5-e][6][1])/2
        else:
            c = max(other, Q(670, 1000)) if SECOND[i] in (0, 5) else other
        d1, d3, eta = C[3]
        Y.append((d1+c/2, c, d3+c/2, eta))
    return F, extra, z, Y


def central(F, extra, z, theta, Y):
    blocks = {}

    def new(i):
        a, b, c, w = theta[i]
        return Block([*extra, (a, b, c, -1, w)])

    for i in range(24):
        blocks[i, 0] = new(i)

    def piece(i, j):
        if j == 0:
            return blocks[i, 0], F[i]
        if (i, j) not in blocks:
            block = new(i)
            block.R = blocks[i, 0].R.copy()
            block.refresh()
            blocks[i, j] = block
        h = (Q(15, 10000) if i % 6 in (0, 5) else Q(105, 100000))*(j-5)
        x, t, w, eta = Y[i]
        row = (x+h/2, t+h, w+h/2, *F[i][1][3:])
        cuts = [row]
        for v in (2, 4, 6):
            tau = Q(v, 100)
            s = row[1]-tau*tau/4
            cuts.append((row[0]-Q(22, 10000), s, s/2+eta+Q(113, 200)*tau, *row[3:]))
        return blocks[i, j], F[i][:10]+cuts+F[i][10:]

    peak = count = 0
    for i, j in combinations_with_replacement(range(24), 2):
        perm = relative(i, j)
        steps = 9 if min(perm[:2]) >= 2 else 0
        for k in range(steps+1):
            A, C = piece(i, k)
            B, D = piece(j, steps-k)
            peak = max(peak, directed.compare(A, B, C, D, perm, z, 1, True, True))
            count += 1
    assert count == 732 and 0 < peak < DENOM
    return peak


def peripheral(F, extra, z, theta, bias):
    blocks = {}
    for i, (a, b, c, w) in enumerate(theta):
        side = [*extra, (-a, -b, -c, 1, -w)]
        j = mate(i % 6)
        if not j:
            blocks[i, 0] = Block(side)
            continue
        dt, d2, d3, d0 = bias[i]
        primary = (1, int(j == 2)+d2, -d3, dt, d0)
        rest = side+[tuple(-x for x in primary)]
        if i % 6 in (0, 5):
            assert j == 2 and mate(SECOND[i]) in (0, 1)
            if mate(SECOND[i]) == 1:
                at, a2, a3, a0 = bias[i+24]
                alt = (1, a2, -a3, at, a0)
                blocks[i, 1] = Block(rest+[alt])
                rest.append(tuple(-x for x in alt))
        blocks[i, 0] = Block(rest)
        blocks[i, j] = Block(side+[primary])
    assert len(blocks) == 44
    peak = count = 0
    for (i, k), (j, m) in combinations_with_replacement(blocks, 2):
        perm = relative(i, j)
        if perm[k] == m:
            A, B = blocks[i, k], blocks[j, m]
            peak = max(peak, directed.compare(A, B, F[i], F[j], perm, z, 1, True, False))
            count += 1
    assert count == 264 and 0 < peak < DENOM
    return peak


def replay(job):
    a, b, par, vec, prices, w = job
    F, extra, z, Y = row_data(a, b, par, prices, w)
    theta = [rats(vec[i:i+4]) for i in range(4, 100, 4)]
    bias = [rats(vec[i:i+4]) for i in range(100, 292, 4)]
    return max(central(F, extra, z, theta, Y), peripheral(F, extra, z, theta, bias))
