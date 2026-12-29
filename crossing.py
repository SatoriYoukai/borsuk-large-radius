"""Mixed lower bounds for anchor coefficients and complementary layer offsets."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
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
import pairs
import span
import threshold as th
import two_marks as tm
from threshold import (Block, DENOM, EDGES, I, N, UNIT, aboveroot, belowroot,
                       common_scale, dot, falls, mate, moments, parts, rats, root, upper)
from two_marks import SECOND, relative

assert HERE == directed.HERE == edge_cases.HERE == layers.HERE == pairs.HERE
assert HERE == span.HERE == th.HERE == tm.HERE
assert N == 6 and UNIT == 10**8 and DENOM == 2**56
COUNTS = (115,)
EXPECTED = (72057593611834896,)
SAMPLES = ((80,),)
BANDS = ((4700000, 4750000, 137), (4750000, 4800000, 135),
         (4800000, 4900000, 130), (4900000, 5050000, 125))


def _record(row, source):
    i, a, b, P, U, W, E, J, lo, hi, vec, prices = row
    assert all(type(t) is int for t in row[:10])
    assert len(source) == 34 and 0 <= i < len(source)
    assert (lo, hi, U) == (3610, 3613, 150) and 4700000 <= a < b <= 8000000
    assert 102 <= P <= W <= 180 and 0 <= J <= E <= U
    E, J = max(E, P//2), max(J, P-U)
    assert 0 <= J <= E <= U and 2*J <= P and 0 < E <= E+J <= W
    assert len(vec) == 388 and all(type(t) is int for t in vec)
    assert vec[:4] == [UNIT, 0, 0, 0] and len(prices) == 24
    for table in prices:
        layers.matrix(table, 17, 111 if J else 104)
    w = source[i][2]
    layers.matrix(w, 9, 29)
    par = tuple(Q(t, 1000) for t in (E, J, U, W, P))
    return span.make_box(lo, hi, a, b), par, vec, prices, w


def prepare_interior(row, source):
    """The same constraints and cuts apply to the adjacent height bands."""
    assert 5050000 <= row[1] < row[2] <= 8000000
    return _record(row, source)


def cover(records, bands):
    count = 0
    left = bands[0][0]
    for start, stop, floor in bands:
        assert left == start < stop and 102 <= floor <= 180
        local = [(max(a, start), min(b, stop), P, W, E, J)
                 for a, b, P, W, E, J in records if max(a, start) < min(b, stop)]
        count += pairs._grid(local, start, stop, floor, 150)
        left = stop
    return count


def prepare(data, source):
    assert tuple(map(len, data)) == COUNTS
    records, jobs = [], []
    for row in data[0]:
        _, a, b, P, U, W, E, J = row[:8]
        assert 4700000 <= a < b <= 5050000 and P >= 125
        jobs.append(_record(row, source))
        records.append((a, b, P, W, max(E, P//2), max(J, P-U)))
    count = cover(records, BANDS)
    assert count == 37
    print('Crossing coverage (cells)', count, flush=True)
    return [jobs]


# Positive combinations of the three gaps in the two marked anchor rows.
D0 = ((1, 0, 16), (0, 1, 5), (5, 2, 0))
D1 = ((5, 2, 0), (0, 2, 7))


def marked(S, n, L, par, prices):
    """Extend the twelve objectives of pairs.marked by five positive combinations."""
    E, J, U, W, P = par
    assert 0 < n <= S < 1 and Q(1, 3) < L <= Q(3, 8)
    assert 0 <= J <= E <= U and 0 < E <= E+J <= S and 0 < P <= W
    base, mix = [], []
    t = Q(3, 50)
    co = Q(1)
    n0 = min(n, aboveroot(Q(3))*W, aboveroot(S*min(W, U)))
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
    geom = [val*S**j/falls(N, j+2)
            for val, degree in [(4-8*L, 3), (-4, 4)] for j in range(degree+1)]
    numbers = base + mix + geom + [P/N, E/N, J/N, U/N, W/N, S/falls(N, 2)]
    sc, A = common_scale(numbers)
    assert all(x*sc == y for x, y in zip(numbers, A, strict=True))
    b, z, g = A[:7], A[7:20], A[20:29]
    p0, e0, j0, u0, w0, x0 = A[29:]
    samples = list(parts(7, N))
    V, H = [], []
    for (cells, _, _), factors in zip(moments(), pairs._conditional(), strict=True):
        c1, c2, c3 = [dot(cells[i][::2], b) for i in (3, 4, 5)]
        V.append([dot(a, z if 3 <= i < 6 else b) for i, a in enumerate(cells)]
                 + [2*c1-c2, 2*c3-c2, 2*c3-2*c2+dot(cells[1], b)])
        row = V[-1]
        row.extend(dot(row[:3], w) for w in D0)
        row.extend(dot(row[3:6], w) for w in D1)
        H.append([dot(h, g) for h in factors])
    assert len(H) == len(samples) == 924
    assert len(prices) == 24
    result = []
    for key, group in enumerate(prices):
        e = key % 6
        second = tm.SECOND[key]
        signs = [1 if k in (second, 5-second) else 0 if k in (e, 5-e) else -1
                 for k in range(6)]+[0]
        M = []
        for m, hi in zip(samples, H, strict=True):
            row = hi.copy()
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
        assert len(group) == 17
        out = [[], [], [], [], []]
        for idx, p in enumerate(group):
            assert len(p) == len(M[0]) and all(type(x) is int and x >= 0 for x in p)
            # The middle gap has the largest remainder bound.
            if idx < 12:
                k, j = idx//3+1, idx%3+1
            else:
                k, j = (1, 2) if idx < 15 else (2, 2)
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(f[idx]*10**7+sum(h[i]*w for i, w in nz) for f, h in zip(V, M, strict=True))
            if 9 <= idx < 12:
                err = aboveroot(Q(1, 2))*(u/2+v*n0/4)
                if idx == 11:
                    err = 2*aboveroot(Q(3, 4))*(u*aboveroot(Q(3, 4))+v*n0/4)
                q = -Q(peak, 2*sc*10**7)-err
            else:
                err = aboveroot(Q(j*(4-j), 4))*(u*aboveroot(Q(1, k)-Q(1, 4))+v*n0/4)
                if k == 2:
                    err += aboveroot(Q(j*(4-j), 2))*t*S*(u+abs(co)*n**N)
                if idx >= 12:
                    err *= sum((D0+D1)[idx-12])
                q = -Q(peak, sc*10**7)-err
            val = q*(belowroot(2) if q >= 0 else aboveroot(2))
            out[k-1 if idx < 12 else 4].append(Q((val*10**8)//1, 10**8))
        result.append(out)
    return result


def _cross(u, v):
    return tuple(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))


@lru_cache(2)
def _systems(D):
    """Columns of the inverse for each independent triple of active rows."""
    normals = ((1, 0, 0), (0, 1, 0), (0, 0, 1))+D
    systems = []
    for indices in combinations(range(len(normals)), 3):
        x, y, z = (normals[i] for i in indices)
        cols = _cross(y, z), _cross(z, x), _cross(x, y)
        det = dot(x, cols[0])
        if det:
            inv = tuple(tuple(Q(t, det) for t in col) for col in cols)
            systems.append((indices, inv))
    return normals, systems


def _vertices(base, D, targets):
    normals, systems = _systems(D)
    rhs = (0, 0, 0)+tuple(t-dot(w, base) for w, t in zip(D, targets, strict=True))
    out = set()
    for indices, inv in systems:
        v = tuple(sum(rhs[i]*c[k] for i, c in zip(indices, inv, strict=True)) for k in range(3))
        if all(dot(w, v) >= t for w, t in zip(normals, rhs, strict=True)):
            out.add(v)
    assert out
    return sorted(out)


def _loss(r, u):
    x, y, z = (a-b for a, b in zip(r, u, strict=True))
    return (x*x+y*y+z*z-y*(x+z))/2


def _cache(co):
    """For each rank order, use vertices and their pairwise midpoints as trial slopes."""
    result = []
    for C in co:
        pieces = []
        for i, D, targets in ((5, D0, C[4][:3]), (6, D1, C[4][3:])):
            vertices = _vertices(C[i-5], D, targets)
            if len(vertices) == 1 and not any(vertices[0]):
                continue
            for j, scale in ((i, Q(1)), (i+8, Q(1, 2))):
                R = [tuple(scale*x for x in v) for v in vertices]
                trials = set(R)
                for r, s in combinations(R, 2):
                    trials.add(tuple((x+y)/2 for x, y in zip(r, s, strict=True)))
                slopes = sorted(trials)
                losses = [[_loss(r, u) for r in R] for u in slopes]
                pieces.append((j, R, slopes, losses))
        result.append(pieces)
    return result


def _cuts(cache, point, rows):
    v = point[:3]
    for i, vertices, slopes, losses in cache:
        if i in (5, 13) and v[0] < Q(1, 20) and v[2] < Q(1, 10):
            continue
        rv = [dot(r, v) for r in vertices]
        value, j = max((min(x-y for x, y in zip(rv, w, strict=True)), k)
                       for k, w in enumerate(losses))
        if value > 0:
            row, u = rows[i], slopes[j]
            yield (*(x+y for x, y in zip(row[:3], u, strict=True)),
                   row[3], row[4]+value-dot(u, v))


def _recenter(F, Y, S, J, U, W):
    """A complementary pair of physical labels receives opposite offsets."""
    groups = [frozenset(k for k, r in enumerate(order) if r < 2) for order in tm.RANKS]
    assert len(set(groups)) == 6 and all(groups.count(t) == 4 for t in set(groups))
    center = {t: sum(F[i][6][1] for i in range(24) if groups[i] == t)/4 for t in set(groups)}
    d, v = min(U, W-2*J), min(U, W)
    y = max(0, min(S, 2*v)-v)
    penalty = min(v*v+d*d, v*v+y*y)/4
    second = root(1-W/2-penalty/(root(1-3*W/2)+root(1-W/2))**2)/upper(2)
    for i, t in enumerate(groups):
        if i % 6 in (0, 5):
            continue
        x, old, z, eta = Y[i]
        c = max(old, second) if t in ({0, 2}, {1, 3}) else old
        c += (center[t]-center[frozenset(range(4))-t])/2
        delta = (c-old)/2
        Y[i] = (x+delta, c, z+delta, eta)


def _constraints(box, par, prices, w):
    E, J, U, W, P = par
    z = th.reduced(box, W)
    S, n, slope, L = z[6:]
    assert S <= 3*U
    S = tm.stretch(th.paircap(S, U, L), P, W, J, L)
    n = min(n, S-J)
    z = (*z[:6], S, n, *z[8:])
    assert 0 < n <= S <= Q(2, 5) and max(U, W) < S
    co = marked(S, n, L, par, prices)
    f, extra = th.build(box, w)
    fifth = th.concentration(f, z)
    F = []
    for i, C in enumerate(co):
        direct = [(*r, *f[1][3:]) for r in C[:3]]
        x, y, _ = co[tm.SWAP[i]][0]
        direct.append((x, y, y-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *direct, fifth])
    if S <= Q(7, 20) and (1+slope)*(S-E) < 1:
        cs = [r[:3] for r in f[1:4]]
        c2 = th.coef2(z, cs, E)
        special = directed.first_two(z, cs[0][1], E)
        c3 = min(th.limited(z, cs, U), th.balance(z, cs, W))
        incident = min(c3, th.coef3(z, cs, E, min(S, U)))
        other = min(c3, th.limited(z, cs, S-E))
        for i, C in enumerate(F):
            x, y, r, t, q = C[-1]
            v2 = special if i % 6 == 0 else c2
            v3 = incident if 3 in EDGES[i % 6] else other
            C[-1] = (x, max(y, -v2), max(r, -v3), t, q)
    edge_cases.averages(F, z)
    same, other = tm.joint(z, par)
    bound = Q(670, 1000)
    Y = []
    for i, C in enumerate(co):
        e = i % 6
        if e in (0, 5):
            c = same+(F[e][6][1]-F[5-e][6][1])/2
        else:
            c = max(other, bound) if tm.SECOND[i] in (0, 5) else other
        d1, d3, eta = C[3]
        Y.append((d1+c/2, c, d3+c/2, eta))
    _recenter(F, Y, S, J, U, W)
    return F, extra, z, Y, _cache(co)


def _compare(A, B, C, D, perm, z, F, aux, i, j):
    pi = (I*5)(*perm, 4)
    idx = (I*2)()
    for _ in range(300):
        val = th.pair(A.n, A.V, B.n, B.V, pi, idx)
        assert val >= 0
        if val < DENOM:
            return val
        x, y = A.get(idx[0]), B.get(idx[1])
        left = directed.refine(A, x, directed.planes(C, x, z, 1), True, False)
        right = directed.refine(B, y, directed.planes(D, y, z, 1), True, False)
        if left or right:
            continue
        # The mixed rows are always indexed in the original level-zero list.
        rows = list(directed.planes(F[i], x, z, 1))
        left = directed.refine(A, x, _cuts(aux[i], x, rows), True, False)
        rows = list(directed.planes(F[j], y, z, 1))
        right = directed.refine(B, y, _cuts(aux[j], y, rows), True, False)
        if not (left or right):
            raise ValueError(('mixed supporting planes failed', i, j, val))
    raise ValueError('supporting plane iteration limit')


def central(F, extra, z, theta, Y, aux):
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
            peak = max(peak, _compare(A, B, C, D, perm, z, F, aux, i, j))
            count += 1
    assert count == 732 and 0 < peak < DENOM
    return peak


def peripheral(F, extra, z, theta, bias, aux):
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
            peak = max(peak, _compare(A, B, F[i], F[j], perm, z, F, aux, i, j))
            count += 1
    assert count == 264 and 0 < peak < DENOM
    return peak


def replay(job):
    box, par, vec, prices, w = job
    F, extra, z, Y, aux = _constraints(box, par, prices, w)
    theta = [rats(vec[i:i+4]) for i in range(4, 100, 4)]
    bias = [rats(vec[i:i+4]) for i in range(100, 292, 4)]
    peak = max(central(F, extra, z, theta, Y, aux),
               peripheral(F, extra, z, theta, bias, aux))
    assert type(peak) is int and 0 < peak < DENOM
    return peak
