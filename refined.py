"""Joint bounds on the final anchor with two marked matchings.

In the higher band, flag 1 interchanges the two leading matchings.
Flags refer to the same choice of labels for the entire set.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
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
from threshold import (Block, DENOM, EDGES, N, UNIT, aboveroot, belowroot,
                       common_scale, dot, falls, mate, moments, parts, rats)

assert HERE == pairs.HERE == directed.HERE == edge_cases.HERE == layers.HERE == span.HERE == th.HERE == tm.HERE
assert N == 6 and UNIT == 10**8 and DENOM == 2**56
COUNTS = (17, 20)
EXPECTED = (72057588775373072, 72057589800654508)
SAMPLES = ((0,), (12,))


def prepare(data, source):
    assert type(data) is list and tuple(map(len, data)) == COUNTS
    assert len(source) == 34 and all(0 < x < DENOM for x in EXPECTED)
    # An edge of deficit >= .15 outside the first matching requires
    # horizontal squared radius low enough to pass the path bound.
    assert 1/(1-2*(Q('.361')-Q('.0575')**2)) > Q(671, 191)
    jobs = []
    for group, rows in enumerate(data):
        assert type(rows) is list
        left = [5250000, 5750000] if group else [4400000]
        end = 8000000 if group else 5250000
        batch = []
        for record in rows:
            assert type(record) is list
            flag, row = record if group else (0, record)
            assert type(flag) is int and 0 <= flag < len(left)
            assert type(row) is list and len(row) == 12
            i, a, b, P, U, W, E, J, lo, hi, vec, prices = row
            assert all(type(x) is int for x in row[:10]) and 0 <= i < len(source)
            assert a == left[flag] < b <= end
            left[flag] = b
            assert (lo, hi, U, W, J) == (3610, 3613, 175, 180, 0)
            assert P == E == (160 if b <= 4500000 else 150)
            assert type(vec) is list and len(vec) == 388 and all(type(x) is int for x in vec)
            assert vec[:4] == [UNIT, 0, 0, 0] and not any(vec[292:])
            assert type(prices) is list and len(prices) == 24
            for k, matrix in enumerate(prices):
                assert type(matrix) is list and all(type(v) is list for v in matrix)
                layers.matrix(matrix, 14+int(k == 8), 104+7*flag)
            layers.matrix(source[i][2], 9, 29)
            par = tuple(Q(t, 1000) for t in (E, J, U, W, P))
            box = span.make_box(lo, hi, a, b)
            batch.append((flag, box, par, vec, prices, source[i][2]))
        assert left == [end]*len(left)
        jobs.append(batch)
    return tuple(jobs)


def marked(S, n, L, par, prices, flag):
    """Extend the two-mark calculation to two joint bounds and a reversal."""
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
        H.append([dot(h, g) for h in factors])
    assert len(H) == len(samples) == 924
    assert len(prices) == 24
    result, gains = [], []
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
                    sign = -1 if flag and second in (a, 5-a) else 1
                    row.extend(sign*m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))
                                     -(m[a]+m[5-a]-int(k in (a, 5-a))))*x0
                               for k in range(7))
            # Matching sum >= P and first edge defect >= second edge defect.
            row.extend(m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))*x0-p0) for k in range(7))
            row.extend(m[k]*(m[e]-m[5-e]-int(k == e)+int(k == 5-e))*x0 for k in range(7))
            # Secondary matching >= remaining matching. Its marked edge is the larger one.
            value = dot(m, signs)
            row.extend(m[k]*(value-signs[k])*x0 for k in range(7))
            row.extend(m[k]*(m[second]-m[5-second]-int(k == second)
                             +int(k == 5-second))*x0 for k in range(7))
            if flag:
                assert P == Q('.15')
                row.extend(m[k]*(p0-(m[second]-int(k == second))*x0) for k in range(7))
            M.append(row)
        assert len(group) == 14+int(key == 8)
        out = [[], [], [], []]
        for idx, p in enumerate(group[:12]):
            assert len(p) == len(M[0]) and all(type(x) is int and x >= 0 for x in p)
            k, j = idx//3+1, idx%3+1
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(f[idx]*10**7+sum(h[i]*w for i, w in nz) for f, h in zip(V, M, strict=True))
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

        def support(idx, values, tail, den):
            nz = [(i, w) for i, w in enumerate(group[idx]) if w]
            peak = max(a*10**7+den*sum(h[i]*w for i, w in nz)
                       for a, h in zip(values, M, strict=True))
            q = -Q(peak, den*sc*10**7)-tail
            return q*(belowroot(2) if q >= 0 else aboveroot(2))

        err1 = u*aboveroot(Q(3, 4))+v*n0/4
        err0 = aboveroot(Q(3, 4))*err1
        g1 = support(12, (5*r[0]+2*r[1] for r in V), err0+Q(2, 5)*err1, 5)
        g2 = support(13, (2*r[1]+7*r[2] for r in V), err1+Q(7, 2)*err0, 2)
        gains.append((max(0, g1-out[0][0]-Q(2, 5)*out[0][1]),
                      max(0, g2-out[0][1]-Q(7, 2)*out[0][2])))
        if key == 8:
            ids = {m: i for i, m in enumerate(samples)}
            rev = [ids[tuple(m[k] for k in (5, 4, 2, 3, 1, 0, 6))] for m in samples]
            together = support(14, (r[0]+V[k][0] for r, k in zip(V, rev, strict=True)), 2*err0, 1)
        result.append(out)
    plus = (together-max(result[k][0][0] for k in (2, 8))
            -max(result[k][0][0] for k in (14, 20)))/2
    return result, gains, max(0, plus)


def _constraints(flag, box, par, prices, w):
    E, J, U, W, P = par
    z = th.reduced(box, W)
    S, n, slope, L = z[6:]
    assert S <= 3*U
    S = tm.stretch(th.paircap(S, U, L), P, W, J, L)
    n = min(n, S-J)
    z = (*z[:6], S, n, *z[8:])
    assert 0 < n <= S <= Q(2, 5) and max(U, W) < S
    co, gains, plus = marked(S, n, L, par, prices, flag)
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
    _, u, a = z[:3]
    t = min(W, U)
    variance = (t*t+(min(2*t, S)-t)**2)/4
    V = max(-W, -S/2, 8*(Q(3, 8)-u+a*a)-2*W)

    def bound(v, penalty):
        den = (th.root(1-3*W/2)+th.root(1+v))**2
        return th.root(1+v-penalty/den)/th.upper(2)

    other = max(other, bound(V, variance))
    second = max(other, bound(-W/2, variance), Q(67, 100))
    if flag:
        # The usual primary bound assumes the maximum matching.
        same = bound(E-S/2, t*t/2)
        second = max(second, same)

    labels = [sum(1 << j for j, rank in enumerate(order) if rank < 2)
              for order in tm.RANKS]
    means = {}
    for m in (3, 5, 6, 9, 10, 12):
        selected = [F[i][6][1] for i in range(24) if labels[i] == m]
        assert len(selected) == 4
        means[m] = sum(selected)/4
    Y = []
    for i, m in enumerate(labels):
        e = i % 6
        if m in (3, 12):
            base = same
            shift = (F[e][6][1]-F[5-e][6][1])/2
        else:
            base = second if m in (5, 10) else other
            shift = (means[m]-means[15-m])/2
        step = max(Q(3, 10000), (base-(means[m]+means[15-m])/2+Q(5, 10000))/5)
        c = base+shift
        d1, d3, eta = co[i][3]
        Y.append((c/2+d1, c, c/2+d3, eta, step))
    return F, extra, z, Y, gains, plus


def improve(C, x, z, gain, boost):
    """Tighten the last anchor and its average, once per joint bound."""
    rows = list(directed.planes(C, x, z, 1))
    for j, t in ((5, Q(1)), (len(rows)-4, Q(1, 2))):
        B = list(rows[j])
        B[0] += boost*t
        yield tuple(B)
        for k, y, r in ((0, max(0, gain[0]-boost)*t, Q(5, 2)), (1, gain[1]*t, Q(2, 7))):
            if y <= 0:
                continue
            h = y*r
            K = (h*h+y*y+h*y)/2
            p = max(0, min(1, Q(1, 2)-(y*x[k]-h*x[k+1])/(2*K)))
            A = B.copy()
            A[k] += p*y
            A[k+1] += (1-p)*h
            A[4] -= p*(1-p)*K
            yield tuple(A)
    yield from rows


def compare(A, B, C, D, perm, z, left, right, boost_a=0, boost_b=0):
    pi = (th.I*5)(*perm, 4)
    idx = (th.I*2)()
    for _ in range(300):
        val = th.pair(A.n, A.V, B.n, B.V, pi, idx)
        assert val >= 0
        if val < DENOM:
            return val
        x, y = A.get(idx[0]), B.get(idx[1])
        ok_a = directed.refine(A, x, improve(C, x, z, left, boost_a), True, False)
        ok_b = directed.refine(B, y, improve(D, y, z, right, boost_b), True, False)
        if not (ok_a or ok_b):
            raise ValueError(('strict diameter test failed', perm, val, x, y))
    raise ValueError('supporting plane iteration limit')


def central(F, extra, z, theta, Y, gains, plus):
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
        # Boosted levels 10..19 use separate blocks, including level zero.
        if j == 10:
            return blocks[i, j], F[i]
        x, t, w, eta, step = Y[i]
        h = step*(j % 10-5)
        row = (x+h/2, t+h, w+h/2, *F[i][1][3:])
        cuts = [row]
        for v in (2, 4, 6):
            tau = Q(v, 100)
            s = row[1]-tau*tau/4
            cuts.append((row[0]-Q(22, 10000), s, s/2+eta+Q(113, 200)*tau, *row[3:]))
        return blocks[i, j], F[i][:10]+cuts+F[i][10:]

    peak = count = 0
    for i, j in combinations_with_replacement(range(24), 2):
        perm = tm.relative(i, j)
        steps = 9 if min(perm[:2]) >= 2 else 0
        for k in range(steps+1):
            reverse = i % 6 == j % 6 == 2 and perm[0] == 3 and perm[3] == 0
            for side in ((1, 2) if plus and reverse else (0,)):
                A, C = piece(i, k+10*(side == 1))
                B, D = piece(j, steps-k+10*(side == 2))
                peak = max(peak, compare(A, B, C, D, perm, z, gains[i], gains[j],
                                         plus*(side == 1), plus*(side == 2)))
            count += 1
    assert count == 732 and 0 < peak < DENOM
    return peak


def peripheral(F, extra, z, theta, bias, gains):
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
            assert j == 2 and mate(tm.SECOND[i]) in (0, 1)
            if mate(tm.SECOND[i]) == 1:
                at, a2, a3, a0 = bias[i+24]
                alt = (1, a2, -a3, at, a0)
                blocks[i, 1] = Block(rest+[alt])
                rest.append(tuple(-x for x in alt))
        blocks[i, 0] = Block(rest)
        blocks[i, j] = Block(side+[primary])
    assert len(blocks) == 44
    peak = count = 0
    for (i, k), (j, m) in combinations_with_replacement(blocks, 2):
        perm = tm.relative(i, j)
        if perm[k] == m:
            A, B = blocks[i, k], blocks[j, m]
            peak = max(peak, compare(A, B, F[i], F[j], perm, z, gains[i], gains[j]))
            count += 1
    assert count == 264 and 0 < peak < DENOM
    return peak


def replay(job):
    flag, box, par, vec, prices, w = job
    F, extra, z, Y, gains, plus = _constraints(flag, box, par, prices, w)
    theta = [rats(vec[i:i+4]) for i in range(4, 100, 4)]
    bias = [rats(vec[i:i+4]) for i in range(100, 292, 4)]
    inner = central(F, extra, z, theta, Y, gains, plus)
    outer = peripheral(F, extra, z, theta, bias, gains)
    peak = max(inner, outer)
    assert type(peak) is int and 0 < peak < DENOM
    return peak
