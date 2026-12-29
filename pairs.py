"""Two marked matchings, with either one orientation or a choice of two.

Check the full cover before replay. Each worker uses the loaded threshold
engine. The adjacent range of heights also uses prepare_interior and replay.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, pairwise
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
import span
import threshold as th
import two_marks as tm
from threshold import (Block, DENOM, EDGES, N, UNIT, aboveroot, belowroot,
                       common_scale, dot, falls, mate, moments, parts, rats)

assert HERE == directed.HERE == edge_cases.HERE == layers.HERE == span.HERE == th.HERE == tm.HERE
assert N == 6 and UNIT == 10**8 and DENOM == 2**56
COUNTS = (28, 24, 17, 35)
EXPECTED = (72057590143050028, 72057580974102000, 72057590160019452, 72057590550905500)
SAMPLES = ((0,), (0,), (0,), (0,))


def _record(row, source, mixed, dual=False):
    i, a, b, P, U, W, E, J, lo, hi, vec, prices = row
    assert all(type(t) is int for t in row[:10])
    assert len(source) == 34 and 0 <= i < len(source)
    assert lo in (3610, 3613) and hi == 3615 and 4400000 <= a < b <= 9000000
    assert 0 < P <= W <= 195 and 0 <= J <= E <= U <= 175
    E, J = max(E, P//2), max(J, P-U)
    assert 0 <= J <= E <= U and 2*J <= P and 0 < E <= E+J <= W
    assert len(vec) == (580 if dual else 388) and all(type(t) is int for t in vec)
    if not dual:
        assert vec[:4] == [UNIT, 0, 0, 0]
    # Here both caps are active. Their strict comparisons to S are
    # checked in replay. A positive J contributes seven columns.
    width = (104 if mixed else 77) + 7*int(J > 0)
    assert len(prices) == 24
    for table in prices:
        layers.matrix(table, 12, width)
    w = source[i][2]
    layers.matrix(w, 9, 29)
    par = tuple(Q(t, 1000) for t in (E, J, U, W, P))
    return mixed, span.make_box(lo, hi, a, b), par, vec, prices, w


def prepare_interior(row, source):
    """Single orientation with edge cap .150, including the adjacent height bands."""
    _, a, b, P, U, W, _, _, lo, hi = row[:10]
    assert (U, hi) == (150, 3615) and lo in (3610, 3613)
    assert 4900000 <= a < b <= 8000000 and 110 <= P <= W <= 180
    return _record(row, source, True)


def _grid(records, first, last, floor, cap):
    heights = {first, last} | {x for r in records for x in r[:2]}
    count = 0
    for a, b in pairwise(sorted(heights)):
        local = [r for r in records if r[0] <= a and b <= r[1]]
        sums = {floor, 180} | {x for r in local for x in r[2:4] if floor < x < 180}
        for p, q in pairwise(sorted(sums)):
            # Rescale both defects to sum p. Double the interval to
            # retain the exact upper endpoint when p is odd.
            cuts = ((2*J, 2*(p-E)) for _, _, P, W, E, J in local if P <= p and q <= W)
            edge_cases.spans(cuts, 2*max(0, p-cap), p)
            count += 1
    return count


def prepare(data, source):
    assert tuple(map(len, data)) == COUNTS
    jobs = []
    coverage = []
    for group, rows in enumerate(data):
        batch, records = [], []
        left = 4700000
        for index, row in enumerate(rows):
            _, a, b, P, U, W, E, J, lo, hi = row[:10]
            if group == 0:
                assert (lo, hi, U) == (3610, 3615, 175)
                assert 8000000 <= a < b <= 9000000 and 105 <= P <= W <= 180
                job = _record(row, source, False)
            elif group == 1:
                assert (lo, hi, U, P, W) == (3610, 3615, 175, 180, 195)
                assert 4400000 <= a < b <= 8250000
                job = _record(row, source, True, index < 6)
            elif group == 2:
                assert (lo, hi, P, U, W, E, J) == (3613, 3615, 150, 175, 180, 150, 0)
                assert 4700000 <= a <= left < b <= 8000000
                left = b
                job = _record(row, source, True)
            else:
                assert lo == 3613 and 4900000 <= a < b <= 5050000 and P >= 135
                job = prepare_interior(row, source)
            records.append((a, b, P, W, max(E, P//2), max(J, P-U)))
            batch.append(job)
        if group == 0:
            assert 16*(Q(3, 8)-Q('.3615')+Q('.08')**2) > 3*Q('.105')
            count = _grid(records, 8000000, 9000000, 105, 175)
        elif group == 1:
            cuts = {4400000, 7350000, 8250000} | {x for r in records for x in r[:2]}
            for a, b in pairwise(sorted(cuts)):
                local = [(E, J) for l, u, _, _, E, J in records if l <= a and b <= u]
                assert any(E <= 150 and J <= 5 for E, J in local)
                if a >= 7350000:
                    assert any(E <= 90 and J <= 30 for E, J in local)
            count = len(cuts)-1
        elif group == 2:
            assert left == 8000000
            count = len(records)
        else:
            count = _grid(records, 4900000, 5050000, 135, 150)
        coverage.append(count)
        jobs.append(batch)
    assert coverage == [16, 21, 17, 16]
    print('Pairs coverage (cells, intervals, rows, cells)', coverage, flush=True)
    return jobs


@lru_cache(1)
def _conditional():
    """Numerators for the 28 determinant corrections after two specified draws."""
    samples = list(parts(7, N))
    det = {m: h for m, (_, h, _) in zip(samples, moments(), strict=True)}
    assert len(det) == 924
    result = []
    for m in samples:
        factors = []
        for i, j in combinations_with_replacement(range(7), 2):
            weight = m[i]*(m[j]-int(i == j))
            if not weight:
                factors.append((0,)*9)
                continue
            remaining = list(m)
            remaining[i] -= 1
            remaining[j] -= 1
            remaining[6] += 2  # Pad the four remaining draws with slack.
            factors.append(tuple(weight*t for t in det[tuple(remaining)]))
        assert len(factors) == 28
        result.append(factors)
    return result


def marked(S, n, L, par, prices):
    """Nine coefficients, two differences and the joint anchor coefficient."""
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
    for (cells, _, _), factors in zip(moments(), _conditional(), strict=True):
        c1, c2, c3 = [dot(cells[i][::2], b) for i in (3, 4, 5)]
        V.append([dot(a, z if 3 <= i < 6 else b) for i, a in enumerate(cells)]
                 + [2*c1-c2, 2*c3-c2, 2*c3-2*c2+dot(cells[1], b)])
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
        assert len(group) == 12
        out = [[], [], [], []]
        for idx, p in enumerate(group):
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
        result.append(out)
    return result


def _constraints(mixed, box, par, prices, w):
    E, J, U, W, P = par
    z = th.reduced(box, W)
    S, n, slope, L = z[6:]
    assert S <= 3*U
    S = tm.stretch(th.paircap(S, U, L), P, W, J, L)
    n = min(n, S-J)
    z = (*z[:6], S, n, *z[8:])
    assert 0 < n <= S <= Q(2, 5) and max(U, W) < S
    co = (marked if mixed else tm.projections)(S, n, L, par, prices)
    f, extra = th.build(box, w)
    fifth = th.concentration(f, z)
    F = []
    for i, C in enumerate(co):
        direct = [(*r, *f[1][3:]) for r in C[:3]]
        x, y, _ = co[tm.SWAP[i]][0]
        direct.append((x, y, y-Q(1061, 1000), *f[1][3:]))
        F.append([*f, *direct, fifth])
    if S <= Q(7, 20) and (not mixed or (1+slope)*(S-E) < 1):
        cs = [r[:3] for r in f[1:4]]
        c2 = th.coef2(z, cs, E)
        special = directed.first_two(z, cs[0][1], E)
        c3 = min(th.limited(z, cs, U), th.balance(z, cs, W))
        incident = other = c3
        if mixed:
            incident = min(c3, th.coef3(z, cs, E, min(S, U)))
            other = min(c3, th.limited(z, cs, S-E))
        for i, C in enumerate(F):
            x, y, r, t, q = C[-1]
            v2 = special if i % 6 == 0 else c2
            v3 = incident if 3 in EDGES[i % 6] else other
            C[-1] = (x, max(y, -v2), max(r, -v3), t, q)
    edge_cases.averages(F, z)
    same, other = tm.joint(z, par)
    bound = Q(670 if W <= Q(18, 100) else 669, 1000)
    Y = []
    for i, C in enumerate(co):
        e = i % 6
        if e in (0, 5):
            c = same+(F[e][6][1]-F[5-e][6][1])/2
        else:
            c = max(other, bound) if tm.SECOND[i] in (0, 5) else other
        d1, d3, eta = C[3]
        Y.append((d1+c/2, c, d3+c/2, eta))
    return F, extra, z, Y


def _binary(F, extra, z, sign, theta, bias, outer):
    """Two peripheral choices. The reflected central branch uses only level zero."""
    blocks = {}
    for i, (a, b, c, w) in enumerate(theta):
        if not outer:
            blocks[i, 0] = Block([*extra, (a, b, c, -1, w)])
            continue
        side = [*extra, (-a, -b, -c, 1, -w)]
        j = mate(i % 6)
        if not j:
            blocks[i, 0] = Block(side)
            continue
        dt, d2, d3, d0 = bias[i]
        primary = (1, int(j == 2)+d2, -d3, dt, d0)
        blocks[i, 0] = Block(side+[tuple(-x for x in primary)])
        blocks[i, j] = Block(side+[primary])
    assert len(blocks) == (24, 40)[outer]
    peak = count = 0
    for (i, k), (j, m) in combinations_with_replacement(blocks, 2):
        perm = tm.relative(i, j)
        if not outer or perm[k] == m:
            A, B = blocks[i, k], blocks[j, m]
            peak = max(peak, directed.compare(A, B, F[i], F[j], perm, z, sign, True, False))
            count += 1
    assert count == (300, 220)[outer] and 0 < peak < DENOM
    return peak


def replay(job):
    mixed, box, par, vec, prices, w = job
    F, extra, z, Y = _constraints(mixed, box, par, prices, w)
    dual = len(vec) == 580
    peak = 0
    for sign, start in (((1, 4), (-1, 292)) if dual else ((1, 4),)):
        f, e = th.part(F, extra, vec[:4] if dual else None, sign)
        theta = [rats(vec[i:i+4]) for i in range(start, start+96, 4)]
        # Each side of a two-orientation record needs only the primary
        # biases. Only a single-orientation record uses alternate biases.
        stop = start+(192 if dual else 288)
        bias = [rats(vec[i:i+4]) for i in range(start+96, stop, 4)]
        if sign == 1:
            inner = tm.central(f, e, z, theta, Y)
        else:
            inner = _binary(f, e, z, sign, theta, bias, False)
        if dual:
            outer = _binary(f, e, z, sign, theta, bias, True)
        else:
            outer = tm.peripheral(f, e, z, theta, bias)
        peak = max(peak, inner, outer)
    assert type(peak) is int and 0 < peak < DENOM
    return peak
