"""Upper limits on the largest remaining deficit. See the accompanying paper.

Rows use units 1e-8 for heights and cuts, 1e-4 for squared radii,
1e-3 for deficits, and 1e-7 for nonnegative multipliers.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, pairwise
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import directed
import edge_cases as edge
import threshold as th
from threshold import (EDGES, N, UNIT, DENOM, aboveroot, belowroot, common_scale,
                       dot, falls, moments, parts, rats)

assert HERE == th.HERE == edge.HERE == directed.HERE
assert N == 6 and UNIT == 10**8 and DENOM == 2**56 and len(EDGES) == 6
COUNTS = (147, 40, 69)
EXPECTED = (72057593441653680, 72057593609576352, 72057593918877932)
SAMPLES = ((20,), (0,), (35,))
# Radius, height, largest deficit, matching cap, and first-edge cutoff.
HIGH = (3613, 3615, 6000000, 8000000, 150, 160, 180, 150)


def cover(rows):
    """First group, after excluding horizontal squared radius >= .360."""
    assert Q('.361')-Q('.03162')**2 > Q('.360')
    # Endpoint comparison for a matching avoiding the mark.
    for x in (Q('.15'), Q('.175')):
        y = Q('.195')-x
        A, B = 1-x*x, 1-y*y
        assert A*B > x*x
        path = 2+(B*(1-x)**2+A*(1-y)**2-2*x*(1-x)*(1-y))/(A*B-x*x)
        assert path*(1-2*(Q('.361')-Q('.08')**2)) < 1

    targets = ((3162000, 190, 0), (4000000, 180, 0),
               (4150000, 175, 0), (4150000, 150, 195))
    cuts = {h for h, _, _ in targets} | {4470000, 8000000}
    cuts.update(t for row in rows for t in row[1:3])
    for a, b in pairwise(sorted(cuts)):
        # Above .0447 the earlier large-deficit test supplies [.27,.40].
        stop = 270 if a >= 4470000 else 400
        for left, start, p in targets:
            if a < left:
                continue
            ranges = []
            for row in rows:
                _, x, y, E, J, U, W, P, lo, hi = row[:10]
                if x <= a and b <= y and P <= p:
                    if hi == 3615 or (hi-3600)*10**12 >= b*b:
                        ranges.append((E, U))
            edge.spans(ranges, start, stop)


def parameters(values):
    _, a, b, E, J, U, W, P, lo, hi = values
    box = edge.make_box(lo, hi, a, b, U <= 200)
    par = tuple(Q(t, 1000) for t in (E, J, U, W, P))
    initial = th.parameters(box)
    assert initial is not None and initial[6] <= 3*par[2]
    assert initial[6] < Q('.391' if lo == 3610 else '.39')
    z = th.reduced(box, par[2])
    S, n, _, L = z[6:]
    z = (*z[:7], min(n, S-par[1]), *z[8:])
    assert 0 < z[7] <= S <= initial[6] and Q(1, 3) < L < Q(3, 8)
    assert par[0]+par[1] <= S
    if P < 0:
        assert S < 3*par[0] and S-2*par[0] < -par[4]
    return box, par, z


def prepare(data, source):
    assert type(data) is list and tuple(map(len, data)) == COUNTS
    assert len(source) == 34 and all(0 < v < DENOM for v in EXPECTED)
    lo, hi, left, right, start, stop, cap, cutoff = HIGH
    jobs = []
    for group, rows in enumerate(data):
        assert type(rows) is list
        batch = []
        for row in rows:
            assert type(row) is list and len(row) == 12
            i, a, b, E, J, U, W, P, l, u, vec, prices = row
            assert all(type(t) is int for t in row[:10]) and 0 <= i < len(source)
            assert 3162000 <= a < b <= 8000000 and 150 <= E <= U <= 400
            if group == 0:
                assert 3610 == l <= u <= 3615 and W == 400
                assert (P, J) == (0, 0) or (P, J, E, U) == (195, 20, 150, 175)
            elif group == 1:
                assert 4400000 <= a < b <= 4800000 or 6000000 <= a < b <= 8000000
                assert row[3:10] == [160, 0, 175, 180, 0, 3613, 3615]
            else:
                assert left <= a < b <= right and (l, u, W) == (lo, hi, cap)
                assert E == start and stop <= U <= 175 and J == 0 and P in (0, -cutoff)
            assert type(vec) is list and len(vec) == 196 and all(type(v) is int for v in vec)
            w = source[i][2]
            assert len(w) == 9 and all(len(p) == 29 for p in w)
            assert all(type(t) is int and t >= 0 for p in w for t in p)
            box, par, z = parameters(row[:10])
            size = 28+7+7*(J > 0)+{0: 0, 195: 7, -150: 42}[P]
            size += 6*(par[2] < z[6])+21*(par[3] < z[6])+35+7
            assert type(prices) is list and len(prices) == 12
            for pos in prices:
                assert type(pos) is list and len(pos) == 9
                for p in pos:
                    assert type(p) is list and len(p) == size
                    assert all(type(t) is int and t >= 0 for t in p)
            batch.append((box, par, z, vec, prices, w))
        jobs.append(batch)
    cover(data[0])
    for a, b in ((4400000, 4800000), (6000000, 8000000)):
        edge.spans((r[1:3] for r in data[1]), a, b)
    # In this group the first edge of the chosen maximum matching is < .15.
    edge.spans((r[1:3] for r in data[2]), left, right)
    return tuple(jobs)


def projections(S, n, L, par, prices):
    """The directed projection test with two extra matching conditions."""
    E, J, U, W, P = par
    if P == 0:
        return edge.projections(S, n, L, par[:4], prices)
    assert 0 < n <= S < 1 and Q(1, 3) < L < Q(3, 8)
    assert (P == Q('.195') and J == Q('.02')) or (P == -Q('.15') and J == 0)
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
    degree = 2
    det = [val*S**j/falls(N, j+degree)
           for val, top in ((4-8*L, 3), (-4, 4)) for j in range(top+1)]
    nums = base+mix+det+[E/N, J/N, U/N, W/N, S/falls(N, 2), abs(P)/N]
    sc, terms = common_scale(nums)
    assert all(x*sc == y for x, y in zip(nums, terms, strict=True))
    B, Z, G = terms[:7], terms[7:20], terms[20:29]
    e0, j0, u0, w0, x0, p0 = terms[29:]
    samples = list(parts(7, N))
    assert len(samples) == len(moments()) == 924
    det_by_type = {m: dot(h, G) for m, (_, h, _) in zip(samples, moments())}
    raw, H = [], []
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
            for idx_edge, bound in ((e, e0), (5-e, j0)):
                if bound:
                    row.extend(m[k]*((m[idx_edge]-int(k == idx_edge))*x0-bound) for k in range(7))
            if P > 0:
                # The matching containing the mark has sum at least P.
                row.extend(m[k]*((m[e]+m[5-e]-int(k in (e, 5-e)))*x0-p0)
                           for k in range(7))
            else:
                # The mark lies outside the selected maximum matching.
                # Remove the first draw before forming the two differences.
                for k in range(7):
                    sums = [m[c]+m[5-c]-int(k in (c, 5-c)) for c in range(3)]
                    g = sums.pop(min(e, 5-e))
                    d, f = sums
                    row.extend((m[k]*(d+f-g)*x0, m[k]*((d-g)*(g-f)+g)*x0))
                    row.extend(m[k]*(p0-(m[c]-int(k == c))*x0)
                               for c in range(6) if c not in (e, 5-e))
            if U < S:
                row.extend(m[k]*(u0-(m[k]-1)*x0) for k in range(6))
            if W < S:
                for j in range(3):
                    row.extend(m[k]*(w0-(m[j]+m[5-j]-int(k in (j, 5-j)))*x0)
                               for k in range(7))
            for j in range(6):
                if j != e:
                    row.extend(m[k]*(m[e]-m[j]-int(k == e)+int(k == j))*x0 for k in range(7))
            value = dot(m, signs)
            row.extend(m[k]*(value-signs[k])*x0 for k in range(7))
            table.append(row)

        assert len(group) == 9
        out = []
        for idx, p in enumerate(group):
            assert len(p) == len(table[0]) and all(type(t) is int and t >= 0 for t in p)
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(x[idx]*10**7+sum(y[i]*w for i, w in nz)
                       for x, y in zip(raw, table, strict=True))
            k, j = idx//3+1, idx%3+1
            err = aboveroot(Q(j*(4-j), 4))*(rem*aboveroot(Q(1, k)-Q(1, 4))+inv*n/4)
            if k == 2:
                err += aboveroot(Q(j*(4-j), 2))*rate*S*(rem+abs(v)*n**N)
            q = -Q(peak, sc*10**7)-err
            y = q*(belowroot(2) if q >= 0 else aboveroot(2))
            out.append(Q(y*UNIT//1, UNIT))
        result.append([out[i:i+3] for i in (0, 3, 6)])
    return result


def replay(job):
    box, par, z, vec, prices, w = job
    co = projections(z[6], z[7], z[-1], par, prices)
    F, extra = edge.anchors(box, w, z, co, par, matching=False)
    assert len(F) == 12
    edge.averages(F, z)
    peak = 0
    for sign, o in ((1, 4), (-1, 100)):
        f, g = th.part(F, extra, vec[:4], sign)
        theta = [rats(vec[i:i+4]) for i in range(o, o+48, 4)]
        bias = [rats(vec[i:i+4]) for i in range(o+48, o+96, 4)]
        for outer in (0, 1):
            peak = max(peak, directed.oriented_test(f, g, z, sign, theta, bias, outer))
    assert 0 < peak < DENOM
    return peak
