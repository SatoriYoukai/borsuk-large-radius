"""Recheck the circumradius band. Run python -I -B band.py with rustc on PATH.

No search routines or numerical libraries are needed. The two entries in
data.json are four-anchor scores (two height slabs), then box records
    [box, mass bound, sparse multipliers, policy, scores, interpolation].
Units are 10^-8 except 10^-7 for multiplier values and 10^-2 for interpolation
parameters. A null interpolation parameter selects the norm bound.

Each Rust task describes one branch and one colour mode, in this order:
quadratic constraints, one list of linear constraints per rank region,
and the full list of required comparisons with their permutations.
Each list is prefixed by its length. The Rust program reports the task
index, the comparison count, and an upper bound with denominator 2^56.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import isqrt, lcm, prod, ceil
from pathlib import Path
import json
import subprocess
import tempfile
import os

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

UNIT = 10**8
G = 2**20
SCALE = 4*G*G
D = 2**28
GRID = 10**18
INDEX = range(4)
EDGES = list(combinations(INDEX, 2))
H = [[4*int(i < j)-j for j in (1, 2, 3)] for i in INDEX]


def lo(x):
    assert x >= 0
    return Q(isqrt(x.numerator*GRID**2//x.denominator), GRID)


def up(x):
    return lo(x)+Q(1, GRID)


def unpack(row):
    assert all(type(v) is int for v in row)
    return [Q(v, UNIT) for v in row]


def bound(x):
    return Q(ceil(x*UNIT), UNIT)


def outer(r):
    # r=(a,b) means a.y<=b or q(y)+a.y<=b.
    assert len(r) == 5 and all(type(x) in (int, Q) for x in r)
    a = [x*SCALE//1 for x in r[:4]]
    b = ceil(r[4]*SCALE+sum(x*SCALE-d for x, d in zip(r, a)))
    return a+[b]


def alternatives(u, v):
    assert u > 0 and 0 <= 3*v <= 2*u
    w = u-v
    seeds = {(u/3,)*3, (w, v/2, v/2)}
    if v <= w:
        seeds.update([(u/2, u/2, 0), (w, v, 0)])
    else:
        seeds.add((w, w, v-w))
    options = {((u-v/2)/2,)*2+(v/2,)}
    for a, b in combinations_with_replacement(sorted(seeds), 2):
        options.add(tuple((x+y)*Q(1, 2) for x, y in zip(a, b)))
    for row in sorted(options):
        assert min(row) >= 0 and max(row) <= w and sum(row) == u
        yield row


def witness(j, params):
    u, v, d = params
    others = [i for i in reversed(INDEX) if i != j]
    for p in alternatives(u, v):
        a = [(u*H[j][k]-sum(t*H[i][k] for i, t in zip(others, p)))/4 for k in range(3)]
        yield a+[-1, up(1+u*u+sum(t*t for t in p))-d]


def branches(policy):
    # Orientation, direct inequalities, width bound, failed inequality.
    if not policy:
        yield 1, [], None, None
    elif type(policy[0]) is int:
        width, p, a, m, b = unpack(policy)
        f, g = [p, Q(0), a], [m, Q(0), b]
        assert min(p, m) > 0
        for sign, h, direct, failed in [(1, width, f, g), (-1, 1-width, g, f)]:
            yield sign, [direct], None, None
            yield sign, [], h, failed
    else:
        conditions = [unpack(x) for x in policy]
        yield -1, conditions, None, None
        for c in conditions:
            yield 1, [], None, c


def program(balls, planes, policy, scores):
    choices = list(branches(policy))
    assert len(choices) == len(scores)
    for (sign, direct, width, failed), sc in zip(choices, scores):
        def turn(rows):
            return [[a, b, c, t*sign, r] for a, b, c, t, r in rows]
        q = [outer(r) for r in turn(balls)]
        assert len(sc) == (8 if failed else 4)
        score = unpack(sc)
        ids = list(INDEX) if failed else [-1]
        lines = []
        for i in ids:
            cuts = turn(planes)
            cuts.extend([[0, v, u, -1, d] for u, v, d in direct])
            if width is not None:
                cuts.append([0, 0, 0, -1, width])
            if failed:
                cuts.extend(witness(i, failed))
            lines.append([outer(r) for r in cuts])
        for mode in [0, 1]:
            rows = [[len(q)], *q, [len(ids)]]
            for rank, extra in zip(ids, lines):
                a, b, c, e = score[4:] if rank in (0, 1) else score[:4]
                scoreplane = outer([(1-2*mode)*x for x in (a, b, c, -1, -e)])
                rows.extend([[len(extra)+1], scoreplane, *extra])
            pairs = []
            for i, j in combinations_with_replacement(range(len(ids)), 2):
                # The lexicographically largest admissible permutation reverses the free ranks.
                p = next((p for p in permutations(reversed(INDEX))
                        if (not mode or p[0] == 0) and
                        (not failed or p[i] == j)), None)
                if p is not None:
                    pairs.append([i, j, *p, 4])
            rows.extend([[len(pairs)], *pairs])
            yield ' '.join(str(x) for r in rows for x in r), len(pairs)


def engine(path, programs):
    data = f"{SCALE} {len(programs)}\n"+'\n'.join(e for e, _ in programs)
    res = subprocess.run([str(path)], input = data, text = True, capture_output = True)
    lines = res.stdout.splitlines()
    if res.returncode:
        raise ValueError((len(lines), res.stderr))
    assert len(lines) == len(programs)
    maximum = 0
    for i, (line, (_, n)) in enumerate(zip(lines, programs)):
        index, expected, z = map(int, line.split())
        assert i == index and n == expected and 0 <= z < D*D
        maximum = max(z, maximum)
    return maximum


def falling(a, j):
    return prod(a-i for i in range(j))


def coefficients():
    # Coefficients of det(I+Delta+z 11^t), for z^0 and z^1.
    polys = Counter()
    for p in permutations(INDEX):
        sign = (-1)**sum(p[i] > p[j] for i, j in EDGES)
        for omit in [None, *INDEX]:
            variables = [EDGES.index(tuple(sorted((i, p[i])))) for i in INDEX
                       if i != p[i] and i != omit]
            polys[omit is not None, tuple(sorted(variables))] += sign
    return [(adj, len(t), val, Counter(t)) for (adj, t), val in polys.items() if val]


@cache
def basis():
    # Given the multiset of six samples, sum ordered products of 4 P E
    # over all ordered draws of j distinct sample positions.
    @cache
    def apply(m, j, x):
        if j == 0:
            return x
        acc = [0]*4
        for e in set(m)-{6}:
            i, k = EDGES[e]
            y = apply(remove(m, e), j-1, x)
            acc[i] += m.count(e)*y[k]
            acc[k] += m.count(e)*y[i]
        s = sum(acc)
        return tuple(4*z-s for z in acc)
    def remove(m, e):
        h = m.index(e)
        return m[:h]+m[h+1:]
    # Four times the dot product with f_j. The right vector below is scaled by 12.
    def gap(x, j):
        return 4*sum(x[:j])-j*sum(x)
    polys = coefficients()
    table = []
    for m in combinations_with_replacement(range(7), 6):
        num = [m.count(i) for i in range(7)]
        det = [0]*9
        for adj, k, sign, powers in polys:
            det[5*adj+k] += sign*prod(falling(num[e], power) for e, power in powers.items())
        rows = [[] for _ in range(9)]
        for k in (1, 2, 3):
            for j in range(7):
                x = tuple((12//k)*int(i >= 4-k)+3*(2*j-1) for i in INDEX)
                a = apply(m, j, x)
                for l in (1, 2, 3):
                    rows[3*k+l-4].append(gap(a, l))
            if k == 2:
                for j in range(6):
                    terms = [apply(remove(m, e), j, (0, 0, -1, 1)) for e in m if e in (1, 3)]
                    for l in (1, 2, 3):
                        rows[2+l].append(sum(gap(a, l) for a in terms))
        prices = []
        for i in INDEX:
            r = sum(num[e] for e, edge in enumerate(EDGES) if i in edge)
            for e in range(7):
                prices.append((num[e], num[e]*(r-int(e < 6 and i in EDGES[e]))))
        table.append((rows, det, prices))
    assert len(table) == 924
    apply.cache_clear()
    return table


def polar(s, n, L, tau, dual):
    from operator import mul
    assert 0 < n <= s < 1 and Q(1, 3) < L <= Q(3, 8) and 0 <= tau <= Q(1, 2)
    c = [Q(1)]
    for j in range(1, 7):
        c.append(c[-1]*Q(3-2*j, 2*j))
    factors = [c[j]*(s/4)**j/falling(6, j)/48 for j in range(7)]
    shift = [12*tau*s*factors[j]/(6-j) for j in range(6)]
    det = [a*s**j/falling(6, j)/10**7 for a, N in ((-4, 5), (4-8*L, 4)) for j in range(N)]
    numbers = factors+shift+det+[n/(6*10**7), s/(30*10**7)]
    den = lcm(*(x.denominator for x in numbers))
    raw = [int(den*x) for x in numbers]
    assert all(Q(y, den) == x for x, y in zip(numbers, raw))
    groups = [raw[:7]]*3+[raw[:13]]*3+[raw[:7]]*3
    dh = raw[13:22]
    f, g = raw[-2:]
    # Sparse multiplier positions are zero-based.
    sparse = [[] for _ in range(9)]
    adj = [0]*9
    # The nine cells are row-major. Each block of 29 is the determinant
    # correction, then seven sample types times four row-sum corrections.
    for pos, val in dual:
        assert type(pos) is type(val) is int and 0 <= pos < 9*29 and val >= 0
        cell, p = divmod(pos, 29)
        if p == 0:
            adj[cell] += val
        else:
            e, i = divmod(p-1, 4)
            sparse[cell].append((7*i+e, val))
    maxima = [None]*9
    for rows, polynomial, prices in basis():
        h = sum(map(mul, polynomial, dh))
        for k in range(9):
            v = sum(map(mul, groups[k], rows[k]))+adj[k]*h
            for t, price in sparse[k]:
                a, b = prices[t]
                v += price*(a*f-b*g)
            if maxima[k] is None or v > maxima[k]:
                maxima[k] = v
    t = max(1-n, lo(1-n))
    rem = 1-t-sum(abs(c[i])*n**i for i in range(1, 7))
    inv = 1/t-sum(2*i*abs(c[i])*n**(i-1) for i in range(1, 7))
    assert min(rem, inv) >= 0
    C = [[], [], []]
    for z, val in enumerate(maxima):
        k, j = z//3+1, z%3+1
        err = rem*up(Q(1, k)-Q(1, 4))+inv*n/4
        if k == 2:
            err += up(2)*tau*s*(rem+abs(c[6])*n**6)
        cost = Q(val, den)+up(Q(j*(4-j), 4))*err
        C[k-1].append(-bound(cost*(up(2) if cost >= 0 else lo(2))))
    return C


def parameters(box, S):
    l, u, a, b, A, H = unpack(box)
    assert Q('.364') <= l < u <= Q('.3655') and 0 < a < b <= Q('.152') and 0 <= A < H <= Q('.61')
    g = 1-2*l
    r = l-b*b
    mu = min(Q(1, 5), g/2+a*a/(g+2*a*a))
    m = max(A, a*(1/mu-1))
    H = min(H, up(u))
    assert m <= H and m*m <= u and r > Q(1, 3)
    N = g*(1+H/a)-1
    s = Q(S, UNIT)
    n = min(s, N)
    assert 0 < n <= s < 1 and (1-2*u)*(1+m/b) > 1
    d = Q(3, 8)-r
    if s*(1-8*d) < 16*d:
        assert n == N and s < 2*n
        # Check the extremal pattern by solving (I+E) x = 1.
        x = s-n
        y = n-x
        edges = (y, x, 0, x, 0, 0) if x <= y else (y, y, x-y, x, 0, 0)
        M = [[Q(int(i == j)) for j in INDEX]+[Q(1)] for i in INDEX]
        for (i, j), v in zip(EDGES, edges):
            M[i][j] = M[j][i] = v
        for i in INDEX:
            M[i] = [z/M[i][i] for z in M[i]]
            for j in INDEX:
                if i != j:
                    M[j] = [z-M[j][i]*v for z, v in zip(M[j], M[i])]
        assert (1-2*r)*sum(row[4] for row in M) < 1
    return l, u, a, b, m, H, s, n, N, r


def basic(z):
    l, u, a, b, m, H, s, n, N, r = z
    g = 1-2*l
    y = up(u-m*m)
    c1 = up(3)*y
    c2 = 2*y
    c3 = min(c1, (g*(1+m/a)-1)/(2*lo(2))+c1*(1-lo(1-n)))
    return [-c1, -c2, -c3, -2*m, 1-l]


def interpolated(z, anchor, proposals):
    # Both horizontal coefficients use the same height interpolation.
    l, u, a, b, m, H, s, n, N, r = z
    g, G0 = 1-2*l, 1-2*u
    d0 = G0*(1+m/b)-1
    e = d0-(1+d0)*s
    r2, r3 = up(2), up(3)
    c1 = r3*up(u-m*m)
    assert e > 0 and s <= Q(34, 100) and min(c1+anchor[0], *anchor[1:]) >= 0
    tail = up(1/(1-n))-1-n/2
    B0 = G0+2*a*a
    B1 = g+2*b*b
    aa = up(1/(1-s))
    bb = lo(1/(1+s/2))
    k0 = Q(1, 2)-bb/4
    k1 = (aa-1)/(2*s)
    c = bb**3/8-(aa/2+up(1/(1+s/2))-Q(3, 2))/(4*s)
    assert c > 0 and k0 > c*s
    def estimate(j, T, code):
        assert type(code) is int
        d = g*(1+T/a)-1
        eta = Q(code, 100)
        if j == 1:
            U, V = (eta*B1, eta*B0*(1-n)) if eta >= 0 else (eta*B0, eta*B0)
            p = Q(1, 2)+(r3+1)*tail/4+U+max(0, Q(1, 4)-V)*n
            assert p >= 0
            val = p*d-eta*(G0-2*b*T if eta >= 0 else g-2*a*T)
        else:
            A = k0+eta
            B = k1+c-eta*(1-s)
            C = (A-c*s)*e/(1+e)
            assert eta >= 0 and B > 0 and eta*(1+e) <= A-c*s
            U = (G0-2*b*T)/(G0+2*b*b)
            val = A*d-eta*U+max(
                0,
                max(0, B*(d+s)-C)**2/(8*B)-c*s*d,
                max(0, (B-c)*d-C)**2/(4*B),
                B*(d+(1+d)*s)**2/(8*(1+d))-c*s*d,
                max(0, B-c)**2*d*d/(4*B*(1+d)),
                max(0, B/2-c)*d*s)
        return r2*max(0, val)
    def ordinate(j):
        knots = ([6, 16, 30, 48, 70, 100, 150, 610] if j == 1 else
               [5, 12, 17, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 40, 70, 120, 225, 610])
        start = m
        ans = 0
        for index, offset in enumerate(knots):
            end = min(m+Q(offset, 1000), H)
            code = proposals[j-1][index]
            def ratio(T, val):
                return (m+b)*(val+anchor[j])/(T+b)-anchor[j]
            if code is None:
                best = ratio(start, (2 if j == 1 else r3)*up(u-start**2))
            else:
                best = max(ratio(T, estimate(j, T, code)) for T in (start, end))
            ans = max(ans, best)
            start = end
            if start == H:
                break
        assert start == H and len(proposals[j-1]) == index+1
        return bound(ans)
    assert len(proposals) == 2
    return [-c1, -ordinate(1), -ordinate(2), -2*m, 1-l]


def anchors(scores):
    L = Q('.36225')
    U = Q('.3655')
    d = Q(3, 8)-L
    s = 16*d/(1-8*d)
    C = polar(s, s, L, 0, [])
    fixed = [[210471, 621618, 1032767], [269849, 662239, 313987], [289572, 172614, 73279]]
    fixed = [[Q(c, 10**6) for c in v] for v in fixed]
    for i in range(3):
        assert all(x >= y for x, y in zip(C[i], fixed[i]))
        assert 31*fixed[0][i]+69*fixed[2][i] >= 30*up(Q((i+1)*(3-i), 4))
    assert U-L < Q('.06')**2 and len(scores) == 2
    for k, theta in enumerate(scores):
        a = Q(3*k, 100)
        h = a+Q('.015')
        R = Q(389-2*k, 1000)
        assert (up(U)+up(Q('.015')**2+((U-L-a*a)/Q('.30'))**2))**2 <= R
        balls = [row+[0, 1-L] for row in fixed]+[[0, 0, 0, -2*h, R-h*h]]
        yield from program(balls, [], [50900000, 20500000, 51300000, 20500000, 53600000], theta)


def boxes(row):
    box, S, dual, policy, scores, proposals = row
    assert type(S) is int
    z = parameters(box, S)
    l, u, a, b, m, H, s, n, N, r = z
    C = polar(s, n, r, Q(3, 50), dual)
    fifth = interpolated(z, C[0], proposals) if proposals else basic(z)
    balls = [[0, 0, 0, 0, u], fifth]
    balls.extend(row+[a+b, 1-l+(b-a)*up(u)] for row in C)
    return program(balls, [[0, 0, 0, -1, 1-m]], policy, scores)


def cover(rectangles, region):
    assert rectangles
    if not region:
        return 1
    x, y = region[:2]
    breaks = sorted({x, y}|{v for r in rectangles for v in r[:2] if x < v < y})
    parts = 0
    for left, right in zip(breaks, breaks[1:]):
        rest = [r[2:] for r in rectangles if r[0] <= left and r[1] >= right]
        parts += cover(rest, region[2:])
    return parts


def main():
    here = Path(__file__).resolve().parent
    anchor_scores, records = json.loads((here/'data.json').read_text(encoding = 'utf8'))
    assert len(records) == 274
    mid = records[:163]
    high = records[163:]
    regions = [
        (mid, [36400000, 36450000, 4180000, 8000000, 0, 61000000]),
        (mid, [36450000, 36550000, 4700000, 8000000, 0, 61000000]),
        (high, [36400000, 36550000, 8000000, 15200000, 0, 61000000])]
    cells = [cover([r[0] for r in part], target) for part, target in regions]
    print("Closed cells", cells, flush = True)
    print("Interpolated rows", sum(bool(r[-1]) for r in records), flush = True)
    groups = [("Four anchors", list(anchors(anchor_scores)))]
    for title, part in [("Middle heights", mid), ("Upper heights", high)]:
        group = [entry for row in part for entry in boxes(row)]
        groups.append((title, group))
    worst = 0
    with tempfile.TemporaryDirectory(dir = here) as directory:
        executable = Path(directory)/('poly.exe' if os.name == 'nt' else 'poly')
        env = dict(os.environ, TEMP = directory, TMP = directory, TMPDIR = directory)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3', '-C', 'overflow-checks=yes',
                        str(here/'poly.rs'), '-o', str(executable)], check = True, cwd = directory, env = env)
        for title, group in groups:
            peak = engine(executable, group)
            print(title, len(group)//2, "branches", sum(n for _, n in group), "pairs", peak, flush = True)
            if title == "Four anchors":
                assert peak*10**12 < 999998**2 * D**2
            worst = max(worst, peak)
    print("PASS: maximum squared-diameter bound", worst, "/", D**2)


if __name__ == '__main__':
    main()

