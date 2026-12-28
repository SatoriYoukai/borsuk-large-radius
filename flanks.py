"""Three families of diameter certificates at squared radius 0.3624.

Run python -I -B flanks.py [low|dual|high] with rustc on PATH.
The default is all three families, in that order. To reuse an engine,
pass run(lib=path) the shared library compiled from threshold.rs with
integer overflow checks. This module does not verify the middle table.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, permutations
import json
from math import ceil
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
# Isolated mode omits the script directory. Use the two sibling checkers.
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import threshold as th
import verify_four as four
from threshold import (DENOM, EDGES, I, N, aboveroot, belowroot, common_scale,
                       dot, falls, moments, parts, rats, root, upper)

assert th.HERE == four.HERE == HERE
assert DENOM == four.DENOM == 2**56 and th.UNIT == four.UNIT == 10**8
assert EDGES == ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


# Low heights. The first three records use the translated vertical axis.
# Mix the two objectives on the same sample BEFORE adding the correction.
def combined(S, L, U, W, prices):
    assert N == 6 and 0 < S < Q(3, 10) and 0 < U <= W <= 1
    tau = Q(3, 50)
    c = Q(1)
    root = belowroot(1-S)
    rem = 1-root
    inv = 1/root
    base, mix = [], []
    for j in range(N+1):
        if j:
            c *= Q(3-2*j, 2*j)
            rem -= abs(c)*S**j
            inv -= 2*j*abs(c)*S**(j-1)
        x = c*(S/4)**j/falls(N, j)
        base.append(x/(12*(1 if j else 4)))
        mix.append(base[-1])
        if j < N:
            mix.append(x*tau*S/(N-j))
    assert min(rem, inv) >= 0
    geom = [v*S**j/falls(N, j)
            for v, m in [(4-8*L, 3), (-4, 4)] for j in range(m+1)]
    sc, nums = common_scale(base+mix+geom+[U/N, W/N, S/falls(N, 2)])
    B = nums[:N+1]
    Z = nums[N+1:3*N+2]
    G = nums[3*N+2:-3]
    u0, w0, x0 = nums[-3:]
    assert len(prices) == 3
    size = 1+6*(U < S)+21*(W < S)
    for p in prices:
        assert len(p) == size and all(type(t) is int and t >= 0 for t in p)
    peaks = [None]*3
    for m, (cells, h, _) in zip(parts(7, N), moments(), strict=True):
        corr = [dot(h, G)]
        if U < S:
            corr.extend(m[k]*(u0-(m[k]-1)*x0) for k in range(6))
        if W < S:
            for i in range(3):
                corr.extend(m[k]*(w0-(m[i]+m[5-i]-int(k in (i, 5-i)))*x0)
                            for k in range(7))
        assert len(corr) == size
        for j, p in enumerate(prices):
            v = 3*dot(cells[j], B)+22*dot(cells[j+3], Z)
            y = v*10**7+25*dot(p, corr)
            if peaks[j] is None or y > peaks[j]:
                peaks[j] = y
    out = []
    for j, peak in enumerate(peaks, 1):
        err = aboveroot(Q(j*(4-j), 4))*(
            rem*(aboveroot(Q(1, 4))+Q(3, 25)*aboveroot(Q(3, 4))) + inv*S/4)
        err += aboveroot(Q(j*(4-j), 2))*tau*S*(rem+abs(c)*S**N)
        y = -Q(peak, 25*sc*10**7)-err
        z = y*(belowroot(2) if y >= 0 else aboveroot(2))
        out.append(Q((z*10**8)//1, 10**8))
    return tuple(out)


LOW_TARGET = [
    [4795000, 5050000, 35974900, 20000000, 100000000, 36250000],
    [5050000, 5150000, 35954000, 14000000, 14000000, 36250000],
    [5150000, 5300000, 35939000, 12500000, 12500000, 36250000],
]


def alternating(row, index):
    assert row[:6] == LOW_TARGET[index]
    a, b, L, U, W, u = rats(row[:6])
    p, prices, start, table = row[6:]
    assert type(start) is int and start in (0, 1)
    assert Q(1, 3) < L <= Q('.3623')-b*b and 0 < a < b <= Q('.053')
    S = 16*(Q(3, 8)-L)/(1-8*(Q(3, 8)-L))
    co = th.weak(S, S, L, (U, W), th.frozen(p))
    mixed = combined(S, L, U, W, prices)
    anchors = [(*r, 0, L-1) for r in (*co[0], mixed)]
    sides = [[(0, 0, 0, -sig*(a+b), a*a-u-Q('.61')*(b-a)), *anchors]
             for sig in (1, -1)]
    extra = (*co[1][1], 0, L-1)  # complementary central pairs only
    steps = [rats(step) for step in table]
    assert len(steps) == (10, 12, 10)[index] and all(len(t) == 20 for t in steps)
    assert steps[-1][19]+steps[-2][19] == 1
    peak = 0
    for i, step in enumerate(steps):
        s, w, c, _ = step[16:]
        assert s >= 0 and 0 <= 2*c <= w and (w > 0) == (i < len(steps)-2)
        # The penultimate step has zero width. The final step uses the
        # last positive-width failure in the opposite orientation.
        ref = i-1 if i < len(steps)-1 else i-3
        previous = steps[ref][17:] if i else None
        base = sides[(start+i) % 2]
        peak = max(peak, four.test(step, previous, base, extra))
    return peak


def low(item):
    i, row = item
    if i < 3:
        return alternating(row, i)
    # The two marked records use the original vertical axis.
    box, par, w, p, cut, sets = row
    ends = [4795000, 4920000, 5050000]
    assert all(type(t) is int for t in box+par)
    assert box == [36230000, 36250000, ends[i-3], ends[i-2], 0, 61000000]
    assert par == [20000000, 0, 35000000, 35000000]
    assert len(cut) == 4 and len(sets) == 2
    assert th.parameters(box)[6] < Q('.30')
    return th.width(row, 'matching')


def low_records(data):
    assert 4795000**2 < (36230000-36000000)*10**8
    A, D = data
    assert len(A) == 3 and len(D) == 2
    return list(enumerate(A+D))


# Middle heights with a large marked defect. Only heights and multipliers
# are reused. In particular, the old tag does not choose the new estimate.
def dual_source():
    data = json.loads((HERE/'threshold.json').read_text(encoding='ascii'))
    vectors = data['vectors']

    def decode(ref):
        if type(ref) is list:
            assert all(type(x) is int and x >= 0 for x in ref)
            return ref
        assert type(ref) is dict and set(ref) == {'v'}
        i = ref['v']
        assert type(i) is int and 0 <= i < len(vectors)
        n, h, *values = vectors[i]
        mask = int(h, 16)
        assert type(n) is int and 0 < n <= 56 and 0 <= mask < (1 << n)
        assert all(type(x) is int and x > 0 for x in values)
        out = [0]*n
        positions = (j for j in range(n) if (mask >> j) & 1)
        for j, x in zip(positions, values, strict=True):
            out[j] = x
        return out

    source = []
    for tag, row in data['lower_ends']:
        if tag == 'dual' or (tag == 'marked' and row[1][0] == 20000000
                            and row[0][2] < 8000000):
            old, _, w, p, _, _ = row
            a, b = old[2:4]
            assert type(a) is type(b) is int and 5050000 <= a < b <= 8000000
            source.append((a, b, [decode(x) for x in w],
                           [[decode(x) for x in prices] for prices in p]))
    assert len(source) == 34
    return source


def dual_records(data):
    source = dual_source()
    jobs = []
    for i, half, special, vec in data:
        assert type(i) is int and 0 <= i < len(source)
        assert type(half) is int and half in (0, 1, 2)
        assert type(special) is int and special in (0, 1)
        assert half in ((1, 2) if i == 31 else (0,))
        assert special == int(i in (5, 31))
        assert len(vec) == 58 and all(type(x) is int for x in vec)
        a, b, w, p = source[i]
        if half == 1:
            b = (a+b)//2
        elif half == 2:
            a = (a+b)//2
        box = [36240000, 36250000, a, b, 0, 61000000]
        jobs.append((i, box, w, p, special, vec))
    end = 5050000
    for a, b in sorted(job[1][2:4] for job in jobs):
        assert end == a < b
        end = b
    assert end == 8000000
    return jobs


def first_two(z, J):
    # The marked edge occupies ranks 1 and 2. Evaluate the three-way
    # minimum at endpoints and all interior intersections.
    l, u, a, b, m, H, S, n, N, L = z
    t = Q(1, 5)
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


def dual_rows(index, box, w, p, special):
    z = th.parameters(box)
    assert z is not None
    a, b, S = z[2], z[3], z[6]
    assert Q('.20') <= S < Q('.40')
    assert (S > Q('.35')) == (index in (29, 32, 33))
    if S <= Q('.35'):
        par = (Q('.20'), 0, Q('.35'), Q('.35'))
        F, e = th.constraints(box, par, w, p, 'matching')
        if special:
            v, c, d, t, q = F[0][9]
            F[0][9] = (v, max(c, -first_two(z, F[0][1][1])), d, t, q)
    else:
        assert not special
        par = (Q('.20'), 0, Q('.40'), Q('.40'))
        # 'concentration' calls reduced. Check that the old matching
        # cap leaves S and n unchanged before using this common routine.
        assert th.reduced(box, par[3]) == z
        F, e = th.constraints(box, par, w, p, 'concentration')
    assert len(F) == 6
    for C in F:
        assert len(C) == 10
        anchors = [C[i] for i in (1, 2, 3, 5, 6, 7, 8)]
        assert all(f[3] == a+b for f in anchors)
        C.extend((*(v/2 for v in f[:4]), Q(-1, 2)) for f in anchors)
    return F, e, z


def supports(F, y, z, sign):
    # Choose an endpoint using the unreflected coordinate at the point
    # of tangency. Only the resulting supporting plane is asserted valid.
    l, u, a, b = z[:4]
    h = a if y[-1]*sign >= 0 else b
    for k, f in enumerate(F):
        if k in (0, 4, 9):
            yield f
        elif k < 10:
            yield (*f[:3], 2*sign*h, l-1-(b-a)**2)
        else:
            yield (*f[:3], sign*h, Q(-1, 2)-(b-a)**2/4)


def dual_test(F, e, z, sign, theta, d, mode):
    bags = th.shapes(e, theta, d, mode)
    assert len(bags) == (6, 10)[mode]
    peak = count = 0
    for (i, k), (j, w) in combinations_with_replacement(bags, 2):
        V, W = bags[i, k], bags[j, w]
        for perm in permutations(range(4)):
            if mode and perm[k] != w:
                continue
            if {perm[x] for x in EDGES[i]} != set(EDGES[j]):
                continue
            count += 1
            pi = (I*5)(*perm, 4)
            idx = (I*2)()
            for _ in range(300):
                val = th.pair(V.n, V.V, W.n, W.V, pi, idx)
                assert val >= 0
                if val < DENOM:
                    peak = max(peak, val)
                    break
                # V and W may coincide. Fetch both points before updating.
                x, y = V.get(idx[0]), W.get(idx[1])
                left = V.refine(x, supports(F[i], x, z, sign))
                right = W.refine(y, supports(F[j], y, z, sign))
                if not (left or right):
                    raise ValueError(('strict diameter test failed', perm, val, x, y))
            else:
                raise ValueError('supporting plane iteration limit')
    assert count == (84, 60)[mode] and 0 < peak < DENOM
    return peak


def dual(job):
    index, box, w, p, special, vec = job
    F, e, z = dual_rows(index, box, w, p, special)
    peak = 0
    for sign, offset in ((1, 4), (-1, 31)):
        f, g = th.part(F, e, vec[:4], sign)
        theta = [vec[i:i+4] for i in range(offset, offset+24, 4)]
        d = rats(vec[offset+24:offset+27])
        for mode in (0, 1):
            peak = max(peak, dual_test(f, g, z, sign, theta, d, mode))
    return peak


# High heights. Keep the projection and the conditional estimates on
# different grids. The former uses rational arithmetic down to down().
D = 10**8


def down(x):
    return Q(x*10**8//1, 10**8)


@lru_cache(None)
def basis():
    pool = list(parts(7, N))
    pos = {m: i for i, m in enumerate(pool)}
    a = moments()
    out = []
    assert N == 6 and len(pool) == len(a) == 924
    for m, (cells, h, _) in zip(pool, a):
        ds = [m[i] for i in (2, 4, 5)]
        extras = [N-sum(ds), sum(x*(N-x) for x in ds)]
        trans = a[pos[tuple(m[k] for k in (0, 2, 1, 4, 3, 5, 6))]][0]
        bv = [v[::2] for v in cells[3:6]]
        tv = [v[1::2] for v in cells[3:6]]
        uv = [v[1::2] for v in trans[3:6]]
        # Under the transposition (34), f3 becomes f2-f3.
        uv[2] = [x-y for x, y in zip(uv[1], uv[2])]
        mp = []
        for k, mk in enumerate(m):
            v = list(m)
            if mk:
                v[k] -= 1
                v[6] += 1
            mp.append([mk*x for x in a[pos[tuple(v)]][1]])
        out.append((cells[2], h, extras, bv, tv, uv, mp))
    return out


def coeff(z, prices, t=Q(6, 100), d=Q(35, 1000)):
    """Second anchor row and conditional lower bounds for the first."""
    l, u, a, b, m, H, S, n, n0, L = z
    assert 0 <= t <= Q(1, 2) and 0 <= d <= Q(1, 2)
    v = Q(1)
    base = []
    mix = []
    low = belowroot(1-n)
    U = 1-low
    V = 1/low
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
    G = [x*S**j/falls(N, j) for x, k in [(4-8*L, 3), (-4, 4)] for j in range(k+1)]
    G2 = [x*S**j/falls(N, j+1) for x, k in [(4-8*L, 3), (-4, 4)] for j in range(k+1)]
    sc, A = common_scale(base + [x*t for x in mix] + [x*d for x in mix]
                         + G + G2 + [S/N, S/falls(N, 2)])
    B = A[:7]
    T = A[7:13]
    D = A[13:19]
    g = A[19:28]
    g2 = A[28:37]
    E = A[37:]
    assert len(E) == 2
    c13 = []
    cost = []
    mult = []
    for c, h, ex, bv, tv, uv, mp in basis():
        c13.append((dot(c, B), dot(h, g), ex[0]*E[0], ex[1]*E[1]))
        cost.append([dot(b1, B)+dot(t1, T)+dot(d1, D) for b1, t1, d1 in zip(bv, tv, uv)])
        mult.append([dot(x, g2) for x in mp])
    assert len(prices) == 3 and all(len(p) == 7 and all(type(i) is int and i >= 0 for i in p)
                                    for p in prices)
    c2 = []
    for j, p in enumerate(prices, 1):
        hi = max(x[j-1]*10**7+dot(y, p) for x, y in zip(cost, mult))
        err = aboveroot(Q(j*(4-j), 4))*(U/2+V*n/4+aboveroot(2)*max(t, d)*S*(U+abs(v)*n**N))
        q = -Q(hi, sc*10**7)-err
        c2.append(down(q*(belowroot(2) if q >= 0 else aboveroot(2))))
    err = aboveroot(Q(3, 4))*(U*aboveroot(Q(3, 4))+V*n/4)
    lines = []
    for A, B, H0 in [(17, 8, 46), (2, 28, int(25+145*S)), (17, 8, 0), (0, 25, 0)]:
        aa = down(S*Q(A, 100))
        bb = down(S*Q(B, 100))
        # Subtract the corrections for S-R and R-sum(tau_i**2)/S.
        den, weights = common_scale([Q(1), Q(H0, 1000)/belowroot(2),
                                     aa/belowroot(2), bb/belowroot(2)])
        peak = max(dot(x, weights) for x in c13)
        q = -Q(peak, sc*den)-err
        assert q > 0
        lines.append((down(q*belowroot(2)), aa, bb))
    return c2, lines


def lo(v):
    return v*D//1


def hi(v):
    return ceil(v*D)


def hh(x):
    # Divide a product in grid units by D, rounding towards +infinity.
    return -(-x//D)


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
        assert k0+S/4+J*S*S < 3/(4*upper(1+S))
        k0 = 2*k0-c*16*(Q(3, 8)-u+a*a)
        c = 0
        lines = []
    assert 3/(4*upper(1+S)) > Q(55, 100)
    assert all(lo(t) == t*D for t in (S, co, k)) and k >= 0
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


def check(par, lines, ts, target, maxdepth=10):
    """Check the coefficient bound on closed (R, xi) rectangles."""
    k0, c, J, S, C, k = par
    assert 0 < S < D and C > 0 and k0 > 0 and J > 0 and c >= 0
    second = not lines
    nodes = 0

    def visit(r, R, x, X, depth):
        nonlocal nodes
        nodes += 1
        if not second:
            x = max(x, r//3)
            X = min(R, X)
        if x > X:
            return True
        Y = min(X, R-x)
        A = D-R+(D-S)*(x*x+(max(0, r-X)**2//2))//(D*D)
        if second:
            A = (D-S)*3*D*D//(3*D*D-S*S)
        # U is an upper bound in units of D^(-2). L rounds down.
        U = min(R*X, X*X+(R-x)**2)
        L = C if second else max(C, *[c0+(aa*(S-R)+bb*max(0, r+(-U)//S))//D
                                     for c0, aa, bb in lines])
        assert 0 < L

        def cap(v, p):
            return hh((v+L)*p)-L-k*(L-C)//D

        b0 = k0-c*r//D
        assert b0 > 0 and A > 0 and 0 <= Y <= X <= S

        def beta(e, t):
            return b0+e+max(0, hh((D//4+c+hh(J*t)-e*A//D)*t))

        pairs = [(e, beta(e, X), beta(e, Y))
                 for e in (0, 12000000, 17000000, 20000000, 25000000,
                           32000000, 42000000, 55000000, 72000000)]
        for (ds, d0, u0, p0, v0), (_, d1, u1, p1, v1) in zip(ts, ts[1:]):
            if d1 < x or cap(v0, p0) <= target:
                continue
            g = max(0, d0-X-hh((D+d0)*(S-x)))

            def bound(d, u, p, e, b1, b2):
                assert b1 >= b2 >= e >= 0
                a = b1*d-(b1-b2)*x
                f = b2*d+(b1-b2)*hh((D+d)*(S-x))
                h = b1*d-(b1-max(e, -(-b2*D//(D+g))))*x
                y = hh((max(f, h) if g else a)-e*u)
                return cap(hh(141421357*max(0, y)), p)

            if not second:
                # Alternative using the pairwise lower bound P.
                P = max(0, (ds*D-(D+ds)*S+min(0, ds-D)*(S-r))//(D+S-r))
                rho = P*D//(hh(d1*(D+P))+X)

                def alt(e):
                    b = b0+e+max(0, hh((D//4+c+hh(J*X)-e*A//D-(b0+e)*rho//D)*X))
                    return all(cap(hh(141421357*max(0, hh(b*d-e*u))), p) <= target
                               for d, u, p in ((d0, u0, p0), (d1, u1, p1)))

                if P and alt(max(0, min(55000000, ((D//4+c)*D+J*X-rho*b0)//(A+rho)))):
                    continue
            # One choice of e must work at both ends of this T interval.
            if not any(bound(d0, u0, p0, *p) <= target and bound(d1, u1, p1, *p) <= target
                       for p in pairs):
                break
        else:
            return True
        if depth >= maxdepth:
            return False
        t = (r+R)//2
        w = (x+X)//2
        if second:
            return visit(r, R, x, w, depth+1) and visit(r, R, w, X, depth+1)
        return all(visit(i, j, v, z, depth+1)
                   for i, j in ((r, t), (t, R)) for v, z in ((x, w), (w, X)))

    return visit(S if second else 0, S, 0, S, 0), nodes


def high(row):
    box, w, p, eff, theta = row
    assert len(w) == 9 and all(len(r) == 29 and all(type(v) is int and v >= 0 for v in r)
                               for r in w)
    assert len(eff) == 2 and len(theta) == 4 and all(type(v) is int for v in eff+theta)
    z = th.parameters(box)
    assert z is not None
    f, e = th.build(box, w)
    f.append(th.concentration(f, z))
    if box[2] < 8200000:
        k = Q(23, 20)
        c2, lines = coeff(z, p, t=Q(5, 100), d=Q(4, 100))
    else:
        k = Q(6, 5)
        c2, lines = coeff(z, p)
    f.append((*c2, *f[1][3:]))
    for j in (1, 2):
        ok, _ = check(*setup(z, f[1][j], k, lines, j == 1), eff[j-1])
        assert ok, (box, j, eff)
    # Only the mixture is valid. Never append aux on its own.
    aux = (f[5][0], -Q(eff[0], D), -Q(eff[1], D), *f[5][3:])
    f.append(tuple((x+k*y)/(1+k) for x, y in zip(aux, f[1], strict=True)))
    return th.simple(f, e, theta)


def high_records(data):
    end = 8000000
    for box, *_ in data:
        assert len(box) == 6 and all(type(v) is int for v in box)
        assert box[:2] == [36200000, 36250000] and box[4:] == [0, 61000000]
        assert end == box[2] < box[3]
        end = box[3]
    assert end == 13220000
    return data


# Regression checks come after the strict test for each individual row.
FAMILIES = {
    'low': (low_records, low, 5, 72057539883028108),
    'dual': (dual_records, dual, 35, 72057576805174480),
    'high': (high_records, high, 69, 72057466427633036),
}


def load_engine(path):
    th.load_engine(path)
    four.load_engine(path)


def replay(lib, workers, section):
    data = json.loads((HERE/'flanks.json').read_text(encoding='ascii'))
    assert set(data) == set(FAMILIES)
    names = FAMILIES if section == 'all' else [section]
    maxima = {}
    # Worker exit releases the library before temporary-directory cleanup.
    with ProcessPoolExecutor(max_workers=workers, initializer=load_engine,
                             initargs=(lib,)) as pool:
        for name in names:
            prepare, verify, count, expected = FAMILIES[name]
            jobs = prepare(data[name])
            assert len(jobs) == count
            values = []
            for i, value in enumerate(pool.map(verify, jobs)):
                assert type(value) is int and 0 < value < DENOM, (name, i, value)
                values.append(value)
            assert len(values) == count
            peak = max(values)
            assert peak == expected, (name, peak, expected)
            print('PASS', name, count, 'rows max numerator', peak,
                  'denominator', DENOM, flush=True)
            maxima[name] = peak
    return maxima


def run(lib=None, workers=1, section='all'):
    """Verify selected records and return peak numerators keyed by family."""
    assert type(workers) is int and workers >= 1
    assert section == 'all' or section in FAMILIES
    if lib is not None:
        return replay(Path(lib).resolve(strict=True), workers, section)
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        path = Path(directory)/('threshold.dll' if os.name == 'nt' else 'threshold.so')
        env = dict(os.environ, TEMP=directory, TMP=directory, TMPDIR=directory)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', str(path)],
                       check=True, cwd=directory, env=env)
        return replay(path, workers, section)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('section', nargs='?', choices=('all', *FAMILIES), default='all')
    parser.add_argument('--workers', type=int, default=1, help='number of worker processes')
    parser.add_argument('--lib', type=Path, help='precompiled threshold.rs with overflow checks')
    args = parser.parse_args()
    run(lib=args.lib, workers=args.workers, section=args.section)


if __name__ == '__main__':
    main()
