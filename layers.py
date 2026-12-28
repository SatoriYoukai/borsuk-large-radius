"""Exact certificates for two families of complementary projection levels.

Call run(lib, workers, sample=False) with the overflow-checked threshold.rs
library. Input record scales and field order are given in the manuscript.
The return value is the pair of peak integer numerators in file order.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import permutations
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import threshold as th
import flanks as fl
from threshold import (Block, DENOM, N, UNIT, aboveroot, belowroot, common_scale,
                       dot, falls, moments, parts, rats, root, upper)

assert HERE == th.HERE == fl.HERE and UNIT == fl.D == 10**8
assert N == 6 and DENOM == 2**56

# Squared-radius endpoints, height endpoints, edge and matching caps.
# The overlapping [.058,.060] and [.058,.061] records have different caps.
TARGET = [
    [36200000, 36240000, 4472000, 4700000, 15000000, 100000000],
    [36200000, 36240000, 4700000, 4900000, 15000000, 100000000],
    [36200000, 36240000, 4900000, 5050000, 15000000, 100000000],
    [36200000, 36240000, 5050000, 5200000, 14000000, 14000000],
    [36200000, 36240000, 5200000, 5400000, 13500000, 13500000],
    [36200000, 36240000, 5400000, 5600000, 13000000, 13000000],
    [36200000, 36240000, 5600000, 5800000, 12500000, 12500000],
    [36200000, 36240000, 5800000, 6000000, 12500000, 12500000],
    [36200000, 36240000, 5800000, 6100000, 12000000, 12000000],
    [36200000, 36240000, 6100000, 6450000, 12000000, 12000000],
    [36200000, 36240000, 6450000, 6800000, 11000000, 11000000],
    [36200000, 36240000, 6800000, 7200000, 11000000, 11000000],
    [36200000, 36240000, 7200000, 7600000, 11000000, 11000000],
    [36200000, 36240000, 7600000, 8000000, 11000000, 11000000],
]


def matrix(price, n, width):
    assert len(price) == n and all(len(row) == width and
                                   all(type(x) is int and x >= 0 for x in row)
                                   for row in price)


def records():
    """Validate both full covers before selecting any sample."""
    data = json.loads((HERE/'layers.json').read_text(encoding='ascii'))
    assert set(data) == {'layers_low', 'layers_high'}
    low, high = data['layers_low'], data['layers_high']
    assert len(low) == len(TARGET) == 14 and len(high) == 24
    # Below the first endpoint the retained squared radius exceeds .360.
    assert 4472000**2 < (36200000-36000000)*UNIT
    for i, (row, goal) in enumerate(zip(low, TARGET, strict=True)):
        box, par, w, p, mp, diff, levels, gap, start, table = row
        assert len(box) == 6 and len(par) == 2 and box[:4]+par == goal
        assert all(type(t) is int for t in box+par+[levels, gap, start])
        assert levels > 0 and gap > 0 and start in (0, 1)
        l, u, a, b, m0, H = rats(box)
        assert Q('.04472') <= a < b <= Q('.08') and H == Q('.61')
        if i < 3:
            assert m0 == 0
        else:
            G = 1-2*l
            C = G/2 + a*a/(G+2*a*a)
            assert a >= Q('.0505') and 0 < C < Q('.2')
            assert 0 <= m0 <= a*(1/C-1)+Q('.13')*a
        width = 7 if i < 3 else 28
        matrix(w, 9, 29)
        assert len(p) == 2
        for price in p:
            matrix(price, 9, width)
        matrix(mp, 3, width)
        matrix(diff, 2, width)
        assert len(table) >= 4 and all(len(step) == 20 for step in table)
        assert table[-1][19]+table[-2][19] == UNIT
        for j, step in enumerate(table):
            assert all(type(t) is int for t in step)
            rho, tilt, c, _ = step[16:]
            assert rho >= 0 and 0 <= 2*c <= tilt
            assert (tilt > 0) == (j < len(table)-2)
    end = 7600000
    for box, w, p, eff, pr, theta, step, levels in high:
        assert len(box) == 6 and all(type(t) is int for t in box)
        assert box[:2] == [36200000, 36250000] and box[4:] == [0, 61000000]
        assert end == box[2] < box[3]
        end = box[3]
        matrix(w, 9, 29)
        matrix(p, 3, 7)
        matrix(pr, 6, 13)
        assert len(eff) == 2 and len(theta) == 4
        assert all(type(t) is int for t in eff+theta+[step, levels])
        assert step > 0 and levels > 0
    assert end == 8000000
    return low, high


# Mix the two objectives on the same sample BEFORE adding the correction.
def horizontal(S, L, U, W, prices, differences):
    assert N == 6 and 0 < S <= Q(7, 20) and 0 < U <= W <= 1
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
    assert len(prices) == 3 and len(differences) == 2
    size = 1+6*(U < S)+21*(W < S)
    for p in prices+differences:
        assert len(p) == size and all(type(t) is int and t >= 0 for t in p)
    peaks = [None]*3
    delta = [None]*2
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
        # Untilted two-anchor row, on 2*f_j - f_2 for j = 1 and 3.
        c1, c2, c3 = [dot(cells[j][::2], B) for j in (3, 4, 5)]
        for j, (value, p) in enumerate(zip((c1, c3), differences, strict=True)):
            y = (2*value-c2)*10**7 + 2*dot(p, corr)
            if delta[j] is None or y > delta[j]:
                delta[j] = y
    out = []
    for j, peak in enumerate(peaks, 1):
        err = aboveroot(Q(j*(4-j), 4))*(
            rem*(aboveroot(Q(1, 4))+Q(3, 25)*aboveroot(Q(3, 4))) + inv*S/4)
        err += aboveroot(Q(j*(4-j), 2))*tau*S*(rem+abs(c)*S**N)
        y = -Q(peak, 25*sc*10**7)-err
        z = y*(belowroot(2) if y >= 0 else aboveroot(2))
        out.append(Q((z*10**8)//1, 10**8))
    diff = []
    for peak in delta:
        err = aboveroot(Q(1, 2))*(rem/2+inv*S/4)
        y = -Q(peak, 2*sc*10**7)-err
        diff.append(fl.down(y*(belowroot(2) if y >= 0 else aboveroot(2))))
    return tuple(out), tuple(diff)


def alternating(start, table, sides, extra):
    """Include reversed witnesses, peripheral recolouring and central levels."""
    steps = list(map(rats, table))
    nlay = len(extra)
    peak = 0
    for i, step in enumerate(steps):
        base = sides[(start+i) % 2]
        rho, w1, c1, D1 = step[16:]
        if i:
            ref = i-1 if i < len(steps)-1 else i-3
            w, c, D = steps[ref][17:]
        F = [base]+[base+[r] for r in extra]
        for outer in (0, 1):
            blocks = {}
            for j in range(4 if i else 1):
                A, B, C, E = step[4*j:4*j+4]
                rows = [tuple(t*(-1)**outer for t in (A, B, C, -1, E))]
                if i:
                    rows.extend(th.clip(j, w, D, c))
                rows.append((0, c1, w1, -1, -D1))
                if i and outer and j == 1:
                    blocks[j, 1] = Block(rows+[(1, -rho, 0, 0, 0)])
                    rows.append((-1, rho, 0, 0, 0))
                blocks[j, 0] = Block(rows)
                if not outer:
                    for k in range(1, nlay+1):
                        blocks[j+4*k, 0] = Block(rows)
            # Key (witness rank + four times the level, selected rank).
            for x, P in blocks.items():
                ac, i0 = x
                for y, R in blocks.items():
                    bc, j0 = y
                    if x > y or ac//4+bc//4 not in (0, nlay):
                        continue
                    for pm in permutations(range(4)):
                        if outer and pm[i0] != j0:
                            continue
                        if i and pm[ac % 4] != bc % 4:
                            continue
                        if not outer and (min(pm[:2]) >= 2) != (bc >= 4):
                            continue
                        val = th.compare(P, R, pm, F[ac//4], F[bc//4])
                        peak = max(peak, val)
    return peak


def low(row):
    box, par, w, p, mp, diff, levels, gap, start, table = row
    U, W = rats(par)
    z = th.reduced(box, W)
    l, u, a, b, m, H, S, n, _, L = z
    assert 0 < U <= Q('.20') and U <= W <= 1
    assert n == S and 0 < S <= Q('.35')

    # The original anchor coefficients use the unreduced parameters.
    # The new projections and interpolations use the matching cap.
    f, _ = th.build(box, w)
    co = [r[:3] for r in f[1:4]]
    assert co[0][0] >= f[4][0] and min(co[0][1:]) >= 0
    weak, strong = th.weak(S, n, L, (U, W), th.frozen(p))
    y2, y3 = th.fifth(*z, co)
    if W <= S:
        y2 = min(y2, th.balance(z, co, W, 2))
        y3 = min(y3, th.balance(z, co, W, 3))
    y3 = min(y3, th.limited(z, co, min(S, U)))
    joint = (f[4][0], -y2, -y3, -2*m, l-1)
    assert joint[3] <= 0 and f[4][3] <= 0
    more = [(*r[:3], r[3]-a-b, r[4]-r[3]*a+a*a-(b-a)*Q('.8'))
            for r in (joint, f[4])]
    mixed, (A, C) = horizontal(S, L, U, W, mp, diff)
    anchor = [(*r, 0, L-1) for r in (*weak, mixed)]
    sides = []
    for sig in (1, -1):
        ball = (0, 0, 0, -sig*(a+b), a*a-u-Q('.61')*(b-a))
        sides.append([ball, *anchor]+[(*r[:3], sig*r[3], r[4]) for r in more])

    mid = strong[1][1]
    if W <= S:
        s0 = 16*(Q(3, 8)-u+a*a)
        assert 0 < s0 <= S and 1+s0/2-2*W > 0
        mid = max(mid, root(1+s0/2-2*W)/upper(2))
    extra = []
    for j in range(1, levels+1):
        v = mid+Q(gap*(2*j-1-levels), 2*UNIT)
        extra.append((v/2+A, v, v/2+C, 0, L-1))
    return alternating(start, table, sides, extra)


def more(z, prices):
    """Three last-anchor bounds and three tilted two-anchor bounds."""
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
    sc, A = common_scale(base+[x*t for x in mix]+G2+[Q(15, 100*N), S/falls(N, 2)])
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
            U/2+V*n/4+aboveroot(2)*t*S*(U+abs(v)*n**N))
        q = -Q(hi, 2*sc*10**7)-err
        out.append(fl.down(q*(belowroot(2) if q >= 0 else aboveroot(2))))
    return out


def central(f, e, A, theta, step, levels):
    a, b, c, z = rats(theta)
    blocks = [Block([*e, (a, b, c, -1, z)]) for _ in range(levels+1)]
    F = [f]
    for j in range(1, levels+1):
        t = A[4]+Q(step*(2*j-1-levels), 2*UNIT)
        F.append([*f, (A[3], t, A[5], *f[1][3:])])
    peak = th.compare(blocks[0], blocks[0], (3, 1, 2, 0), f, f)
    for i in range(levels//2+1):
        j = levels-i
        value = th.compare(blocks[i], blocks[j], (3, 2, 1, 0), F[i], F[j])
        peak = max(peak, value)
    return peak


def high(row):
    box, w, p, eff, pr, theta, step, levels = row
    z = th.parameters(box)
    assert z is not None
    f, e = th.build(box, w)
    # Keep the first interpolation with the original row. Recheck the
    # conditional interpolation after replacing the last-anchor coefficients.
    f.append(th.concentration(f, z))
    k = Q(23, 20)
    c2, lines = fl.coeff(z, p, t=Q('.05'), d=Q('.04'))
    f.append((*c2, *f[1][3:]))
    A = more(z, pr)
    assert min(A[:3]) > 0
    f[1] = (*A[:3], *f[1][3:])
    for j in (1, 2):
        ok, _ = fl.check(*fl.setup(z, f[1][j], k, lines, j == 1), eff[j-1])
        assert ok, (box, j, eff)
    aux = (f[5][0], -Q(eff[0], UNIT), -Q(eff[1], UNIT), *f[5][3:])
    f.append(tuple((x+k*y)/(1+k) for x, y in zip(aux, f[1], strict=True)))
    a, b, c, d = rats(theta)
    outer = Block([*e, (-a, -b, -c, 1, -d)])
    results = (th.compare(outer, outer, (0, 3, 2, 1), f, f),
               central(f, e, A, theta, step, levels))
    assert all(type(v) is int and 0 < v < DENOM for v in results)
    return max(results)


def run(lib, workers, sample=False):
    """Check both covers. Optionally test only one diameter record per family."""
    assert type(workers) is int and workers > 0 and type(sample) is bool
    lower, upper_rows = records()
    groups = (('layers_low', low, lower, 3, 72057490060995900),
              ('layers_high', high, upper_rows, 0, 72057574116637020))
    peaks = []
    with ProcessPoolExecutor(max_workers=workers, initializer=th.load_engine,
                             initargs=(Path(lib).resolve(strict=True),)) as pool:
        for name, check, rows, index, expected in groups:
            jobs = [rows[index]] if sample else rows
            values = list(pool.map(check, jobs))
            assert len(values) == len(jobs)
            assert all(type(v) is int and 0 < v < DENOM for v in values)
            peak = max(values)
            if not sample:
                assert peak == expected, (name, peak, expected)
            print('SAMPLE' if sample else 'PASS', name, len(values), 'rows max numerator',
                  peak, 'denominator', DENOM, flush=True)
            peaks.append(peak)
    return tuple(peaks)
