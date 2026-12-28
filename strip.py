"""A second middle strip. Use advance.py as the entry point.

For 52 records a joint bound uses the last two anchor balls together.
The earlier threshold and middle programs are used without changes.
Heights, caps and thresholds in strip.json use units of 10^-8.
The optional multiplier vectors use units of 10^-7.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit('Keep assertions enabled.')
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import threshold as base
from middle import ShiftedBlock, compare, outside

D = 10**8
LO, HI = 36230000, 36240000
COUNT, EXPECT = 289, 72057588122800800
LIMIT = 15000000
TARGET = ((5050000, 14000000), (5200000, 13500000), (5400000, 13000000),
          (5600000, 12500000), (6000000, 12000000), (6450000, 11000000))
assert base.UNIT == D and base.DENOM == 2**56 and base.N == 6


def cover(records):
    """Each condition is a closed constraint on h, p, x and y."""
    heights = {a for a, _ in TARGET} | {7600000}
    for a, b, P, W, E, J, U in records:
        assert 5050000 <= a < b <= 7600000
        assert E > 0 and 0 <= J <= E <= U <= LIMIT and 0 < P <= W
        assert max(E+J, P) <= min(W, 2*U)
        heights.update((a, b))
    count = 0
    for a, b in pairwise(sorted(heights)):
        low = min(p for h, p in TARGET if h <= a)
        high = 2*LIMIT
        cuts = {low, high}
        active = []
        for l, r, P, W, E, J, U in records:
            if l <= a and b <= r:
                cap = min(W, U) if U < LIMIT else W
                active.append((P, cap, E, J))
                cuts.update(z for z in (P, cap) if low < z < high)
        for L, H in pairwise(sorted(cuts)):
            count += 1
            y = max(0, L-LIMIT)
            intervals = sorted((J, L-E) for P, cap, E, J in active
                               if P <= L and H <= cap and E+J <= L)
            for start, end in intervals:
                if start <= y:
                    y = max(y, end)
            assert 2*y >= L, (a, b, L, H, y)
    assert len(heights) == 38 and count == 233
    return count


def inputs():
    source = base.read_data()['lower_layers']
    data = json.loads((HERE/'strip.json').read_text(encoding='ascii'))
    assert len(source) == 436 and len(data) == COUNT
    jobs, restrictions = [], []
    for row in data:
        assert len(row) in (33, 34) and all(type(t) is int for t in row[:33])
        i, a, b, P, W, E, J, n, step, *angles = row[:33]
        assert 0 <= i < len(source) and n in (1, 3, 5, 7, 9) and step > 0
        _, par, _, w, p, s, _, _, modes, *_ = source[i]
        assert len(par) == 7 and par[4] == 0 and type(modes) is list
        U = min(par[2], LIMIT)
        restrictions.append((a, b, P, W, E, J, U))
        theta = [angles[j:j+4] for j in range(0, 24, 4)]
        h, G = Q(a, D), 1-2*Q(LO, D)
        eps = 140 if a < 5500000 else 145 if a < 6000000 else 150
        C = G/2 + h*h/(G+2*h*h)
        assert 0 < C < Q(1, 5)
        gate = h*(1/C - 1 + Q(eps, 1000))
        bottom = (D*gate)//1
        assert 0 < Q(bottom, D) <= gate < Q(bottom+1, D) and gate**2 < Q(LO, D)
        box = [LO, HI, a, b, bottom, 61000000]
        extra = row[33] if len(row) == 34 else None
        if len(row) == 34:
            assert isinstance(extra, list) and len(extra) == 6 and W <= 20000000
        jobs.append((box, [E, J, U, W, *par[4:]], theta, w, p, s, n, step,
                     modes, P, extra))
    assert sum(job[-1] is not None for job in jobs) == 52
    print('strip', cover(restrictions), 'closed matching strips', flush=True)
    return jobs


def joint(z, par, P):
    """Certified means for aligned and crossing positions of the marked edge."""
    l, u, a, b, _, _, S, n, _, L = z
    E, J, U, W0 = par
    assert 0 < n <= S <= Q(2, 5) and (l, u) == (Q(LO, D), Q(HI, D))
    W = min(S, W0)
    low = 16*(Q(3, 8)-u+a*a)
    start = max(P, E+J, low/3)
    assert 0 < start <= W and 0 <= J <= E <= U

    aligned = []
    for j in range(12):
        i = start+(W-start)*j/12
        k = start+(W-start)*(j+1)/12
        cap = base.paircap(S, k, L)
        r = max(0, cap-i)
        v = min(k, r)
        loss = (v*v+(r-v)**2)/(16*(1-S))
        aligned.append(base.root(1+i-cap/2-loss))

    V = max(-W, -S/2, low/2-2*W)
    d = min(U, W-2*J)
    assert d >= 0
    penalty = 1/(base.root(1-S)+base.root(1+V))**2
    assert penalty <= 1/(1+S)
    delta = max(0, 2*E-W)
    cross = base.root(max(1+V-(W**2+d**2)*penalty/4,
                          1+low/2-2*W+(1/(1+S)-penalty)*delta**2/4))
    return min(aligned)/base.upper(2), cross/base.upper(2)


def grid(z, par, faces, P, n, step, witness):
    out = base.grid(z, par, faces, P, n, step, base.frozen(witness))
    aligned, cross = joint(z, par, P)
    for i in range(6):
        mid = cross
        if i in (0, 5):
            mid = aligned + (faces[i][6][1]-faces[5-i][6][1])/2
        for j in range(1, n+1):
            index = i+6*j
            a, b, c = out[index]
            threshold = mid+Q(step*(2*j-1-n), 2*D)
            inc = max(Q(0), threshold-b)
            out[index] = (a+inc/2, b+inc, c+inc/2)
    return out


def eta_bound(S, n, L, par, prices, P):
    """Lower bounds for D3 + alpha/2, one for each marked position."""
    S, n, L, E, J, U, W = map(Q, (S, n, L, *par))
    assert 0 < n <= S <= Q(2, 5) and Q(1, 3) < L <= Q(3, 8)
    assert 0 <= J <= E <= U and 0 < E <= E+J <= S and 0 < P <= W <= Q(1, 5)
    assert len(prices) == 6
    # N is the number of draws. It is independent of the number of levels.
    N = 6
    lower = max(1-n, base.belowroot(1-n))
    u, v = 1-lower, 1/lower
    terms, mix = [], []
    coeff = Q(1)
    for j in range(N+1):
        if j:
            coeff *= Q(3-2*j, 2*j)
            u -= abs(coeff)*n**j
            v -= 2*j*abs(coeff)*n**(j-1)
        x = coeff*(S/4)**j/base.falls(N, j)
        terms.append(x/(12 if j else 48))
        # Only the common integer scale uses these additional denominators.
        mix.append(terms[-1])
        if j < N:
            mix.append(x*Q(3, 50)*S/(N-j))
    assert u >= 0 and v >= 0
    det = [t*S**j/base.falls(N, j)
           for t, degree in [(4-8*L, 3), (-4, 4)] for j in range(degree+1)]
    numbers = terms + mix + det + [E/N, J/N, U/N, W/N, S/base.falls(N, 2)]
    sc, integers = base.common_scale(numbers)
    assert all(x*sc == y for x, y in zip(numbers, integers, strict=True))
    b = integers[:7]
    geom = integers[20:29]
    e0, j0, u0, w0, x0 = integers[29:]
    vals = []
    for cells, h, _ in base.moments():
        val = (2*base.dot(cells[5][::2], b) - 2*base.dot(cells[4][::2], b)
               + base.dot(cells[1], b))
        vals.append((val, base.dot(h, geom)))
    samples = list(base.parts(7, N))
    assert len(samples) == len(vals) == 924
    err = base.aboveroot(Q(3, 4))*(u*base.aboveroot(Q(3, 4))+v*n/4)
    results = []
    for i, group in enumerate(prices):
        assert len(group) == 1 and all(type(q) is int and q >= 0 for q in group[0])
        weights = [(k, q) for k, q in enumerate(group[0]) if q]
        peak = None
        for m, (val, h) in zip(samples, vals):
            lines = [h]
            for edge, bound in ((i, e0), (5-i, j0)):
                if bound > 0:
                    lines.extend(m[k]*((m[edge]-int(k == edge))*x0-bound) for k in range(7))
            if U < S:
                lines.extend(m[k]*(u0-(m[k]-1)*x0) for k in range(6))
            if W < S:
                for a in range(3):
                    lines.extend(m[k]*(w0-(m[a]+m[5-a]-int(k in (a, 5-a)))*x0)
                                 for k in range(7))
            for a in range(3):
                if i not in (a, 5-a):
                    lines.extend(m[k]*((m[i]+m[5-i]-int(k in (i, 5-i)))
                                       -(m[a]+m[5-a]-int(k in (a, 5-a))))*x0
                                 for k in range(7))
            # Round the subtracted term down. This enlarges the upper bound.
            lines.extend(m[k]*((m[i]+m[5-i]-int(k in (i, 5-i)))*x0 - (P*sc//N))
                         for k in range(7))
            lines.extend(m[k]*(m[i]-m[5-i]-int(k == i)+int(k == 5-i))*x0
                         for k in range(7))
            assert len(lines) == len(group[0])
            total = val*10**7 + sum(q*lines[k] for k, q in weights)
            peak = total if peak is None else max(peak, total)
        q = -Q(peak, 2*sc*10**7)-2*err
        t = q*(base.belowroot(2) if q >= 0 else base.aboveroot(2))
        results.append(Q((D*t)//1, D))
    return results


def central(f, extra, theta, coef, n, width, H):
    blocks = {}
    for i, rows in enumerate(f):
        a, b, c, z = base.rats(theta[i])
        linear = [*extra, (a, b, c, -1, z)]
        for k in range(n+1):
            index = i+6*k
            test = rows if not k else [*rows, (*coef[index], *rows[1][3:])]
            if k and H is not None:
                x, t, _ = coef[index]
                for tau in (Q(2, 100), Q(4, 100), Q(6, 100)):
                    height = t-tau*tau/4
                    test.append((x-Q(2, 100), height, height/2+H[i]+tau/2, *rows[1][3:]))
            blocks[index] = (ShiftedBlock(linear, width), test)
    count = peak = 0
    for key, (A, r) in blocks.items():
        for other, (B, s) in blocks.items():
            if key < other or key//6 + other//6 not in (0, n):
                continue
            size, top = compare(A, B, key % 6, other % 6, r, s, layers=(key >= 6))
            count += size
            peak = max(peak, top)
    return count, peak


def replay(row):
    box, par, theta, w, p, s, n, step, modes, P, price = row
    pr = base.rats(par[:4])
    z = base.reduced(box, pr[3])
    l, _, a, b, m, H, S = z[:7]
    assert 0 < a < b and 0 < m <= H and m*m <= z[1]
    assert 0 < z[7] <= S <= Q(7, 20)
    kind = 'matching'
    f, extra = base.constraints(box, pr, w, p, kind, modes)
    assert len(f) == 6
    for rows in f:
        assert len(rows) == 10
        for i in (1, 2, 3, 5, 6, 7, 8):
            rows[i] = (*rows[i][:3], 2*a, l-1+a*a-b*b)
        x, y, zeta = rows[5][:3]
        rows.append((x/2, y/2, zeta/2, a, (a*a-b*b-1)/2))
        assert all(type(x) in (int, Q) for line in rows for x in line)
    coef = grid(z, pr, f, Q(P, D), n, step, s)
    bounds = None if price is None else eta_bound(S, z[7], z[-1], pr, price, Q(P, D))
    nc, center = central(f, extra, theta, coef, n, b-a, bounds)
    no, outer = outside(f, extra, theta, base.rats(par[4:]), b-a)
    assert nc == 82+12*n and no == 60
    assert all(type(x) is int and 0 < x < base.DENOM for x in (center, outer))
    return nc, no, max(center, outer)


def run(lib, workers=1, sample=False):
    jobs = inputs()
    if sample:
        jobs = [jobs[i] for i in (0, 126)]
        assert jobs[0][-1] is None and jobs[1][-1] is not None
    assert 1 <= workers <= 8
    peak = nc = no = 0
    with ProcessPoolExecutor(max_workers=workers, initializer=base.load_engine,
                             initargs=(lib,)) as pool:
        for i, (a, b, top) in enumerate(pool.map(replay, jobs), 1):
            nc += a
            no += b
            peak = max(peak, top)
            if i % 25 == 0:
                print('strip', i, 'of', len(jobs), 'running maximum', peak, flush=True)
    assert i == len(jobs)
    if sample:
        print('SAMPLE strip', i, 'rows peak', peak, flush=True)
    else:
        assert i == COUNT and (nc, no) == (38590, 17340)
        print('PASS strip', i, 'rows peak', peak, 'denominator', base.DENOM,
              'comparisons', nc, no, flush=True)
        assert peak == EXPECT
    return peak

