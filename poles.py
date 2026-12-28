"""Exact two-pole and three-sector certificate.

Run python -I -B poles.py or call run() after threshold.load_engine(path).
Only the clipping routine is needed from threshold.rs. The horizontal
coordinates and the error bound for distances here are specific to poles.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import ceil
from pathlib import Path
import json
import os
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import threshold as th
from threshold import GRID, root, upper, rounded

DENOM = (3 * GRID) ** 2
# Maximal cross deficits in units of 10^-4 for d in [i/100,(i+1)/100].
BOUNDS = (283, 317, 350, 433, 442, 500, 533, 567, 600, 633,
          667, 700, 733, 767, 800, 833, 867, 900, 933, 967,
          1000, 1008, 967, 925, 933)
# (10000 a, 10000 b, 1000 epsilon)
HEIGHTS = ((300, 350, 80), (350, 400, 100), (400, 450, 117),
           (450, 500, 130), (500, 550, 140), (550, 600, 145),
           (600, 950, 150), (950, 1000, 140), (1000, 1050, 130))


def envelope(box):
    """Rows (c1,c2,c3,c4,e) require q(y) + c.y + e <= 0."""
    l, u, d0, d1, s, U = (Q(z, 10000) for z in box)
    g0, G = 1 - 2*u, 1 - 2*l
    assert 0 < d0 <= d1 and d1*d1 < l <= u and 0 < s < g0 and 0 < U < 1
    a0, a1 = root(l - d1*d1), upper(u - d0*d0)
    assert 0 < a0 <= a1
    b0, b1 = -G/(2*a0), -(g0-s)/(2*a1)
    V = s/(4*d0)
    Z = max(b0*b0, ((G-s/2)/(2*a0))**2 + V*V)
    J = min(b1*b1, ((g0-s/2)/(2*a1))**2 - V*V)
    r0, r1 = l - Z, u - b1*b1
    assert b0 <= b1 < 0 and 0 < r0 <= r1
    lo = (-G-2*Z)/(2*r0)
    hi = (-g0+U-2*J)/(2*r1)
    assert -1 < lo <= hi < 0

    def good(n):
        x = Q(n, 10**6)
        mid = -Q(1, 2) + x*x
        return max(abs(lo-mid), abs(hi-mid))**2 <= 3*x*x*(1-x*x)

    # The search only proposes an angle. Check the chosen value explicitly.
    left, right = 0, 350000
    while right - left > 1:
        n = (left+right)//2
        if good(n):
            right = n
        else:
            left = n
    assert 0 <= right <= 350000 and good(right)
    x = Q(right, 10**6)
    c, f, rt3 = root(1-x*x), root(Q(8, 3)*r0), upper(3)
    c1, c2 = f*(c-rt3*x)/2, f*c
    assert 0 < c1 < c2
    # Index 0 for w <= 0 and 1 for w >= 0.
    rows = [[(0, 0, 0, 0, -u),
             (0, 0, -2*a, 2*d0, l-1),
             (c1, c2, -2*b, -2*V, l-1)] for a, b in ((a0, b0), (a1, b1))]

    # Joint constraint from the two anchors of lower horizontal rank.
    L, R = root(r0), upper(r1)
    assert L > 0
    K = rt3*(R-L)/2 + 2*R*(x/2 + rt3*(1-c)/2)
    C = root(Q(2, 3))*(L*c - R*(1+rt3*x)/2)
    assert C > 0
    ends = []
    for y in (Q(0), 2*s, 4*s):
        W = min(y, 4*s-y)/(4*d0)
        rad = 4*l - 1 - ((G-y/4)/a0)**2 - W*W - K*K
        assert rad >= 0
        ends.append((root(Q(2, 3)*rad), (g0-y/4)/a1, W))
    for A in (Q('.32'), Q('.40'), Q('.46')):
        for shift in (Q('.06'), Q('.14'), Q('.23')):
            B = (g0-s)/a1 + shift
            for H in (0, -2*V):
                loss = max(upper(u*(Q(3, 2)*max(0, A-aj)**2
                                    + max(0, B-bj)**2 + max(0, H+wj)**2))
                           for aj, bj, wj in ends)
                rows[1].append((A, C, B, H, l-1-loss))
    return rows


def tangent(p, f):
    a, b, w, v = p
    grad = ((4*a+2*b)/3, (2*a+4*b)/3, 2*w, 2*v)
    q = sum(x*y for x, y in zip(p, grad))/2
    return rounded([x+y for x, y in zip(grad, f)] + [f[4]-q])


def vertices(rows):
    out = (th.I * (4*th.CAP))()
    inp = (th.I * (5*len(rows)))(*(x for row in rows for x in row))
    n = th.vertices(len(rows), inp, th.CAP, out)
    assert 0 < n <= th.CAP
    return sorted({tuple(out[4*i:4*i+4]) for i in range(n)})


def lift(p, mode=None):
    a, b, w, v = p
    x, y, z = 2*a+b, -a+b, -a-2*b
    if mode == 0:
        return z, y, x, 3*w, 3*v
    if mode == 1:
        return x, z, y, 3*w, -3*v
    return x, y, z, 3*w, 3*v


def pairs(first, second, mode):
    """All vertex pairs, with six units of error per coordinate difference."""
    right = [(lift(q, mode), q) for q in second]
    peak = -1
    for p in first:
        a, b, c, d, e = lift(p)
        for (x, y, z, w, t), q in right:
            value = ((abs(a-x)+6)**2 + (abs(b-y)+6)**2 + (abs(c-z)+6)**2
                     + (abs(d-w)+6)**2 + (abs(e-t)+6)**2)
            if value > peak:
                peak, arg = value, (p, q)
    assert peak > 0
    return peak, arg


def verify(box, theta):
    F = envelope(box)
    a, b, c, e = (Q(z, 10**6) for z in theta)
    peak = 0
    for mode in (0, 1):
        score = rounded([(-1)**mode * x for x in (a, b, c, -1, e)])
        blocks = [[(-1, 0, 0, 0, 0), (0, -1, 0, 0, 0),
                   (0, 0, sign, 0, 0), (0, 0, 0, -1, 0), score]
                  for sign in (1, -1)]
        vs = list(map(vertices, blocks))
        for i, j in combinations_with_replacement(range(2), 2):
            for _ in range(140):
                value, arg = pairs(vs[i], vs[j], mode)
                if value < DENOM:
                    peak = max(peak, value)
                    break
                changed = False
                for pt, k in zip(arg, (i, j)):
                    p = tuple(Q(z, GRID) for z in pt)
                    # All rows share the same quadratic term.
                    f = max(F[k], key=lambda row: sum(x*y for x, y in zip(row, p)) + row[4])
                    r = tangent(p, f)
                    if sum(x*y for x, y in zip(r, p)) > r[4] and r not in blocks[k]:
                        blocks[k].append(r)
                        changed = True
                if not changed:
                    raise ValueError(("strict diameter test failed", box, mode, i, j, value, arg))
                vs[i] = vertices(blocks[i])
                if i != j:
                    vs[j] = vertices(blocks[j])
            else:
                raise ValueError("supporting plane iteration limit")
    assert 0 < peak < DENOM
    return peak


def transfer(a, b, eps):
    """Bound 4d^2 and check all intersecting closed pole intervals."""
    g0, G = Q('.275'), Q('.28')
    cap = G/2 + b*b/(g0+2*b*b)
    low = g0/(g0/2 + b*b/(g0+2*b*b)) - 1
    high = G/(G/2 + a*a/(G+2*a*a)) - 1
    assert 0 < low <= high < 1
    gap = Q('.015') + b*b
    assert 0 < gap < Q(1, 24)
    S = 16*gap/(1-8*gap)
    assert 0 < S < 1
    E = 2*G*eps*(1+cap*eps)
    B = E + S*S
    for _ in range(6):
        B = Q(ceil((E + B*B/(1-S*S))*10**9), 10**9)
    assert 2*B < low*low and B < 1-S*S
    rho = 2*(1+cap*eps)/((1-B/(1-S*S))*(low+root(low*low-2*B)))
    L = 1-high
    H = 1-low + max(0, rho-1)*G*eps
    assert 4*Q('.10')**2 <= L <= H <= 4*Q('.35')**2
    count = 0
    for i, limit in enumerate(BOUNDS, 10):
        if 4*Q(i, 100)**2 <= H and 4*Q(i+1, 100)**2 >= L:
            assert rho*G*eps <= Q(limit, 10000), (a, b, i, rho*G*eps, limit)
            count += 1
    assert count > 0
    return count


def ranges():
    prev, pieces, hits = 300, 0, 0
    for a, b, e in HEIGHTS:
        assert prev == a < b and (b-a) % 25 == 0 and e > 0
        for i in range(a, b, 25):
            hits += transfer(Q(i, 10000), Q(i+25, 10000), Q(e, 1000))
            pieces += 1
            if i <= 800 and i+25 >= 505:
                assert e >= 140
        prev = b
    assert (prev, pieces, hits) == (1050, 30, 99), (prev, pieces, hits)


def run():
    """Use the loaded clipping engine. Return the largest accepted numerator."""
    assert GRID == 2**26 and DENOM == 40532396646334464
    data = json.loads((HERE/'poles.json').read_text(encoding='utf-8'))
    assert len(data) == len(BOUNDS) == 25
    for i, ((box, theta), limit) in enumerate(zip(data, BOUNDS), 10):
        assert len(theta) == 4 and all(type(z) is int for z in box+theta)
        assert box == [3600, 3625, 100*i, 100*(i+1), limit, 2000]
    ranges()
    peak = max(verify(box, theta) for box, theta in data)
    assert 0 < peak == 40532309386080966 < DENOM, peak
    print('PASS poles', len(data), 'boxes peak', peak, 'denominator', DENOM, flush=True)
    return peak


def main():
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        lib = Path(directory)/('threshold.dll' if os.name == 'nt' else 'threshold.so')
        env = dict(os.environ, TEMP=directory, TMP=directory, TMPDIR=directory)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3',
                        '-C', 'overflow-checks=yes', '--crate-type=cdylib',
                        str(HERE/'threshold.rs'), '-o', str(lib)],
                       check=True, cwd=directory, env=env)
        # Worker exit releases the shared library before cleanup on Windows.
        with ProcessPoolExecutor(max_workers=1, initializer=th.load_engine,
                                 initargs=(lib,)) as pool:
            pool.submit(run).result()


if __name__ == '__main__':
    main()
