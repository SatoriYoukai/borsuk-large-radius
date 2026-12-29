"""Matching-sum groups for corridor.py.

The first table uses a width cut and both orientations. Its 13-price
rows add a direct bound on a complementary mean. The second table uses
the original vertical direction and a finer joint bound. Each mark is
the larger deficit in a fixed maximum matching.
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
import marked
import strip
import threshold as th
from threshold import Block, DENOM, EDGES, UNIT, rats

assert HERE == th.HERE == marked.HERE == edge_cases.HERE == directed.HERE == strip.HERE
COUNTS = (72, 563)
EXPECTED = (72057578380070176, 72057592499082784)
# Height bounds (1e-8), minimum matching sum and single-edge cap (1e-3).
BANDS = ((5200000, 5220000, 140, 150), (5220000, 5400000, 140, 135),
         (5400000, 5600000, 135, 130), (5600000, 5800000, 130, 150),
         (5800000, 6200000, 125, 150), (6200000, 6600000, 120, 150),
         (6600000, 7200000, 115, 150), (7200000, 8000000, 120, 150))


def cover(rows, lo, bands, top):
    rows = [r for r in rows if r[8] <= lo and r[9] == 3620]
    heights = cells = 0
    for start, end, low, cap in bands:
        cuts = {start, end} | {v for r in rows for v in r[1:3] if start < v < end}
        for a, b in pairwise(sorted(cuts)):
            heights += 1
            active = [r for r in rows if r[1] <= a and b <= r[2]]
            edges = {low, top} | {v for r in active for v in (r[3], r[5]) if low < v < top}
            for c, d in pairwise(sorted(edges)):
                cells += 1
                # Cover twice min(y,c/2) between twice max(0,c-cap) and c.
                ranges = ((2*max(J, P-U), 2*(c-max(E, P//2)))
                          for _, _, _, P, U, W, E, J, *_ in active if P <= c and d <= W)
                edge_cases.spans(ranges, 2*max(0, c-cap), c)
    return heights, cells


def prepare(data, source):
    assert tuple(map(len, data)) == COUNTS and len(source) == 34
    jobs = []
    for group, rows in enumerate(data):
        batch = []
        for row in rows:
            i, a, b, P, U, W, E, J, l, u, vec, prices = row
            assert all(type(t) is int for t in row[:10]) and 0 <= i < 34
            assert 0 < P <= W and 0 <= J <= E <= U == 150 and u == 3620
            assert len(vec) == 100 and all(type(t) is int for t in vec)
            assert len(prices) == 6
            size = len(prices[0])
            assert all(len(p) == size for p in prices)
            if group == 0:
                assert 3615 <= l < u and 4470000 <= a < b <= 8000000
                assert 150 <= W <= 300 and size in (11, 13)
                assert size == 11 or W <= 190
            else:
                assert l == 3618 and 5200000 <= a < b <= 8000000 and W <= 150
                assert size == 12 and vec[:4] == [UNIT, 0, 0, 0]
            batch.append((group, row, source[i][2]))
        jobs.append(batch)
    first = cover(data[0], 3618, ((5125000, 8000000, 150, 150),), 300)
    extra = cover(data[0], 3615, ((4470000, 8000000, 180, 150),), 300)
    middle = cover(data[1], 3618, BANDS, 150)
    assert middle == (68, 274)
    print("Matching coverage (height intervals, cells)", first, extra, middle, flush=True)
    return tuple(jobs)


def inverse_sum(delta):
    """Evaluate 1^t (I+Delta)^(-1) 1 by rational elimination."""
    G = [[Q(int(i == j)) for j in range(4)]+[Q(1)] for i in range(4)]
    for v, (i, j) in zip(delta, EDGES, strict=True):
        G[i][j] = G[j][i] = v
    for i in range(4):
        assert G[i][i] > 0
        G[i] = [x/G[i][i] for x in G[i]]
        for j in range(4):
            if i != j:
                G[j] = [x-G[j][i]*y for x, y in zip(G[j], G[i])]
    return sum(r[4] for r in G)


def sharp(z, par):
    E, J, U, W, P = par
    S, n, _, L = z[6:]
    base = max(P, E+J)
    assert 0 <= J <= E <= U and 0 < P <= base <= min(S, W, 2*U) and S < 1

    def impossible(t):
        for key in range(6):
            for order in ((0, 1, 2, 3, 4, 5), (0, 1, 3, 2, 4, 5)):
                d = [Q(0)]*6
                d[key], d[5-key] = E, J
                for i in sorted((key, 5-key), key=order.index):
                    d[i] += min(U-d[i], max(0, P-sum(d)))
                assert sum(d) == base
                for i in order:
                    d[i] += min(t-sum(d), U-d[i], W-d[i]-d[5-i])
                if sum(d) == t and (1-2*L)*inverse_sum(d) >= 1:
                    return False
        return True

    lo, hi = base, S
    if impossible(hi):
        for _ in range(15):
            mid = (lo+hi)/2
            if impossible(mid):
                hi = mid
            else:
                lo = mid
    cap = Q(ceil(hi*UNIT), UNIT)
    assert 0 < cap <= S
    return (*z[:6], cap, min(n, cap-J), *z[8:])


def high_rows(row, w):
    i, a, b, P, U, W, E, J, l, u, vec, prices = row
    box = edge_cases.make_box(l, u, a, b, False)
    eps = (150 if a >= 6000000 else 145 if a >= 5500000 else
           140 if a >= 5000000 else 130 if a >= 4500000 else 117)
    z = th.parameters(box)
    assert z[6] <= 3*Q(U, 1000)
    box[4] = (z[4]+Q(eps, 1000)*z[2])*UNIT//1
    par = tuple(Q(x, 1000) for x in (max(E, P//2), max(J, P-U), U, W, P))
    full = len(prices[0]) == 13
    z = th.reduced(box, par[2])
    if full:
        z = sharp(z, par)
    S, n, _, L = z[6:]
    n = min(n, S-par[1])
    z = (*z[:7], n, *z[8:])
    co = directed.coefficients(S, n, L, par, [p[:11] for p in prices], True, False)
    F, e = edge_cases.anchors(box, w, z, co, par, matching=True, allow_balance=(W <= 190))
    edge_cases.averages(F, z)
    same, other = directed.joint(z, par, full)
    eta = None
    if full:
        eta = strip.eta_bound(S, n, L, par[:4], [p[11:12] for p in prices], par[4])
        means = edge_cases.projections(S, n, L, par, [p[12:] for p in prices], paired=True)
        same = max(same, min(means[0], means[5]))
        other = max(other, min(means[1:5]))
    Y = {}
    for j in (range(6) if full else (0, 5)):
        c = same+(F[j][6][1]-F[5-j][6][1])/2 if j in (0, 5) else other
        Y[j] = (c/2+co[j][3][0], c, c/2+co[j][3][1])
    return F, e, z, Y, eta


def central(F, e, z, theta, bias, Y, eta, fine):
    blocks = marked.shapes(e, theta, bias, 0)
    assert len(blocks) == 6 and len(eta) == 6
    step = (15, Q(21, 2)) if fine else (30, 15)
    loss = Q(22 if fine else 30, 10000)

    def level(i, j):
        if j == 0:
            return blocks[i, 0], F[i]
        if (i, j) not in blocks:
            a, b, c, w = theta[i]
            block = Block([*e, (a, b, c, -1, w)])
            block.R = blocks[i, 0].R.copy()
            block.refresh()
            blocks[i, j] = block
        h = Q(step[i not in (0, 5)], 10000)*(j-5)
        u, v, w = Y[i]
        row = (u+h/2, v+h, w+h/2, *F[i][1][3:])
        cuts = [row]
        for x in (2, 4, 6):
            tau = Q(x, 100)
            t = row[1]-tau*tau/4
            cuts.append((row[0]-loss, t, t/2+eta[i]+Q(113, 200)*tau, *row[3:]))
        return blocks[i, j], F[i][:10]+cuts+F[i][10:]

    peak = count = 0
    for i, j in combinations_with_replacement(range(6), 2):
        for perm in permutations(range(4)):
            if not directed.compatible(i, j, perm, False):
                continue
            n = 9 if min(perm[:2]) >= 2 else 0
            for k in range(n+1):
                A, C = level(i, k)
                B, D = level(j, n-k)
                # The penultimate flag in compare only orders valid cuts.
                # Mark compatibility was checked above without orientation.
                value = directed.compare(A, B, C, D, perm, z, 1, fine, True)
                peak = max(peak, value)
                count += 1
    assert count == 210 and 0 < peak < DENOM
    return peak


def peripheral(F, e, z, theta, bias):
    blocks = marked.shapes(e, theta, bias, 1)
    assert len(blocks) == 10
    peak = count = 0
    for (i, k), (j, m) in combinations_with_replacement(blocks, 2):
        for perm in permutations(range(4)):
            if perm[k] != m or not directed.compatible(i, j, perm, False):
                continue
            value = directed.compare(blocks[i, k], blocks[j, m], F[i], F[j],
                                     perm, z, 1, True, False)
            peak = max(peak, value)
            count += 1
    assert count == 60 and 0 < peak < DENOM
    return peak


def replay(job):
    group, row, w = job
    vec = row[10]
    fine = group == 1
    if fine:
        F, e, z, Y, eta = directed.row_data(row, w, False, True)
    else:
        F, e, z, Y, eta = high_rows(row, w)
    assert len(F) == 6
    peak = 0
    for sign in ((1,) if fine else (1, -1)):
        f, g = (F, e) if fine else th.part(F, e, vec[:4], sign)
        o = 4 if sign == 1 else 52
        theta = [rats(vec[i:i+4]) for i in range(o, o+24, 4)]
        bias = [rats(vec[i:i+4]) for i in range(o+24, o+48, 4)]
        if sign == 1 and eta is not None:
            inside = central(f, g, z, theta, bias, Y, eta, fine)
        elif sign == 1:
            inside = directed.central(f, g, z, theta, bias, Y, None)
        else:
            inside = marked.test(f, g, z, sign, theta, bias, 0)
        outside = (peripheral(f, g, z, theta, bias) if fine else
                   marked.test(f, g, z, sign, theta, bias, 1))
        peak = max(peak, inside, outside)
    assert 0 < peak < DENOM
    return peak
