"""Two additional tables for a marked edge of the four retained contacts.

Called by the main driver with the shared library built from threshold.rs.
Each row specifies a width cut, six thresholds and six independent affine
biases for each orientation. Integer units are 1e-8 for these parameters
and 1e-7 for the nonnegative multipliers.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
import json
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import flanks
import threshold as th
from threshold import DENOM, EDGES, I, rats, root, upper

assert th.HERE == flanks.HERE == HERE and DENOM == 2**56


# E and J are lower bounds on the marked and opposite defects.
# U bounds each edge defect and W bounds each matching sum.
LIMITS = {
    0: [15000000, 0, 20000000, 22000000],
    1: [15000000, 2000000, 20000000, 40000000],
    3: [20000000, 0, 40000000, 40000000],
}


def check_input(w, p, vec, columns):
    def prices(rows, n):
        return len(rows) == 9 and all(
            len(row) == n and all(type(x) is int and x >= 0 for x in row)
            for row in rows)

    assert prices(w, 29)
    assert len(p) == 6 and all(prices(group, columns) for group in p)
    assert len(vec) == 100 and all(type(x) is int for x in vec)


def prepare():
    """Verify all closed rectangles in both tables, also in sample mode."""
    data = json.loads((HERE/'marked.json').read_text(encoding='ascii'))
    assert set(data) == {'large', 'remaining'}
    source = flanks.dual_source()
    large, remaining = [], []
    for i, a, b, vec in data['large']:
        assert all(type(x) is int for x in (i, a, b))
        assert 0 <= i < len(source) and 5050000 <= a < b <= 8000000
        _, _, w, p = source[i]
        check_input(w, p, vec, 22)
        large.append((i, [36200000, 36240000, a, b, 0, 61000000], w, p, vec))
    assert sorted(row[0] for row in large) == list(range(34))
    end = 5050000
    for a, b in sorted(row[1][2:4] for row in large):
        assert end == a < b
        end = b
    assert end == 8000000

    spans = {mode: [] for mode in LIMITS}
    for i, a, b, l, u, mode, vec, p in data['remaining']:
        assert all(type(x) is int for x in (i, a, b, l, u, mode))
        assert 0 <= i < len(source) and mode in LIMITS
        assert 36200000 <= l < u <= 36250000
        assert 4470000 <= a < b <= (5050000 if mode == 3 else 8000000)
        w = source[i][2]
        check_input(w, p, vec, {0: 28, 1: 21, 3: 8}[mode])
        spans[mode].append((a, b, l, u))
        remaining.append((mode, [l, u, a, b, 0, 61000000], w, p, vec))

    for mode, group in spans.items():
        assert len(group) == {0: 44, 1: 26, 3: 2}[mode]
        cuts = sorted({36200000, 36250000} | {v for row in group for v in row[2:]})
        for x, y in zip(cuts, cuts[1:]):
            end = 4470000
            for a, b, l, u in sorted(group):
                if l <= x and y <= u:
                    assert a <= end, (mode, end, a, x, y)
                    end = max(end, b)
            assert end == (5050000 if mode == 3 else 8000000)
    return large, remaining


def first_two(z, J):
    # Here the marked defect threshold is .15, compared with .20 in flanks.
    l, u, a, b, m, H, S, n, N, L = z
    t = Q(3, 20)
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


def large_rows(index, box, w, p):
    # A defect of at least .20 forces a maximum matching through this edge.
    z = th.parameters(box)
    assert z is not None
    S = z[6]
    assert Q('.20') <= S < Q('.40') and 0 < z[7] <= S
    assert (S > Q('.35')) == (index in (14, 15, 28, 29, 32, 33))
    if S <= Q('.35'):
        par = (Q('.20'), 0, Q('.35'), Q('.35'))
        F, e = th.constraints(box, par, w, p, 'matching')
        v, c, d, t, q = F[0][9]
        F[0][9] = (v, max(c, -flanks.first_two(z, F[0][1][1])), d, t, q)
    else:
        par = (Q('.20'), 0, Q('.40'), Q('.40'))
        assert th.reduced(box, par[3]) == z
        F, e = th.constraints(box, par, w, p, 'concentration')
    return F, e, z


def remaining_rows(mode, box, w, p):
    par = rats(LIMITS[mode])
    z = th.reduced(box, par[3])
    assert 0 < z[7] <= z[6] < Q(2, 5) and z[9] > Q(1, 3)
    # The marked edge need not belong to a maximum matching in case 0.
    co = th.marked(z[6], z[7], z[9], par, th.frozen(p), matching=False)
    f, e = th.build(box, w)
    fifth = th.concentration(f, z)
    assert len(f) == 5 and len(co) == 6
    F = []
    for i, C in enumerate(co):
        direct = [(*r, *f[1][3:]) for r in C]
        edge = tuple(sorted(5-k if k >= 2 else k for k in EDGES[i]))
        m1, m2, _ = co[EDGES.index(edge)][0]
        direct.append((m1, m2, m2-Q(1061, 1000), *f[1][3:]))
        row5 = fifth
        if mode == 0 and box[2] >= 7200000 and box[3] <= 7900000:
            t = Q(3, 20)
            cs = [r[:3] for r in f[1:4]]
            c2 = first_two(z, cs[0][1]) if i == 0 else th.coef2(z, cs, t)
            c3 = (th.coef3(z, cs, t, Q(1, 5)) if 3 in EDGES[i]
                  else th.limited(z, cs, z[6]-t))
            a, c, d, t0, q = fifth
            row5 = (a, max(c, -c2), max(d, -c3), t0, q)
        F.append([*f, *direct, row5])
    return F, e, z


def shapes(extra, theta, d, outer):
    bags = {}
    assert len(theta) == len(d) == 6
    for i in range(6):
        a, b, c, w = theta[i]
        side = [*extra, tuple(x*(-1)**outer for x in (a, b, c, -1, w))]
        j = th.mate(i)
        if outer and j:
            # Signed biases depend on the marked position and orientation.
            dt, d2, d3, d0 = d[i]
            m = (1, int(j == 2)+d2, -d3, dt, d0)
            bags[i, 0] = th.Block(side+[tuple(-x for x in m)])
            bags[i, j] = th.Block(side+[m])
        else:
            bags[i, 0] = th.Block(side)
    return bags


def test(F, e, z, sign, theta, d, outer):
    bags = shapes(e, theta, d, outer)
    assert len(bags) == (6, 10)[outer]
    peak = count = 0
    for (i, k), (j, w) in combinations_with_replacement(bags, 2):
        V, W = bags[i, k], bags[j, w]
        for perm in permutations(range(4)):
            if outer and perm[k] != w:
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
                # Read both points before either update, even for V == W.
                x, y = V.get(idx[0]), W.get(idx[1])
                left = V.refine(x, flanks.supports(F[i], x, z, sign))
                right = W.refine(y, flanks.supports(F[j], y, z, sign))
                if not (left or right):
                    raise ValueError(('strict diameter test failed', perm, val, x, y))
            else:
                raise ValueError('supporting plane iteration limit')
    assert count == (84, 60)[outer] and 0 < peak < DENOM
    return peak


def verify(F, e, z, vec):
    assert len(F) == 6
    for C in F:
        assert len(C) == 10
        anchors = [C[i] for i in (1, 2, 3, 5, 6, 7, 8)]
        assert all(row[3] == z[2]+z[3] for row in anchors)
        C.extend((*(v/2 for v in row[:4]), Q(-1, 2)) for row in anchors)
    peak = 0
    for sign, o in ((1, 4), (-1, 52)):
        f, g = th.part(F, e, vec[:4], sign)
        theta = [rats(vec[i:i+4]) for i in range(o, o+24, 4)]
        d = [rats(vec[i:i+4]) for i in range(o+24, o+48, 4)]
        for outer in (0, 1):
            peak = max(peak, test(f, g, z, sign, theta, d, outer))
    return peak


def large(job):
    i, box, w, p, vec = job
    return verify(*large_rows(i, box, w, p), vec)


def remaining(job):
    mode, box, w, p, vec = job
    return verify(*remaining_rows(mode, box, w, p), vec)


def run(lib, workers, sample=False):
    """Return the two peak numerators, in large, remaining order."""
    assert type(workers) is int and workers > 0 and type(sample) is bool
    left, right = prepare()
    assert (len(left), len(right)) == (34, 72)
    groups = [(large, left, 72057586761885328), (remaining, right, 72057556771154528)]
    if sample:
        # Exercise both the .20 and the .15 first-two-rank improvements.
        groups = [(large, [left[0]], 72054152493950672),
                  (remaining, [right[21]], 72056368764356956)]
    peaks = []
    with ProcessPoolExecutor(max_workers=workers, initializer=th.load_engine,
                             initargs=(Path(lib).resolve(strict=True),)) as pool:
        for check, jobs, expected in groups:
            values = list(pool.map(check, jobs))
            assert len(values) == len(jobs)
            assert all(type(v) is int and 0 < v < DENOM for v in values)
            peak = max(values)
            assert peak == expected, (check.__name__, peak, expected)
            print('SAMPLE' if sample else 'PASS', 'marked', check.__name__, len(jobs),
                  'rows max numerator', peak, 'denominator', DENOM, flush=True)
            peaks.append(peak)
    return tuple(peaks)
