"""Verify the middle strip of the supplementary squared-radius band.

Only the lower_layers records of the companion certificate are used.
All thresholds and cuts are reconstructed. No stored diameter is reused.
Run with assertions enabled. See EXTENSION.md for the command line.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import threshold as base

D = 10**8
LO, HI = 36240000, 36250000
COUNT, EXPECT = 440, 72057586353253692
assert D == base.UNIT and base.DENOM == 2**56
PERMS = tuple(permutations(range(4)))


def cover(rows):
    """Check all matching conditions again on the actual split strips."""
    heights = {5050000, 5150000, 5300000, 8000000}
    for r in rows:
        l, u, a, b, t, top = r[0]
        assert (l, u, top) == (LO, HI, 61000000) and 0 < t and t*t < LO*D
        assert 5050000 <= a < b <= 8000000
        heights.update((a, b))
        E, J, U, W = r[1][:4]
        assert 0 <= J <= E <= U <= D and 0 < E and 0 <= r[9] <= W <= D
    heights = sorted(heights)
    count = 0
    for a, b in zip(heights, heights[1:]):
        active = [r for r in rows if r[0][2] <= a and b <= r[0][3]]
        assert active
        # Only the height and upper squared radius enter this cover.
        # Below the fifth-contact cut the two-pole proof applies.
        count += base.cover_matching('lower_layers', active, [LO, HI, a, b, 0, 61000000])
    assert (len(heights)-1, count) == (36, 286)
    return count


def inputs():
    data = base.read_data()['lower_layers']
    assert len(data) == 436 and base.cover_boxes('lower_layers', data) == 250
    changes = json.loads((HERE/'middle.json').read_text(encoding='ascii'))
    assert len(changes) == 80 and set(changes) <= {str(j) for j in range(len(data))}
    jobs = []
    for i, r in enumerate(data):
        box, par, angles, w, p, s, N, gap, modes, P, *flag = r
        assert box[:2] == [36250000, 36300000] and box[4:] == [0, 61000000]
        assert flag in ([], [1]) and len(par) == 7 and par[4] == 0
        assert len(angles) == 6 and all(len(v) == 4 for v in angles)
        assert type(P) is int and type(modes) is list
        parts = 3 if i in (241, 372) else 1
        patch = changes.get(str(i))
        if parts == 3:
            assert len(patch) == 3
        left, right = box[2:4]
        cuts = [left + (right-left)*k//parts for k in range(parts+1)]
        for k, (a, b) in enumerate(zip(cuts, cuts[1:])):
            # The sparse vectors returned by read_data may share storage.
            # Construct new angle rows and a fresh box for each job.
            theta = [v[:] for v in angles]
            n, step = (5, 225000) if N == 3 else (N, gap)
            edit = patch[k] if parts == 3 else patch
            if edit is not None:
                assert len(edit) in (8, 9) and all(type(x) is int for x in edit)
                n, step, *delta = edit
                for j in range(6):
                    theta[j][3] += delta[j]
                    if len(delta) == 7:
                        theta[j][0] += delta[6]
            h, G = Q(a, D), 1-2*Q(LO, D)
            C = G/2 + h*h/(G+2*h*h)
            assert 0 < C < Q(1, 5)
            gate = h*(1/C - 1 + Q(13, 100))
            bottom = (D*gate)//1
            assert Q(bottom, D) <= gate < Q(bottom+1, D)
            cell = [LO, HI, a, b, bottom, 61000000]
            jobs.append([cell, par, theta, w, p, s, n, step, modes, P])
    assert len(jobs) == COUNT
    print('middle', cover(jobs), 'closed matching strips', flush=True)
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


class ShiftedBlock(base.Block):
    """Only supporting half-spaces, never true constraints, depend on the test point."""

    def __init__(self, linear, width):
        self.width = width
        super().__init__(linear)

    def refine(self, v, rows):
        cuts = base.pick(rows, v, self.width)
        x, y, z, two_a, _ = rows[5]
        a = two_a/2
        if v[3] < -a:
            cuts[10] = (x/2, y/2, z/2, a, -Q(1, 2)-self.width**2/4)
        return super().refine(v, cuts)


def compare(A, B, i, j, f, g, layers=None, labels=None):
    """The permutation maps ranks of A to ranks of B."""
    count = peak = 0
    for perm in PERMS:
        if {perm[k] for k in base.EDGES[i]} != set(base.EDGES[j]):
            continue
        if layers is not None and (min(perm[:2]) >= 2) != layers:
            continue
        if labels is not None and perm[labels[0]] != labels[1]:
            continue
        # Ordinary refinement dispatches to ShiftedBlock for the translated tangents.
        peak = max(peak, base.compare(A, B, perm, f, g))
        count += 1
    return count, peak


def central(f, extra, theta, coef, n, width):
    blocks = {}
    for i, rows in enumerate(f):
        a, b, c, z = base.rats(theta[i])
        linear = [*extra, (a, b, c, -1, z)]
        for k in range(n+1):
            index = i+6*k
            test = rows if not k else [*rows, (*coef[index], *rows[1][3:])]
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


def outside(f, extra, theta, params, width):
    zero, d2, d3 = params
    assert zero == 0 and min(d2, d3) >= 0
    blocks = {}
    for i, angle in enumerate(theta):
        a, b, c, z = base.rats(angle)
        linear = [*extra, (-a, -b, -c, 1, -z)]
        j = base.mate(i)
        if j == 0:
            blocks[i, 0] = ShiftedBlock(linear, width)
        else:
            row = (1, int(j == 2)+d2, -d3, 0, 0)
            blocks[i, 0] = ShiftedBlock([*linear, tuple(-x for x in row)], width)
            blocks[i, j] = ShiftedBlock([*linear, row], width)
    count = peak = 0
    for (i, k), (j, l) in combinations_with_replacement(blocks, 2):
        size, top = compare(blocks[i, k], blocks[j, l], i, j, f[i], f[j], labels=(k, l))
        count += size
        peak = max(peak, top)
    return count, peak


def replay(row):
    box, par, theta, w, p, s, n, step, modes, P = row
    pr = base.rats(par[:4])
    z = base.reduced(box, pr[3])
    l, _, a, b, m, H, S = z[:7]
    assert 0 < a < b and 0 < m <= H and m*m <= z[1]
    kind = 'wide' if S > Q(7, 20) else 'matching'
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
    nc, center = central(f, extra, theta, coef, n, b-a)
    no, outer = outside(f, extra, theta, base.rats(par[4:]), b-a)
    assert nc == 82+12*n and no == 60
    assert all(type(x) is int and 0 < x < base.DENOM for x in (center, outer))
    return nc, no, max(center, outer)


def run(lib, workers=1, sample=False):
    jobs = inputs()
    if sample:
        jobs = [jobs[i] for i in (1, 29, 241)]
    assert 1 <= workers <= 8
    peak = nc = no = 0
    with ProcessPoolExecutor(max_workers=workers, initializer=base.load_engine,
                             initargs=(lib,)) as pool:
        for i, (a, b, top) in enumerate(pool.map(replay, jobs), 1):
            nc += a
            no += b
            peak = max(peak, top)
            if i % 25 == 0:
                print('middle', i, 'of', len(jobs), 'running maximum', peak, flush=True)
    assert i == len(jobs)
    if sample:
        print('Sample only, middle', i, 'rows peak', peak, flush=True)
    else:
        assert i == COUNT and (nc, no) == (57392, 26400)
        print('PASS middle', i, 'rows peak', peak, 'denominator', base.DENOM,
              'comparisons', nc, no, flush=True)
        assert peak == EXPECT
    return peak

