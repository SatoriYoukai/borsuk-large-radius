"""Check the four-anchor certificate by exact arithmetic.

Run python -I -B verify_four.py alongside four.json and threshold.rs.
The clipping routine and degree-six moments follow the supplement
to S. Li, Complementary pairs and a squared circumradius threshold
of 0.3625 in four dimensions. The last entry of an affine row is a constant
on the left, except in rounded rows where it is the right side.
"""
from concurrent.futures import ProcessPoolExecutor
from ctypes import CDLL, POINTER, c_int32, c_int64, c_size_t
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, combinations
from math import ceil, isqrt, prod
from pathlib import Path
import json
import os
import subprocess
import tempfile

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

UNIT = 10**8
GRID = 2**26
DENOM = (4*GRID)**2
CAP = 8192
I = c_int64
N = 6
EDGES = tuple(combinations(range(4), 2))
BASIS = [(3, 2, 1), (-1, 2, 1), (-1, -2, 1), (-1, -2, -3)]
HERE = Path(__file__).resolve().parent


def load_engine(path):
    global vertices, pair
    lib = CDLL(str(path))
    ptr = POINTER(I)
    vertices = lib.vertices
    vertices.restype = c_int32
    vertices.argtypes = [c_size_t, ptr, c_size_t, ptr]
    pair = lib.maxpair
    pair.restype = I
    pair.argtypes = [c_size_t, ptr, c_size_t, ptr, ptr, ptr]


def rats(v):
    assert all((type(x) is int for x in v))
    return tuple((Q(x, UNIT) for x in v))


def root(x, up=False):
    n = Q(x)
    return Q(isqrt(n.numerator * 10 ** 24 // n.denominator) + int(up), 10 ** 12)


def upper(x):
    return root(x, True)


# Outer half-spaces on the unit cube. Each supporting plane is
# rounded with compensation for all four coefficient errors.


def rounded(row):
    y = [Q(z) for z in row]
    L = Q((1 << 23) - 10) / max(map(abs, y))
    a = [round(L * x) for x in y[:4]]
    err = sum((abs(j - L * x) for (j, x) in zip(a, y)))
    b = ceil(err - y[4] * L)
    assert max(map(abs, [*a, b])) <= 1 << 23
    return (*a, b)


def tangent(v, f):
    (a, b, c, t) = v
    grad = ((3 * a + 2 * b + c) / 2, a + 2 * b + c, (a + 2 * b + 3 * c) / 2, 2 * t)
    q = sum((x * y for (x, y) in zip(v, grad))) / 2
    return rounded([u + w for (u, w) in zip(grad, f)] + [f[4] - q])


class Block:

    def __init__(self, rows):
        self.R = [(-1, 0, 0, 0, 0), (0, -1, 0, 0, 0), (0, 0, -1, 0, 0)] + [rounded(r) for r in rows]
        self.V = (I * (4 * CAP))()
        self.refresh()

    def refresh(self):
        inp = (I * (5 * len(self.R)))(*(x for z in self.R for x in z))
        self.n = vertices(len(self.R), inp, CAP, self.V)
        assert self.n > 0

    def get(self, i):
        assert 0 <= i < self.n
        return tuple((Q(int(x), GRID) for x in self.V[4 * i:4 * i + 4]))

    def refine(self, v, F):
        changed = False
        for f in F:
            r = tangent(v, f)
            if sum((x * y for (x, y) in zip(v, r))) > r[4] and r not in self.R:
                self.R.append(r)
                changed = True
        if changed:
            self.refresh()
        return changed


def compare(A, B, permutation, F, G):
    """Refine both blocks at a worst pair until the strict test passes."""
    assert sorted(permutation) == list(range(4))
    pi = (I*5)(*permutation, 4)
    idx = (I*2)()

    for _ in range(300):
        value = pair(A.n, A.V, B.n, B.V, pi, idx)
        assert value >= 0
        if value < DENOM:
            return value
        x, y = A.get(idx[0]), B.get(idx[1])
        left = A.refine(x, F)
        right = B.refine(y, G)
        if not (left or right):
            raise ValueError(('strict diameter test failed', permutation, value, x, y))
    raise ValueError('supporting plane iteration limit')


# Degree-six coefficient tables. Each count vector gives the numbers
# of the six unordered edges and the slack in a sample of six.


def parts(k, n):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for v in parts(k - 1, n - i):
            yield (i, *v)


def falls(x, j):
    return prod(range(x - j + 1, x + 1))


def belowroot(x):
    z = Q(x)
    return Q(isqrt((z.numerator << 96) // z.denominator), 1 << 48)


def aboveroot(x):
    return belowroot(x) + Q(1, 1 << 48)


def sign(p):
    return (-1) ** sum((p[i] > p[j] for (i, j) in combinations(range(len(p)), 2)))


def monomials():
    out = {}
    for p in permutations(range(4)):
        for i in range(-1, 4):
            t = tuple(sorted((EDGES.index(tuple(sorted((j, p[j])))) for j in range(4) if i != j and p[j] != j)))
            k = int(i < 0)
            out[k, t] = out.get((k, t), 0) + sign(p)
    return tuple(((k, t, v) for ((k, t), v) in out.items() if v))


# Integer numerators of ordered products and determinants.
@lru_cache(None)
def moments():

    @lru_cache(None)
    def product_sum(m, j):
        if not j:
            return tuple((tuple((int(a == b) for b in range(4))) for a in range(4)))
        A = [[0] * 4 for _ in range(4)]
        for (k, (a, b)) in enumerate(EDGES):
            if not m[k]:
                continue
            z = list(m)
            z[k] -= 1
            B = product_sum(tuple(z), j - 1)
            for col in range(4):
                (u, v) = (B[b][col] * m[k], B[a][col] * m[k])
                for r in range(4):
                    A[r][col] -= u + v
                A[a][col] += 4 * u
                A[b][col] += 4 * v
        return tuple((tuple(z) for z in A))
    polys = monomials()
    out = {}
    for m in parts(7, N):
        cells = [[] for _ in range(9)]
        for j in range(N + 1):
            A = product_sum(m, j)
            B = []
            if j < N:
                for k in (1, 3):
                    if m[k]:
                        z = list(m)
                        z[k] -= 1
                        B.append((m[k], product_sum(tuple(z), j)))
            for a in range(1, 4):
                cols = [sum((row[t] for row in A[:a])) for t in range(4)]
                if not j:
                    cols = [4 * e - a for e in cols]
                for k in range(1, 4):
                    val = 12 // k * sum(cols[-k:])
                    if j:
                        val += 3 * (2 * j - 1) * sum(cols)
                    idx = 3 * (k - 1) + a - 1
                    cells[idx].append(val)
                    if k == 2 and j < N:
                        perm = sum((q * sum((row[3] - row[2] for row in T[:a])) for (q, T) in B))
                        cells[idx].append(perm)
        h = [0] * 9
        for (typ, t, v) in polys:
            z = list(m)
            num = v
            for edge in t:
                num *= z[edge]
                z[edge] -= 1
            h[typ * 4 + len(t)] += num
        out[m] = cells, h
    product_sum.cache_clear()
    assert len(out) == 924
    return out


L, U, S = Q(9, 25), Q(29, 80), Q(3, 11)
MULTIPLIERS = ((0, 0, 0), (1239307, 771376, 325454),
               (1063533, 0, 0), (1056097, 0, 536073))


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*b for a, b in zip(x, y))


def anchor_rows():
    # Moments use 4P for each draw, 12 times the weight, and 4f at
    # order zero. The tilt reserves an extra draw for edge 13 or 23.
    tau = Q(3, 50)
    lower = belowroot(1-S)
    rem, inv = 1-lower, 1/lower
    coef = Q(1)
    base, tilt = [], []
    for i in range(N+1):
        if i:
            coef *= Q(3-2*i, 2*i)
            rem -= abs(coef)*S**i
            inv -= 2*i*abs(coef)*S**(i-1)
        x = coef*(S/4)**i/falls(N, i)
        base.append(x/(12 if i else 48))
        tilt.append(base[-1])
        if i < N:
            tilt.append(x*tau*S/(N-i))
    assert rem >= 0 and inv >= 0
    geom = [c*S**i/falls(N, i) for c, degree in ((4-8*L, 3), (-4, 4))
            for i in range(degree+1)]
    data = moments()
    correction = {m: dot(h, geom) for m, (_, h) in data.items()}
    result = []
    for r, weights in enumerate(MULTIPLIERS):
        k = (1, 2, 3, 2)[r]
        row = []
        for j, price in enumerate(weights, 1):
            assert price >= 0
            values = {}
            for m, (cells, _) in data.items():
                cell = cells[3*(k-1)+j-1]
                if r == 3:
                    cell = cell[::2]
                values[m] = dot(cell, tilt if r == 1 else base)
            if r == 3 and j == 2:
                # Reversal exchanges the two leading and two trailing labels.
                values = {m: (v+values[tuple(m[i] for i in (5,4,2,3,1,0,6))])/2
                          for m, v in values.items()}
            peak = max(v+correction[m]*price/10**7 for m, v in values.items())
            err = aboveroot(Q(j*(4-j), 4))*(rem*aboveroot(Q(1,k)-Q(1,4))+inv*S/4)
            if r == 1:
                err += aboveroot(Q(j*(4-j), 2))*tau*S*(rem+abs(coef)*S**N)
            assert peak+err < 0
            row.append(Q((-(peak+err)*belowroot(2)*UNIT)//1, UNIT))
        result.append(tuple(row))
    for j in range(3):
        v = (result[0][j]+2*result[2][j])/3
        assert v >= 0 and v*v >= Q('.28')**2*(j+1)*(3-j)/4
    return result


def witness(rank, w, c, D):
    rest = [i for i in (3, 2, 1, 0) if i != rank]
    for weights in ((w-c, c, 0), (w-c, c/2, c/2), (w/2, w/2, 0), (w/3, w/3, w/3)):
        assert sum(weights) == w and 0 <= min(weights) and max(weights) <= w-c
        z = [(w*BASIS[rank][j]-sum(v*BASIS[i][j] for v, i in zip(weights, rest)))/4
             for j in range(3)]
        yield (*z, -1, D-upper(1+w*w+dot(weights, weights)))


def regions(step, previous, outer):
    # Key = (witness rank or 0, chosen peripheral rank or 0).
    # Central copies with a first key >= 4 have the extra anchor row.
    s, w, c, D = step[16:]
    blocks = {}
    for rank in range(4 if previous else 1):
        A, B, C, E = step[4*rank:4*rank+4]
        sign = -1 if outer else 1
        rows = [tuple(sign*x for x in (A, B, C, -1, E))]
        if previous:
            rows.extend(witness(rank, *previous))
        rows.append((0, c, w, -1, -D))
        if outer and rank == 1:
            blocks[rank, 1] = Block(rows+[(1, -s, 0, 0, 0)])
            rows.append((-1, s, 0, 0, 0))
        blocks[rank, 0] = Block(rows)
        if not outer:
            blocks[rank+4, 0] = Block(rows)
    return blocks


def test(step, previous, base, extra):
    peak = count = 0
    for outer in (False, True):
        blocks = regions(step, previous, outer)
        for (i, k), left in blocks.items():
            special = i >= 4
            for (j, l), right in blocks.items():
                if j >= 4 or (not special and (i, k) > (j, l)):
                    continue
                for p in permutations(range(4)):
                    if outer and p[k] != l:
                        continue
                    if previous and p[i % 4] != j:
                        continue
                    if not outer and (min(p[:2]) >= 2) != special:
                        continue
                    value = compare(left, right, p, base+[extra] if special else base, base)
                    count += 1
                    peak = max(value, peak)
    assert count == (98 if previous else 30)
    return peak


def verify(record, rows):
    lo, hi, table = record
    a, b = rats((lo, hi))
    steps = [rats(t) for t in table]
    assert len(steps) == 10 and all(len(step) == 20 for step in steps)
    assert steps[-1][19]+steps[-2][19] == 1
    anchor = [(*r, 0, L-1) for r in rows]
    peak = 0
    for i, step in enumerate(steps):
        s, w, c, D = step[16:]
        assert s >= 0 and 0 <= 2*c <= w and (w > 0) == (i < 8)
        previous = None if i == 0 else steps[6 if i == 9 else i-1][17:]
        sigma = (-1)**i
        ball = (0, 0, 0, -sigma*(a+b), a*a-U-Q('.66')*(b-a)-Q('4.4')*(U-L-a*a))
        peak = max(peak, test(step, previous, [ball]+anchor[:3], anchor[3]))
    return peak


def main():
    records = json.loads((HERE/'four.json').read_text(encoding='ascii'))
    assert len(records) == 13
    end = 0
    for lo, hi, table in records:
        assert type(lo) is type(hi) is int and end == lo < hi
        end = hi
    assert end == 5000000
    rows = anchor_rows()
    for row in rows:
        print('anchor row in units of 1e-8', *(int(x*UNIT) for x in row), flush=True)
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        lib = Path(directory)/('four.dll' if os.name == 'nt' else 'four.so')
        env = dict(os.environ, TEMP=directory, TMP=directory, TMPDIR=directory)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3', '-C', 'overflow-checks=yes',
                        '--crate-type=cdylib', str(HERE/'threshold.rs'), '-o', str(lib)],
                       check=True, cwd=directory, env=env)
        # Release the library before removing the build directory on Windows.
        with ProcessPoolExecutor(max_workers=1, initializer=load_engine, initargs=(lib,)) as pool:
            peak = 0
            for record in records:
                value = pool.submit(verify, record, rows).result()
                assert 0 < value < DENOM
                print('interval', *record[:2], 'max numerator', value, flush=True)
                peak = max(peak, value)
    print('PASS four', len(records), 'intervals max numerator', peak, 'denominator', DENOM)


if __name__ == '__main__':
    main()
