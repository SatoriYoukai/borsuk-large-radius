"""Exact certificate checker for the band 0.3625 <= r <= 0.364.

Run python -I -B threshold.py with rustc on PATH. All verification uses
integers and rational numbers. A row (a,b,c,d,e) denotes a linear form
in (z1,z2,z3,t,1) bounded above by zero. For a sphere row add the
squared norm to the left side first. A rounded row in the Rust interface
instead stores the right side in its last slot.
"""
from concurrent.futures import ProcessPoolExecutor
from ctypes import CDLL, POINTER, c_int32, c_int64, c_size_t
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, combinations, combinations_with_replacement
from math import ceil, floor, isqrt, lcm, prod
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


def compare(A, B, permutation, F, G, shift=0, ellipsoid=False):
    """Refine both blocks at a worst pair until the strict test passes."""
    assert sorted(permutation) == list(range(4))
    pi = (I*5)(*permutation, 4)
    idx = (I*2)()

    def constraints(rows, v):
        if ellipsoid:
            t = v[3]
            penalty = Q('.363') + 7*(Q('.363') - Q('.3614'))
            return rows + [(0, 0, 0, -t/4, t*t/8 - penalty)]
        return pick(rows, v, shift) if shift else rows

    for _ in range(300):
        value = pair(A.n, A.V, B.n, B.V, pi, idx)
        assert value >= 0
        if value < DENOM:
            return value
        x, y = A.get(idx[0]), B.get(idx[1])
        left = A.refine(x, constraints(F, x))
        right = B.refine(y, constraints(G, y))
        if not (left or right):
            raise ValueError(('strict diameter test failed', permutation, value, x, y))
    raise ValueError('supporting plane iteration limit')


def simple(F, extra, theta):
    # In each mode all unrestricted ranks can be reversed.
    a, b, c, z = rats(theta)
    def score(sign, perm):
        P = Block(extra + [tuple(sign*x for x in (a, b, c, -1, z))])
        return compare(P, P, perm, F, F)
    return max(score(1, (3, 2, 1, 0)), score(-1, (0, 3, 2, 1)))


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


# Integer numerators of ordered products, determinant and row-sum corrections.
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
    out = []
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
        p = []
        for k in range(7):
            for i in range(4):
                w = sum((m[e] for (e, edge) in enumerate(EDGES) if i in edge))
                p.append((m[k], -m[k] * (w - int(k < 6 and i in EDGES[k]))))
        out.append((cells, h, p))
    product_sum.cache_clear()
    return out


def common_scale(seq):
    den = lcm(*(t.denominator for t in seq))
    return (den, [int(t * den) for t in seq])


def dot(v, w):
    return sum((a * b for (a, b) in zip(v, w)))


def frozen(x):
    return tuple(frozen(t) for t in x) if isinstance(x, (list, tuple)) else x


def tilt(S, n, L, witness):
    return polar(S, n, L, (), (frozen(witness),), 'ordinary')[0]


def weak(S, n, L, par, witness):
    return polar(S, n, L, par, witness, 'free')


def marked(S, n, L, par, witness, matching=True):
    return polar(S, n, L, par, witness, 'matching' if matching else 'edge')


@lru_cache(12)
def polar(S, n, L, par, witness, kind):
    """Check one multiplier table, using all 924 moments per coefficient.

    Ordinary tables use row-sum constraints. Free tables include a second
    calculation with an untilted, symmetrized middle coefficient. An edge
    table distinguishes one edge but omits its own matching cap. Matching
    and remainder tables also use maximality of the distinguished matching.
    """
    assert 0 < n <= S < 1 and Q(1, 3) < L <= Q(3, 8)
    assert all(type(v) in (int, Q) for v in (S, n, L, *par))
    count = {'ordinary': 1, 'free': 2, 'edge': 6, 'matching': 6, 'remainder': 6}
    assert len(witness) == count[kind]
    marked_edge = len(witness) == 6
    E = J = Q(0)
    U = W = S
    if marked_edge:
        E, J, U, W = map(Q, par)
        assert 0 <= J <= E and 0 < E and E+J <= S and U >= E and W >= 0
    elif kind == 'free':
        U, W = map(Q, par)
        assert U > 0 and W > 0
    else:
        assert not par
    tilt_rate = Q(3, 50)
    lower = max(1-n, belowroot(1-n))
    u, v = 1-lower, 1/lower
    base, mix = [], []
    co = Q(1)
    for j in range(N+1):
        if j:
            co *= Q(3-2*j, 2*j)
            u -= abs(co)*n**j
            v -= 2*j*abs(co)*n**(j-1)
        x = co*(S/4)**j/falls(N, j)
        base.append(x/(12 if j else 48))
        mix.append(base[-1])
        if j < N:
            mix.append(x*tilt_rate*S/(N-j))
    assert u >= 0 and v >= 0
    geom = [val*S**j/falls(N, j)
            for val, degree in [(4-8*L, 3), (-4, 4)] for j in range(degree+1)]
    data = base + mix + geom + [E/N, J/N, U/N, W/N, S/falls(N, 2)]
    if kind == 'ordinary':
        data.append(n/N)
    sc, terms = common_scale(data)
    assert all(x*sc == y for x, y in zip(data, terms, strict=True))
    b, mix = terms[:7], terms[7:20]
    det = terms[20:29]
    e0, j0, u0, w0, x0 = terms[29:34]
    samples = list(parts(7, N))
    assert len(moments()) == len(samples) == 924
    H = [dot(h, det) for _, h, _ in moments()]
    out = []
    for e, prices in enumerate(witness):
        symmetric = kind == 'free' and e == 1
        V = []
        for cells, _, _ in moments():
            if kind == 'remainder':
                c1, c2, c3 = [dot(cells[i][::2], b) for i in (3, 4, 5)]
                V.append([2*c1-c2, 2*c3-c2])
            else:
                V.append([dot(a[::2], b) if symmetric and 3 <= i < 6
                          else dot(a, mix if 3 <= i < 6 else b)
                          for i, a in enumerate(cells)])
        if symmetric:
            values = {m: r[4] for m, r in zip(samples, V)}
            for m, r in zip(samples, V):
                other = tuple(m[j] for j in (5, 4, 2, 3, 1, 0, 6))
                r[4] = (r[4] + values[other] + 1)//2

        table = []
        for m, hi, (_, _, fees) in zip(samples, H, moments()):
            row = [hi]
            if kind == 'ordinary':
                row.extend(a*terms[-1] + b0*x0 for a, b0 in fees)
            if marked_edge:
                for edge_index, lo in ((e, e0), (5-e, j0)):
                    if lo:
                        row.extend(m[k]*((m[edge_index] - int(k == edge_index))*x0 - lo)
                                   for k in range(7))
            if U < S:
                row.extend(m[k]*(u0 - (m[k]-1)*x0) for k in range(6))
            if W < S:
                for a in range(3):
                    if kind == 'edge' and e in (a, 5-a):
                        continue
                    row.extend(m[k]*(w0 - (m[a]+m[5-a] - int(k in (a, 5-a)))*x0)
                               for k in range(7))
            if kind in ('matching', 'remainder'):
                for a in range(3):
                    if e in (a, 5-a):
                        continue
                    row.extend(m[k]*((m[e]+m[5-e] - int(k in (e, 5-e)))
                                     - (m[a]+m[5-a] - int(k in (a, 5-a))))*x0
                               for k in range(7))
            table.append(row)

        assert len(prices) == len(V[0])
        result = []
        for idx, p in enumerate(prices):
            assert len(p) == len(table[0]) and all(type(x) is int and x >= 0 for x in p)
            nz = [(i, w) for i, w in enumerate(p) if w]
            peak = max(r[idx]*10**7 + sum(h[i]*w for i, w in nz)
                       for r, h in zip(V, table))
            if kind == 'remainder':
                err = aboveroot(Q(1, 2))*(u/2 + v*n/4)
                q = -Q(peak, 2*sc*10**7) - err
            else:
                k, j = idx//3+1, idx%3+1
                err = aboveroot(Q(j*(4-j), 4))*(u*aboveroot(Q(1, k)-Q(1, 4)) + v*n/4)
                if k == 2 and not symmetric:
                    err += aboveroot(Q(j*(4-j), 2))*tilt_rate*S*(u+abs(co)*n**N)
                q = -Q(peak, sc*10**7) - err
            result.append(Q(floor(UNIT*q*(belowroot(2) if q >= 0 else aboveroot(2))), UNIT))
        out.append(result if kind == 'remainder' else [result[i:i+3] for i in (0, 3, 6)])
    return frozen(out)


# Bounds from the retained four-point configuration.

def mass(S, n, L):
    delta = Q(3, 8) - L
    if S >= 2*n or S*(1-8*delta) >= 16*delta:
        return True
    # Extremal edge pattern. Solve (I+Delta) u = 1 by elimination.
    x = S-n
    y = n-x
    assert 0 <= x < n and S < 1
    edges = (y, x, 0, x, 0, 0) if x <= y else (y, y, x-y, x, 0, 0)
    A = [[Q(i == j) for j in range(4)] + [Q(1)] for i in range(4)]
    for (i, j), deficit in zip(EDGES, edges):
        A[i][j] = A[j][i] = Q(deficit)
    for k in range(4):
        assert A[k][k] > 0
        A[k] = [v/A[k][k] for v in A[k]]
        for i in range(4):
            if i != k:
                A[i] = [u-A[i][k]*v for u, v in zip(A[i], A[k])]
    return (1-2*L)*sum(row[-1] for row in A) < 1


def parameters(box):
    (l, u, a, b, L, H) = rats(box)
    assert Q('.36') <= l <= u <= Q('.3655') and 0 < a <= b <= Q('.152') and (0 <= L <= H <= Q('.61'))
    G = 1 - 2 * l
    r = l - b * b
    d = Q(3, 8) - r
    S = 16 * d / (1 - 8 * d)
    cap = min(Q(1, 5), G / 2 + a * a / (G + 2 * a * a))
    m = max(L, a * (1 / cap - 1))
    H = min(H, upper(u))
    if m > H or m * m > u:
        return None
    N = G * (1 + H / a) - 1
    assert 0 < N and 0 < S < 1 and (Q(1, 3) < r < Q(3, 8))
    if N < S:
        left = N
        right = min(2 * N, S)
        for _ in range(22):
            q = (left + right) / 2
            if mass(q, N, r):
                right = q
            else:
                left = q
        S = right
    S = Q(-(-S * UNIT // 1), UNIT)
    n = min(N, S)
    assert 0 < n <= S < 1 and mass(S, n, r)
    return (l, u, a, b, m, H, S, n, N, r)


def paircap(S, p, L):
    lo = Q(0)
    hi = min(S, 3 * p)
    assert Q(0) < p <= 1 and 0 < hi < 1

    def infeasible(s):
        x = min(p, s)
        y = min(p, s - x)
        z = s - x - y
        star = 3 + (1 - s) ** 2 / (1 - x * x - y * y - z * z)
        det = 1 + 2 * x * y * z - x * x - y * y - z * z
        tri = 1 + (3 - x * x - y * y - z * z + 2 * (x * y + y * z + z * x - s)) / det
        return (1 - 2 * L) * max(star, tri) < 1
    if infeasible(hi):
        for _ in range(22):
            mid = (lo + hi) / 2
            if infeasible(mid):
                hi = mid
            else:
                lo = mid
    return min(S, Q(ceil(hi * 10 ** 8), 10 ** 8))


def reduced(box, P):
    z = parameters(box)
    x = paircap(z[6], P, z[-1])
    return (*z[:6], x, min(z[7], x), *z[8:])


# Original sphere, three anchor rows, omitted sphere and vertical lower bound.
def build(box, witness):
    z = parameters(box)
    if not z:
        return None
    (l, u, a, b, m, H, S, n, N, r) = z
    co = tilt(S, n, r, witness)
    F = [(0, 0, 0, 0, -u)]
    for row in co:
        F.append((*row, a + b, l - 1 - (b - a) * upper(u)))
    Y = upper(u - m * m)
    c1 = upper(3) * Y
    c2 = 2 * Y
    c3 = min(c1, ((1 - 2 * l) * (1 + m / a) - 1) / (2 * root(2)) + c1 * (1 - root(1 - n)))
    if n * N < 1:
        kappa = 2 * (1 - 2 * l) * (H + b) ** 2 / (1 - 2 * l + 2 * a * a)
        dmin = (1 - 2 * u) * (1 + m / b) - 1
        if dmin > 0:
            delta = max(0, (N * N - 1 + kappa) / (dmin * (1 - n * N)))
            res = min(N * n, (N + n) * delta)
            tail = 1 - root(1 - n) * (1 + n / 2)
            c2 = min(c2, upper(2) * (N / 2 + res / 4) + 2 * Y * tail)
            c3 = min(c3, upper(2) * (N / 4 + N * S / 16 + res / 4) + c1 * tail)
    F.append((-c1, -c2, -c3, -2 * m, l - 1))
    return (F, [(0, 0, 0, -1, m - 1)])


def flip(f):
    return [(a, b, c, -t, e) for (a, b, c, t, e) in f]


def event(rank, w, D):
    for k in (1, 2, 3):
        js = [i for i in (3, 2, 1, 0) if i != rank][:k]
        yield (tuple((w * (BASIS[rank][g] - sum((Q(BASIS[i][g], k) for i in js))) / 4 for g in range(3))) + (-1, D - upper(1 + (1 + Q(1, k)) * w * w)))


# Joint coefficients of the fifth sphere interpolated with the first anchor row.
def fifth(l, u, a, b, m, H, S, n, N, r, co):
    z = (l, u, a, b, m, H, S, n, N, r)
    assert all((type(x) in (Q, int) for x in (*z, *co[0])))
    (C1, C2, C3) = map(Q, co[0])
    (sqrt2, sqrt3) = (upper(2), upper(3))
    Y = upper(max(0, u - m * m))
    if min(C1 + sqrt3 * Y, C2, C3) < 0:
        return (2 * Y, sqrt3 * Y)
    one = Q(1, 1)
    G = 1 - 2 * l
    g0 = 1 - 2 * u
    B = G + 2 * b * b
    B0 = g0 + 2 * a * a
    tail = upper(one / (1 - n)) - 1 - n / 2
    small = max(1, min(3, (g0 * (1 + m / b) - 1) / n))
    beta = (6 * small - small * small - 1) * Q(1, 8)
    rows = [[], []]
    for k in (-65, -40, -20, 0, 20, 40, 55, 65, 75, 85, 100, 125, 150):
        e = Q(k, 100)
        if e >= 0:
            base = e * B
            rc = e * B0 * (1 - n)
        else:
            base = e * B0
            rc = e * B0
        p = Q(1, 2) + (sqrt3 + 1) * tail / 4 + base + max(0, Q(1, 4) - rc) * n
        if p >= 0:
            rows[0].append((e, p, 0))
        if e < 0:
            continue
        p = Q(1, 4) + S / 16 + tail / 2 + base
        c = max(0, Q(3, 8) - rc)
        q = max(0, c - Q(1, 8)) ** 2 / (4 * c * beta) if c else 0
        rows[1].append((e, p, q))

    def value(T, j, anchor):
        D = G * (1 + T / a) - 1
        out = []
        for (e, p, q) in rows[j]:
            raw = p * D + q * D * D - e * (g0 - 2 * b * T if e >= 0 else G - 2 * a * T)
            cap = sqrt2 * max(0, raw)
            out.append((m + b) * (cap + anchor) / (T + b) - anchor)
        return out
    results = []
    for (j, anchor, norm) in [(0, C2, 2), (1, C3, sqrt3)]:
        result = 0
        last = m
        old = value(m, j, anchor)
        for dt in (6, 16, 30, 48, 70, 100, 150, 610):
            T = min(H, m + Q(dt, 1000))
            new = value(T, j, anchor)
            normcap = (m + b) * (norm * upper(max(0, u - last * last)) + anchor) / (last + b) - anchor
            q = min(normcap, min(map(max, old, new)))
            result = max(result, q)
            (last, old) = (T, new)
            if T == H:
                break
        assert T == H
        results.append(Q(ceil(result * 10 ** 8), 10 ** 8))
    return tuple(results)


def roundup(x):
    return Q(ceil(x * 10 ** 10), 10 ** 10)


def third(z, co):
    (l, u, a, b, m, H, S, n, N, r) = z
    C = co[0][2]
    assert all((type(t) in (Q, int) for t in (*z, C)))
    assert 0 < n <= S < 1 and C >= 0 and (a > 0) and (m <= H)
    G = 1 - 2 * l
    B = root(1 / (1 + S / 2))
    K = (upper(1 / (1 - S)) - 1 - S / 2) / (2 * S * S)
    c = B ** 3 / 8 - S * max(0, 3 * K / 8 - 3 * B ** 5 / 32)
    k0 = Q(1, 2) - B / 4
    assert K > 0 and c > 0 and (k0 > c * S)
    peak = 0
    left = m
    for j in (*range(2, 33, 2), *range(33, 73), *range(74, 121, 2), *range(124, 201, 4), *range(208, 401, 8), 1220):
        right = min(H, m + Q(j, 2000))
        D = G * (1 + right / a) - 1
        assert D > 0
        R = min(n, D)
        kappa = 2 * G * (right + b) ** 2 / (G + 2 * a * a)
        gap = D * D
        for _ in range(7):
            gap = roundup(max(0, D * D - 1 + kappa + min(D * R, gap) ** 2 / (1 - R * R)))
        y0 = (D - root(max(0, D * D - 2 * gap))) / 2

        def val(r4):
            y = min(y0, (D + r4) / 4)
            return (Q(1, 4) + c) * y * (D + r4 - 2 * y) + K * D * D * r4 / 4 - c * D * r4
        x = k0 * D + max(val(0), val(R))
        raw = min(upper(3) * upper(max(0, u - left * left)), upper(2) * x)
        peak = max(peak, (m + b) * (raw + C) / (left + b) - C)
        if right == H:
            break
        left = right
    assert right == H
    return roundup(peak)


# Conditional fifth-sphere bounds using incidence at the last rank.


def incidence_check(z, co):
    assert len(z) == 10 and len(co[0]) == 3
    assert all((type(q) in (Q, int) for q in (*z, *co[0])))
    (l, u, a, b, m, H, S, n, N, r) = z
    assert 0 < S <= Q(7, 20)
    assert min(co[0][0] + upper(3) * upper(u - m * m), *co[0][1:]) >= 0


def constants(S):
    B = root(1 / (1 + S / 2))
    R = upper(1 / (1 - S)) - 1 - S / 2
    K = R / (2 * S * S)
    c = B ** 3 / 8 - S * max(0, 3 * K / 8 - 3 * B ** 5 / 32)
    k0 = Q(1, 2) - B / 4
    assert c > 0 and k0 > c * S
    return (R, K, c, k0)


def edge(z, co, t, third, limit):
    incidence_check(z, co)
    assert type(t) in (Q, int) and type(limit) in (Q, int)
    (l, u, a, b, m, H, S, n, N, r) = z
    G = 1 - 2 * l
    g0 = 1 - 2 * u
    J = co[0][2 if third else 1]
    bias = Q(3, 5) if third else Q(3, 10)
    assert 0 < t <= limit <= S
    assert not third or upper(2) * bias * 2 * b * (H + b) <= J * (g0 + 2 * b * b)
    A = (1 - S) / (1 - t * t)
    (R, K, c, k0) = constants(S)
    if third:
        I = k0 + limit / 4 + K * limit ** 2
        P = k0 - c * t
        E = Q(1, 4) + K * (S - t)
    else:
        I = Q(1, 2) + S / 4 + R * 3 / (4 * root(2))
        P = Q(1, 2) + upper(2) * K * S * (S / 4 + (S - t) / 2)
        E = Q(1, 4)
        assert -Q(1, 2) + 3 * S / 8 + 3 * R / (4 * root(2)) <= -bias
    low = g0 * (1 + m / b) - 1
    mid = G * (1 + m / a) - 1
    assert low > t and (1 + N) * (S - t) < 1

    def X(d):
        return [Q(0), (1 + d) * (1 - S) - (1 - t * t), (1 + d) * (S - t), d * (1 - t * t) - t * (1 + d) * (1 - S), d - t]
    cuts = {low, mid, N}
    u0 = X(low)
    u1 = X(N)
    for i in range(5):
        for j in range(i):
            v = u0[i] - u0[j]
            w = u1[i] - u1[j]
            if v * w < 0:
                cuts.add(low + (N - low) * v / (v - w))
    for k in (4, 7, 10, 12, 14, 16, 18, 20, 25, 30, 40, 55, 85):
        cuts.add(min(N, mid + G * Q(k, 1000) / a))
    cuts = sorted(cuts)
    assert low <= mid < N
    etas = [Q(i, 100) for i in (0, 10, 15, 20, 25, 30, 35, 40, 50, 60)]
    if E / (1 - S) <= bias:
        etas.append(E / (1 - S))
    if not third:
        etas = [Q(i, 100) for i in (0, -5, -10, -15, -20, -25, -30, -40, -50)]

    def factors(d, i):
        T = max(m, a * ((1 + d) / G - 1))
        U = (g0 - 2 * b * T) / (g0 + 2 * b * b) if third else (G - 2 * a * T) / (G + 2 * a * a)
        x = X(d)[i]
        (_, x1, x2, x3, _) = X(d)
        a1 = max(0, (x1 - x) / (1 - t * t))
        L = max(0, x - x2)
        V = max(0, (x - x3) / t)
        D = (1 + L) * (T + b)
        Q0 = (I * x - bias * V) * (1 + L)
        Q1 = (((1 - t * A) * x + V if third else A * x) - U) * (1 + L)
        Q2 = d - (1 + a1) * x - V
        Q3 = (m - T) * J * (1 + L)
        return [q * upper(2) * (m + b) / D for q in (Q0, Q1, Q2)] + [Q3 / D, D]
    result = Q(0)
    for (da, db) in zip(cuts, cuts[1:]):
        dm = (da + db) / 2
        terms = []
        for (i, x) in enumerate(X(dm)):
            if not 0 <= x <= dm - t:
                continue
            (p, q, r) = [factors(d, i) for d in (da, dm, db)]
            h = 4 * q[4] - p[4] - r[4]
            assert h > 0
            terms.extend((p[:4], r[:4], [(4 * y * q[4] - w * p[4] - z * r[4]) / h for (w, y, z) in zip(p[:4], q[:4], r[:4])]))

        def cap(eta):
            pp = P + eta + max(0, E - eta * (1 - S)) * (S - t)
            if not third:
                pp = P + eta + (E - eta) * (S - t)
            assert pp >= 0
            return max((z0 + z1 * eta + z2 * pp + z3 for (z0, z1, z2, z3) in terms))
        result = max(result, min((cap(eta) for eta in etas)))
    return Q(ceil(result * 10 ** 8), 10 ** 8)


def coef2(z, co, t):
    """Assume at least one of the six deficits is >=t."""
    lo = edge(z, co, t, False, z[6])
    (l, u, a, b, m, H, S, n, N, r) = z
    G = 1 - 2 * l
    g0 = 1 - 2 * u
    J = co[0][1]
    A = (1 - S) / (1 - t * t)
    R = upper(1 / (1 - S)) - 1 - S / 2
    E = Q(1, 2) - t / 8 + (S - t) / 4 + R * Q(3, 4) / S * (t / 2 + (S - t) / root(2))

    def values(T):
        d = G * (1 + T / a) - 1
        U = (G - 2 * a * T) / (G + 2 * a * a)
        U0 = (g0 - 2 * b * T) / (g0 + 2 * b * b)
        return (d, U / A, (d - U0) / (t * A))
    T0 = values(m)
    T1 = values(H)
    cuts = [m, H]
    for i in range(3):
        for j in range(i):
            v = T0[i] - T0[j]
            w = T1[i] - T1[j]
            if v * w < 0:
                cuts.append(m + (H - m) * v / (v - w))
    k = max(((m + b) * (upper(2) * E * max(0, min(values(T))) + J) / (T + b) - J for T in cuts))
    return max(lo, Q(ceil(k * 10 ** 8), 10 ** 8))


def coef3(z, co, t, limit=None):
    """Assume an edge at rank 4 has deficit in [t,limit]."""
    return edge(z, co, t, True, z[6] if limit is None else limit)


def limited(z, co, t):
    """Assume each edge at rank 4 has deficit <=t."""
    incidence_check(z, co)
    assert type(t) in (Q, int) and t >= 0
    (l, u, a, b, m, H, S, n, N, r) = z
    G = 1 - 2 * l
    g0 = 1 - 2 * u
    D0 = g0 * (1 + m / b) - 1
    e = D0 - (1 + D0) * S
    assert e > 0
    (R, K, c, k0) = constants(S)
    k1 = Q(1, 4) + K * t
    anchor = co[0][2]
    assert c > 0 and anchor >= 0 and (k0 > c * S)
    rows = []
    for t in (0, 10, 17, 21, 23, 24, 25, 26, 27, 28, 29, 30, 32, 36, 40):
        eta = Q(t, 100)
        A = k0 + eta
        B = k1 + c - eta * (1 - S)
        if eta * (1 + e) > A - c * S or B <= 0:
            continue
        C = (A - c * S) * e / (1 + e)
        rows.append((eta, A, B, C))

    def cap(T):
        d = G * (1 + T / a) - 1
        U = (g0 - 2 * b * T) / (g0 + 2 * b * b)
        assert d > 0
        out = []
        for (eta, A, B, C) in rows:
            Q1 = max(0, B * (d + S) - C) ** 2 / (8 * B) - c * S * d
            Q2 = max(0, (B - c) * d - C) ** 2 / (4 * B)
            Q3 = B * (d + (1 + d) * S) ** 2 / (8 * (1 + d)) - c * S * d
            Q4 = max(0, B - c) ** 2 * d * d / (4 * (1 + d) * B)
            Q5 = max(0, B / 2 - c) * d * S
            x = A * d + max(0, Q1, Q2, Q3, Q4, Q5) - eta * U
            out.append((m + b) * (upper(2) * max(0, x) + anchor) / (T + b) - anchor)
        return out
    result = 0
    old = cap(m)
    for k in (5, 12, 17, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 40, 70, 120, 225, 610):
        T = min(H, m + Q(k, 1000))
        new = cap(T)
        result = max(result, min(map(max, old, new)))
        if T == H:
            break
        old = new
    return Q(ceil(result * 10 ** 8), 10 ** 8)


def balance(z, co, W, j=3):
    (l, u, a, b, m, H, S, n, N, r) = z
    C = co[0][j - 1]
    assert all((type(x) in (int, Q) for x in (*z, C, W)))
    assert 0 < W <= S <= Q(7, 20) and C >= 0 and (j in (2, 3))
    (R, K, c, k0) = constants(S)
    low = 16 * (Q(3, 8) - u + a * a)
    if j == 3:
        Z = k0 - c * max(0, low - W)
        Y = Q(1, 4) + K * W
        t = W
    else:
        Z = Q(1, 2) + upper(2) * K * S * S / 4 - max(Q(0), low - 2 * W) / 8
        Y = Q(1, 4) + upper(2) * K * S / 2
        t = min(S, 2 * W)
    assert Z > 0 and Y > 0
    G = 1 - 2 * l

    def segment(left, right):
        d0 = (1 - 2 * u) * (1 + left / b) - 1
        A = (d0 - (1 + d0) * S + min(0, d0 - 1) * W) / (1 + W)
        assert A > 0 and d0 >= (2 + A) * t
        rho = A / (d0 + t)
        eta = max(0, Y - Z * rho)

        def pieces(v):
            D = G * (1 + v / a) - 1
            U = (1 - 2 * u - 2 * b * v) / (1 - 2 * u + 2 * b * b)
            return (Z * D, eta * t * D, eta * (D - U) / (1 - S + rho))

        def diff(v):
            (_, x, y) = pieces(v)
            return x - y

        def value(v):
            (base, x, y) = pieces(v)
            bound = max(0, base + min(x, y))
            return (m + b) * (upper(2) * bound + C) / (v + b) - C
        cuts = [left, right]
        if diff(left) * diff(right) < 0:
            cuts.append(left + (right - left) * diff(left) / (diff(left) - diff(right)))
        return max((value(v) for v in cuts))
    points = [m] + [m + Q(i, 250) for i in range(1, 42) if m + Q(i, 250) < H] + [H]
    return Q(ceil(max((segment(i, k) for (i, k) in zip(points, points[1:]))) * 10 ** 8), 10 ** 8)


def star(z, W):
    (l, u, a, b, m, H, S, n, N, L) = z
    assert 0 < W <= S <= Q(7, 20)
    lo = 16 * (Q(3, 8) - u + a * a)
    R = upper(1 / (1 - S)) - 1 - S / 2
    D = 1 + W
    j = W / root(2)
    M = max(lo / 2 - 2 * W, -W, -S / 2)
    c2 = (root(1 + M) - j * j - j * R) / upper(2)
    c1 = c2 / 2 - (D * (j + R) / 2 + 2 * j * upper(1 / (1 - S))) / 2
    c3 = c2 / 2 - (D * (j + R) / 2 + j * (W + R)) / 2
    assert c2 > 0
    return tuple((Q(floor(x * 10 ** 8), 10 ** 8) for x in (c1, c2, c3)))


# A marked edge specifies a pair of ranks. Add the exchanged-rank row.


def mate(key):
    (a, b) = EDGES[key]
    return a if b == 3 else 3 - a - b


def shapes(extra, theta, d, mode):
    out = {}
    (dt, d2, d3) = d
    assert len(theta) == 6 and min(d) >= 0
    for i in range(6):
        (a, b, c, z) = rats(theta[i])
        rows = [*extra, tuple((x * (-1) ** mode for x in (a, b, c, -1, z)))]
        j = mate(i)
        if not mode or j == 0:
            out[i, 0] = Block(rows)
        else:
            e = (1, int(j == 2) + d2, -d3, dt, 0)
            out[i, 0] = Block(rows + [tuple((-x for x in e))])
            out[i, j] = Block(rows + [e])
    return out


def part(F, e, cut, sign):
    if not cut:
        assert sign == 1
        return (F, e)
    (h, a, b, c) = rats(cut)
    if sign == 1:
        return (F, e + [(-a, -b, -c, -1, -h)])
    assert sign == -1
    v = upper(1 + a * a + (b - a) ** 2 + (c - b) ** 2 + c * c)
    return ([flip(f) for f in F], flip(e) + [(a, b, c, -1, h - v)])


def concentration(f, z):
    co = [h[:3] for h in f[1:4]]
    (l, u, a, b, m, H, S, n, N, L) = z
    assert co[0][0] >= f[4][0] and min(co[0][1:]) >= 0
    (c2, c3) = fifth(*z, co)
    c3 = min(c3, third(z, co))
    return (f[4][0], -c2, -c3, -2 * m, l - 1)


def constraints(box, par, w, p, kind, modes=()):
    """Construct six lists, indexed by the two ranks of the marked edge."""
    E, J, U, W = par
    matching = kind != 'edge'
    z = reduced(box, W) if matching else parameters(box)
    l, u, a, b, m, H, S, n, _, L = z
    f, extra = build(box, w)
    co = [h[:3] for h in f[1:4]]
    assert min(co[0][0]-f[4][0], *co[0][1:]) >= 0
    coeff = marked(S, n, L, par, frozen(p), matching)
    if kind == 'concentration':
        joint = concentration(f, z)
    else:
        second, third_cap = fifth(*z, co)
        if kind != 'wide':
            second = min(second, coef2(z, co, E))
            def bound(lower, other):
                cap = min(third_cap, limited(z, co, min(U, S-other)))
                return min(cap, coef3(z, co, lower)) if lower >= Q(3, 20) else cap
            inside, outside = bound(E, J), bound(J, E)
        else:
            assert not modes
            inside = outside = third_cap
        for j in modes:
            assert type(j) is int and j in (2, 3)
            value = balance(z, co, W, j)
            if j == 2:
                second = min(second, value)
            else:
                inside, outside = min(inside, value), min(outside, value)
    all_rows = []
    for i, C in enumerate(coeff):
        direct = [(*row, *f[1][3:]) for row in C]
        swapped = tuple(sorted(5-k if k >= 2 else k for k in EDGES[i]))
        m1, m2, _ = coeff[EDGES.index(swapped)][0]
        direct.append((m1, m2, m2-Q(1061, 1000), *f[1][3:]))
        if kind != 'concentration':
            c3 = inside if 3 in EDGES[i] else outside
            joint = (f[4][0], -second, -c3, -2*m, l-1)
        all_rows.append([*f, *direct, joint])
    return all_rows, extra


def check(F, extra, theta, d, mode, diff=0):
    bags = shapes(extra, theta, d, mode)
    peak = 0
    for ((i, k), (j, l)) in combinations_with_replacement(bags, 2):
        (V, W) = (bags[i, k], bags[j, l])
        for perm in permutations(range(4)):
            if mode and perm[k] != l:
                continue
            if {perm[x] for x in EDGES[i]} != set(EDGES[j]):
                continue
            peak = max(peak, compare(V, W, perm, F[i], F[j], diff))
    return peak


def strongcheck(F, extra, theta, coef):
    groups = {}
    for (i, rows) in enumerate(F):
        (a, b, c, z) = rats(theta[i])
        sup = [*extra, (a, b, c, -1, z)]
        groups[i] = (Block(sup), rows)
        groups[i + 6] = (Block(sup), [*rows, (*coef, *rows[1][3:])])
    peak = 0
    for i in range(6):
        for j in range(i, 12):
            (V, f) = groups[i]
            (B, g) = groups[j]
            for perm in permutations(range(4)):
                if (min(perm[:2]) >= 2) != (j >= 6):
                    continue
                if {perm[x] for x in EDGES[i]} != set(EDGES[j % 6]):
                    continue
                peak = max(peak, compare(V, B, perm, f, g))
    return peak


def free_check(f, e, c, w, D, theta, spec, per):
    bags = {}
    assert len(theta) == (4 if spec else 1)
    for h in [0, 4] if not per else [0]:
        for j in range(4 if spec else 1):
            (a, b, r, d) = rats(theta[j])
            rules = e + ([*event(j, w, D)] if spec else [(0, 0, w, -1, -D)])
            rules.append(tuple((v * (-1) ** per for v in (a, b, r, -1, d))))
            bags[j + h] = Block(rules)
    peak = 0
    for (i, V) in bags.items():
        for (j, B) in bags.items():
            if j > i or j >= 4:
                continue
            for pm in permutations(range(4)):
                if spec and pm[i % 4] != j:
                    continue
                if per and pm[0] != 0:
                    continue
                if not per and (min(pm[:2]) >= 2) != (i >= 4):
                    continue
                peak = max(peak, compare(V, B, pm, f + [c] if i >= 4 else f, f))
    return peak


def central(f, extra, theta, coef, N, diff=0):
    groups = {}
    for (i, rows) in enumerate(f):
        (a, b, c, z) = rats(theta[i])
        sup = [*extra, (a, b, c, -1, z)]
        groups[i] = (Block(sup), rows)
        for j in range(1, N + 1):
            k = i + 6 * j
            groups[k] = (Block(sup), [*rows, (*coef[k], *rows[1][3:])])
    peak = 0
    for (i, (V, r)) in groups.items():
        for (j, (B, g)) in groups.items():
            if i < j or i // 6 + j // 6 not in (0, N):
                continue
            for perm in permutations(range(4)):
                if (min(perm[:2]) >= 2) != (i >= 6):
                    continue
                if {perm[x] for x in EDGES[i % 6]} != set(EDGES[j % 6]):
                    continue
                peak = max(peak, compare(V, B, perm, r, g, diff))
    return peak


# Four anchors. The ellipsoid tangent is generated inside compare.


FEE = [(x,) + (0,) * 28 for x in (0, 0, 0, 1177839, 753520, 325108, 1030307, 0, 0)]
OPT = [20500000, 53100000, 4500000]
ONE = [[53588057, 60094986, 32906781, -5439614]]
TWO = [[44232571, 48446857, 22459314, -1421771], [46355365, 43094708, 22857886, -495], [56575429, 61393598, 30840686, -3622451], [58346857, 61228636, 30840686, -3541247]]


def tetra(_):
    L = Q('.3614')
    (fee, opt, one, two) = (FEE, OPT, ONE, TWO)
    assert Q(1, 3) < L < Q(3, 8)
    delta = Q(3, 8) - L
    assert delta < (6 * L - 2) ** 2
    S = 16 * delta / (1 - 8 * delta)
    assert 0 < S < 1 and fee is not None
    co = tilt(S, S, L, witness=fee)
    for j in range(3):
        c = (co[0][j] + 2 * co[2][j]) / 3
        assert c > 0 and c * c >= Q(1, 16) * Q((j + 1) * (3 - j), 4)
    base = [(*row, 0, L - 1) for row in co]
    (w, D, s) = rats(opt)
    assert w > 0 and s >= 0 and (len(one) == 1) and (len(two) == 4)
    peak = 0
    for special in (0, 1):
        for outer in (0, 1):
            blocks = {}
            for (j, theta) in enumerate(two if special else one):
                (a, b, c, d) = rats(theta)
                rows = [tuple((t * (-1) ** outer for t in (a, b, c, -1, d)))]
                if special:
                    rows.extend(event(j, w, D))
                    rows.append((0, 0, 0, -1, -Q(1, 2)))
                else:
                    rows.append((0, 0, w, -1, -D))
                if special and outer and (j == 1):
                    blocks[j, 1] = Block(rows + [(1, -s, 0, 0, 0)])
                    rows.append((-1, s, 0, 0, 0))
                blocks[j, 0] = Block(rows)
            for ((a, i), (b, j)) in combinations_with_replacement(blocks, 2):
                P = blocks[a, i]
                R = blocks[b, j]
                for pm in permutations(range(4)):
                    if outer and pm[i] != j:
                        continue
                    if special and pm[a] != b:
                        continue
                    peak = max(peak, compare(P, R, pm, base, base, ellipsoid=True))
    return peak


# Height and matching tests for the upper band.

def upper_edge2(row):
    box, par, theta, w, p = row
    F, e = constraints(box, rats(par[:4]), w, p, 'edge')
    return max(check(F, e, theta, rats(par[4:]), mode) for mode in (0, 1))


def upper_high(row):
    box, flag, theta, w = row
    assert type(flag) is int and flag in (0, 1)
    f, e = build(box, w)
    if flag:
        f.append(concentration(f, parameters(box)))
    return simple(f, e, theta)


def width(row, kind):
    box, par, w, p, cut, sets = row
    par = rats(par)
    if len(par) == 2:
        assert kind == 'edge'
        E, U = par
        assert E <= U
        par = (E, 0, U, 1)
    assert len(sets) == (2 if cut else 1)
    modes = (2, 3) if kind == 'matching' and par[3] <= Q('.22') else ()
    F, e = constraints(box, par, w, p, kind, modes)
    peak = 0
    for i, (theta, d) in enumerate(sets):
        f, extra = part(F, e, cut, 1-2*i)
        for mode in (0, 1):
            peak = max(peak, check(f, extra, theta, rats(d), mode))
    return peak


def upper_edge(row):
    return width(row, 'edge')


def free_rows(box, par, w, p):
    (U, W) = par
    z = reduced(box, W)
    (l, u, a, b, m, H, S, n, N, L) = z
    (f, e) = build(box, w)
    co = [row[:3] for row in f[1:4]]
    assert co[0][0] >= f[4][0] and min(co[0][1:]) >= 0
    C = weak(S, n, L, par, p)
    (y2, y3) = fifth(*z, co)
    if W <= S:
        for j in (2, 3):
            t = balance(z, co, W, j)
            if j == 2:
                y2 = min(t, y2)
            else:
                y3 = min(t, y3)
    y3 = min(y3, limited(z, co, min(S, U)))
    f.append((f[4][0], -y2, -y3, -2 * m, l - 1))
    f.extend(((*row, *f[1][3:]) for row in C[0]))
    strong = (*C[1][1], *f[1][3:])
    return (f, e, strong)


def verify_free(rec):
    (box, par, w, p, wD, sets) = rec
    assert w is not None and p is not None
    (f, e, c) = free_rows(box, rats(par), w, frozen(p))
    (v, D) = rats(wD)
    assert v > 0 and len(sets) == 2
    return max((free_check(f if spec else flip(f), e if spec else flip(e), c if spec else flip([c])[0], v, D, sets[spec], spec, per) for spec in (0, 1) for per in (0, 1)))


def upper_low(row):
    return verify_free(row) if len(row[1]) == 2 else width(row, 'edge')


def upper_cut(row):
    if len(row[1]) == 2:
        assert row[1] == [12000000, 12000000]
        return verify_free(row)
    return width(row, 'matching')


def upper_star(row):
    box, par, theta, w, p, flag = row
    assert type(flag) is int and flag in (0, 1, 2)
    assert len(par) == 7 and len(theta) == 6
    W = rats(par[:4])[-1]
    F, e = constraints(box, rats(par[:4]), w, p, 'matching', (2, 3) if flag else ())
    d = rats(par[4:])
    outer = check(F, e, theta, d, 1)
    if flag == 2:
        return max(outer, strongcheck(F, e, theta, star(reduced(box, W), W)))
    return max(outer, check(F, e, theta, d, 0))


def upper_balance(row):
    assert row[-1] in (0, 1)
    return upper_star(row)


# Lower band. Two directional tests and a common witness.


def clip(j, w, D, b):
    rest = [k for k in (3, 2, 1, 0) if k != j]
    assert 0 <= 2 * b <= w
    for x in [(w - b, b, 0), (w - b, b / 2, b / 2), (w / 2, w / 2, 0), (w / 3, w / 3, w / 3)]:
        z = [(w * BASIS[j][m] - sum((c * BASIS[k][m] for (c, k) in zip(x, rest)))) / 4 for m in range(3)]
        yield (*z, -1, D - upper(1 + w * w + sum((c * c for c in x))))


def extend(row):
    assert len(row) in (6, 7)
    (lo, hi, U, W, p, param) = row[:6]
    assert p is not None
    boost = len(row) == 7
    (a, b, U, W) = rats([lo, hi, U, W])
    assert 0 < a < b and 0 < U <= W <= 1 and (len(param) == 49)
    u = Q(363, 1000)
    l = Q(3625, 10000)
    L = l - b * b
    S = 16 * (Q(3, 8) - L) / (1 - 8 * (Q(3, 8) - L))
    assert S < 1
    if boost:
        assert row[6] is not None
        (fx, _, cx) = free_rows([36250000, 36300000, lo, hi, 0, 61000000], (U, W), row[6], frozen(p))
        co = [[r[:3] for r in fx[-3:]]]
        assert fx[-4][3] <= 0 and fx[4][3] <= 0
        more = [(*h[:3], h[3] - a - b, h[4] - h[3] * a + a * a - (b - a) * Q(4, 5)) for h in (fx[-4], fx[4])]
    else:
        co = weak(S, S, L, (U, W), frozen(p))
    rates = rats(param)
    H = rates[44]
    peak = 0
    for r in range(2):
        sig = 1 - 2 * r
        f = (0, 0, 0, -sig * (a + b), a * a - u - Q(61, 100) * (b - a))
        base = [f] + [(*row, 0, L - 1) for row in co[0]]
        if boost:
            base += [(*h[:3], h[3] * sig, h[4]) for h in more]
        dep = H if r == 0 else 1 - H
        s = rates[45 + r]
        assert s >= 0
        for special in (0, 1):
            i = r ^ special
            (w, D, c) = (rates[40 + i], rates[42 + i], rates[47 + i])
            assert w > 0 and 0 <= 2 * c <= w
            for outer in (0, 1):
                blocks = {}
                for j in range(4 if special else 1):
                    off = 20 * r + 4 * (special + j)
                    (A, B, C, E) = rates[off:off + 4]
                    rows = [tuple((t * (-1) ** outer for t in (A, B, C, -1, E)))]
                    if special:
                        rows.extend(clip(j, w, D, c))
                        rows.append((0, 0, 0, -1, -dep))
                    else:
                        rows.append((0, c, w, -1, -D))
                    if special and outer and (j == 1):
                        blocks[j, 1] = Block(rows + [(1, -s, 0, 0, 0)])
                        rows.append((-1, s, 0, 0, 0))
                    blocks[j, 0] = Block(rows)
                    if boost and (not outer):
                        blocks[j + 4, 0] = Block(rows)
                for ((ac, i0), (bc, j)) in [(i, j) for i in blocks for j in blocks if j[0] < 4 and (i[0] >= 4 or i <= j)]:
                    P = blocks[ac, i0]
                    R = blocks[bc, j]
                    for pm in permutations(range(4)):
                        if outer and pm[i0] != j:
                            continue
                        if special and pm[ac % 4] != bc:
                            continue
                        if boost and (not outer) and ((min(pm[:2]) >= 2) != (ac >= 4)):
                            continue
                        peak = max(peak, compare(P, R, pm, base + [(*cx[:3], 0, L - 1)] if ac >= 4 else base, base))
    return peak


def lower_low(row):
    return extend(row) if type(row[0]) is int else width(row, 'matching')


def lower_ends(record):
    tag, row = record
    if tag == 'extend':
        return extend(row)
    if tag in ('base1', 'base2'):
        return upper_high(row)
    if tag == 'dual':
        return width(row, 'matching')
    if tag == 'marked':
        return width(row, 'concentration')
    assert tag == 'free'
    box, par, flag, theta, w, p = row
    assert type(flag) is int and flag in (0, 1)
    par = rats(par)
    z = reduced(box, par[-1])
    f, e = build(box, w)
    if flag:
        f.append(concentration(f, z))
    g = weak(z[6], z[7], z[-1], par, frozen(p))
    f.extend((*r, *f[1][3:]) for r in g[0])
    return simple(f, e, theta)


# Complementary central layers with optional vertical translation.


def grid(z, par, f, P, N, gap, witness):
    (l, u, a, b, m, H, S, n, _, L) = z
    W = par[-1]
    assert type(N) == int and 1 <= N <= 12 and (type(gap) == int) and (gap > 0)
    assert 0 < W <= 1 and 0 < S <= Q(2, 5) and (0 <= P <= W)
    rem = polar(S, n, L, par, witness, 'remainder')
    W = min(S, W)
    lo = 16 * (Q(3, 8) - u + a * a)
    M = max(lo / 2 - 2 * W, -W, -S / 2)
    penalty = W * W / (16 * (1 - S) * root(1 - S))
    (E, J, U, _) = par
    d = max(0, 2 * E - W)
    P = max(P, E + J)
    extra = {}
    for i in range(6):
        for j in range(1, N + 1):
            b = max(root(1 + M) - penalty, root(1 + lo / 2 - 2 * W + d * d * (1 / (1 + S) - 1 / (4 * (1 - S))) / 4))
            offset = Q(gap * (2 * j - 1 - N), 2 * 10 ** 8)
            if i in (0, 5):
                b = max(b, root(1 + max(-S / 6, P - S / 2, P / 2 - W)) - penalty)
                offset += (f[i][6][1] - f[5 - i][6][1]) / 2
            y = b / upper(2) + offset
            extra[i + 6 * j] = (y / 2 + rem[i][0], y, y / 2 + rem[i][1])
    return extra


def pick(rows, v, diff):
    if not diff:
        return rows
    q = list(rows)
    for i in (0, 4, 9, 10):
        factor = Q(1, 2) if i == 10 else 1
        m = 0 if i == 10 else -Q(q[i][3], 2)
        t = max(0, min(diff, v[3] - m))
        (x, y, z, a, b) = q[i]
        q[i] = (x, y, z, a - 2 * factor * t, b + factor * t * (2 * m + t))
    return q


def lower_layers(row):
    box, par, theta, w, p, s, layers, gap, modes, P, *flag = row
    assert flag in ([], [1]) and len(par) == 7 and par[4] == 0 and len(theta) == 6
    assert type(P) is int and type(modes) is list
    pr = rats(par[:4])
    z = reduced(box, pr[3])
    l, u, a, b = z[:4]
    shift = b-a if flag else 0
    kind = 'wide' if z[6] > Q(7, 20) else 'matching'
    F, e = constraints(box, pr, w, p, kind, modes)
    for rows in F:
        # Index 5 is the first marked anchor. Add its average with the original sphere.
        A, B, C, D, _ = rows[5]
        rows.append((A/2, B/2, C/2, D/2, -Q(1, 2)-(b-a)*upper(u)/2))
        if shift:
            for i in (1, 2, 3, 5, 6, 7, 8):
                rows[i] = (*rows[i][:3], 2*a, l-1+a*a-b*b)
            rows[10] = (*rows[10][:3], a, (a*a-b*b-1)/2)
    co = grid(z, pr, F, Q(P, UNIT), layers, gap, frozen(s))
    return max(central(F, e, theta, co, layers, shift),
               check(F, e, theta, rats(par[4:]), 1, shift))


# Coverage of the closed parameter ranges. The next three tables index
# height intervals by exactly the conditions used in the corresponding rows.


UPPER_LOW = {
    (20000000,35000000):(2730000,4000000),
    (14000000,20000000):(4000000,4500000),
    (14000000,0,20000000,35000000):(4000000,4500000),
    (10000000,6000000,14000000,35000000):(4000000,4500000),
    (12000000,12000000):(4500000,4800000),
    (11000000,11000000):(4800000,5500000),
}


def cover_upper_low(data):
    seg = {par: [] for par in UPPER_LOW}
    for (box, par, *_) in data:
        assert all((type(x) is int for x in box + par))
        assert len(box) == 6 and box[:2] == [36300000, 36400000] and (box[4:] == [0, 61000000])
        key = tuple(par)
        (lo, hi) = UPPER_LOW[key]
        assert lo <= box[2] < box[3] <= hi
        seg[key].append(box[2:4])
    for (key, (lo, hi)) in UPPER_LOW.items():
        start = lo
        for (a, b) in sorted(seg[key]):
            assert a <= start
            start = max(start, b)
        assert start == hi


LOWER_LOW = {
    (20000000,35000000):(3300000,4200000),
    (15000000,35000000):(4200000,4500000),
    (15000000,16000000):(4500000,5050000),
    (20000000,0,35000000,35000000):(3300000,5050000),
    (15000000,0,20000000,35000000):(4200000,5050000),
    (13000000,1000000,15000000,35000000):(4500000,5050000),
    (9000000,3000000,15000000,35000000):(4500000,5050000),
    (7000000,5000000,15000000,35000000):(4500000,5050000)}


def cover_lower_low(rows):
    intervals = {p: [] for p in LOWER_LOW}
    for row in rows:
        if type(row[0]) is int:
            (lo, hi, U, W) = row[:4]
            assert all((type(x) is int for x in row[:4]))
            key = (U, W)
            if lo >= 4500000:
                assert U == 15000000 and W >= 16000000
                key = (15000000, 16000000)
        else:
            (box, par) = row[:2]
            assert len(par) == 4 and len(box) == 6 and all((type(x) is int for x in box + par))
            assert box[:2] == [36250000, 36300000] and box[4:] == [0, 61000000]
            (lo, hi) = box[2:4]
            key = tuple(par)
        (left, right) = LOWER_LOW[key]
        assert left <= lo < hi <= right
        intervals[key].append((lo, hi))
    for (p, spans) in intervals.items():
        (a, b) = LOWER_LOW[p]
        for (lo, hi) in sorted(spans):
            assert lo <= a, (p, a, lo)
            a = max(a, hi)
        assert a == b, (p, a, b)


LOWER_ENDS = {
    ('extend',(14000000,)):(5050000,5150000),
    ('extend',(12500000,)):(5150000,5300000),
    ('base1',()):(8600000,11975000),
    ('base2',()):(12800000,15200000),
    ('dual',(20000000,0,35000000,35000000)):(5050000,7800000),
    ('marked',(20000000,0,40000000,40000000)):(7800000,8600000),
    ('free',(20000000,22000000)):(8000000,8600000),
    ('marked',(11000000,2000000,20000000,40000000)):(8000000,8600000),
    ('free',(30000000,80000000)):(11975000,12800000),
    ('marked',(30000000,0,80000000,80000000)):(11975000,12800000),
}


def cover_lower_ends(records):
    spans = {key: [] for key in LOWER_ENDS}
    for (tag, row) in records:
        if tag == 'extend':
            assert len(row) == 7 and all((type(x) is int for x in row[:4]))
            (a, b, U, W) = row[:4]
            t = 14000000 if a < 5150000 else 12500000
            assert t <= U <= W <= 35000000
            key = (tag, (t,))
            assert LOWER_ENDS[key][0] <= a < b <= LOWER_ENDS[key][1]
            spans[key].append((a, b))
            continue
        box = row[0]
        assert len(box) == 6 and all((type(k) is int for k in box))
        assert box[:2] == [36250000, 36300000] and box[4:] == [0, 61000000]
        if tag in ('base1', 'base2'):
            assert len(row) == 4
            p = ()
        else:
            assert len(row) == 6 and all((type(k) is int for k in row[1]))
            assert row[4] is not None and row[5] is not None
            assert tag == 'free' or (row[2] is not None and row[3] is not None)
            p = tuple(row[1])
        key = (tag, p)
        (a, b) = LOWER_ENDS[key]
        assert a <= box[2] < box[3] <= b
        spans[key].append(box[2:4])
    for (key, (left, right)) in LOWER_ENDS.items():
        for (a, b) in sorted(spans[key]):
            assert a <= left, (key, left, a)
            left = max(left, b)
        assert left == right, (key, left, right)


BOXES = {
    'upper_edge2': (36300000, 36400000, 6400000, 8000000, 0, 61000000),
    'upper_high': (36300000, 36400000, 8000000, 15200000, 0, 61000000),
    'upper_edge': (36300000, 36400000, 2730000, 6400000, 20000000, 35000000),
    'upper_balance': (36300000, 36400000, 6400000, 8000000, 0, 61000000),
    'upper_star': (36300000, 36400000, 5200000, 6400000, 0, 61000000),
    'upper_cut': (36300000, 36400000, 4500000, 5200000, 0, 61000000),
    'lower_layers': (36250000, 36300000, 5050000, 8000000, 0, 61000000),
}


def cover_matching(name, rows, cell):
    _, u, a, b, _, _ = cell
    start = (16*((37500000-u)*UNIT + a*a))//(3*UNIT)
    end = 35000000
    if name == 'upper_balance':
        start = 8000000
    elif name == 'upper_star':
        if b <= 5500000:
            start = max(start, 11000000)
    elif name == 'upper_cut':
        start = 12000000 if b <= 4800000 else 11000000
    else:
        assert name == 'lower_layers'
        end = 36000000
        if b <= 5300000:
            start = max(start, 12500000 if b > 5150000 else 14000000)
    assert 0 < start < end
    limits = []
    for row in rows:
        P = row[9] if name == 'lower_layers' else 0
        if name == 'upper_cut' and len(row[1]) == 2:
            E = J = 0
            U, W = row[1]
        else:
            E, J, U, W = row[1][:4]
        assert all(type(x) is int for x in (P, E, J, U, W))
        cap = W if U >= 20000000 else min(W, U)
        limits.append((P, E, J, cap))
    cuts = sorted({start, end} | {v for P, _, _, C in limits for v in (P, C) if start < v < end})
    for lo, hi in zip(cuts, cuts[1:]):
        # At lo cover the smaller edge of a maximizing matching.
        pos = max(0, lo-20000000)
        spans = sorted((J, lo-E) for P, E, J, C in limits if P <= lo and hi <= C and E+J <= lo)
        for x, y in spans:
            if x <= pos:
                pos = max(pos, y)
        assert 2*pos >= lo, ('matching gap', name, cell, lo, hi, pos)
    return len(cuts)-1


def cover_boxes(name, rows):
    target = BOXES[name]
    extra = {'upper_star': [5500000], 'upper_cut': [4800000],
             'lower_layers': [5150000, 5300000]}.get(name, [])
    entries = []
    for row in rows:
        box = row[0]
        assert len(box) == 6 and all(type(x) is int for x in box)
        if name == 'upper_edge2':
            assert row[1][:4] == [20000000, 0, UNIT, UNIT] and len(row[1]) == 7
        if name == 'upper_edge':
            assert box[4:] == [0, 61000000] and len(row[1]) == 2
            assert all(type(x) is int for x in row[1])
            box = box[:4] + row[1]
        else:
            assert all(target[k] <= box[k] < box[k+1] <= target[k+1] for k in (0, 2, 4))
        entries.append((box, row))

    def visit(active, cell):
        assert active, ('uncovered', name, cell)
        k = len(cell)
        if k == 6:
            if name in ('upper_edge2', 'upper_edge', 'upper_high'):
                return 1
            return cover_matching(name, [r for _, r in active], cell)
        lo, hi = target[k:k+2]
        cuts = {lo, hi} | {x for box, _ in active for x in box[k:k+2] if lo < x < hi}
        if k == 2:
            cuts.update(extra)
        points = sorted(cuts)
        return sum(visit([(b, r) for b, r in active if b[k] <= x and y <= b[k+1]], cell + [x, y])
                   for x, y in zip(points, points[1:]))
    return visit(entries, [])


def read_data():
    data = json.loads((HERE/'threshold.json').read_text(encoding='ascii'))
    # Sparse integer vectors. Bit i selects position i in the dense array.
    vectors = []
    for n, h, *values in data.pop('vectors'):
        mask = int(h, 16)
        assert type(n) is int and 0 < n <= 56 and 0 <= mask < (1 << n)
        assert all(type(x) is int and x > 0 for x in values)
        v = [0]*n
        for i, x in zip((j for j in range(n) if (mask >> j) & 1), values, strict=True):
            v[i] = x
        vectors.append(v)

    def expand(x):
        if isinstance(x, list):
            return [expand(child) for child in x]
        if isinstance(x, dict):
            assert set(x) == {'v'} and type(x['v']) is int and 0 <= x['v'] < len(vectors)
            return vectors[x['v']]
        assert type(x) in (str, int)
        return x

    assert set(data) == set(BOXES) | {'upper_low', 'lower_low', 'lower_ends'}
    groups = {name: expand(rows) for name, rows in data.items()}
    for name in BOXES:
        print(name, cover_boxes(name, groups[name]), 'closed cells', flush=True)
    cover_upper_low(groups['upper_low'])
    cover_lower_low(groups['lower_low'])
    cover_lower_ends(groups['lower_ends'])
    return groups


CHECKS = (tetra, upper_edge2, upper_high, upper_edge, upper_low, upper_balance,
          upper_star, upper_cut, lower_low, lower_ends, lower_layers)


def main():
    workers = int(os.environ.get('THRESHOLD_WORKERS', '1'))
    assert 1 <= workers <= 8
    groups = read_data()
    groups['tetra'] = [None]
    worst = 0
    with tempfile.TemporaryDirectory(dir=HERE) as directory:
        lib = Path(directory)/('threshold.dll' if os.name == 'nt' else 'threshold.so')
        env = dict(os.environ, TEMP=directory, TMP=directory, TMPDIR=directory)
        subprocess.run(['rustc', '--edition=2021', '-C', 'opt-level=3', '-C', 'overflow-checks=yes',
                        '--crate-type=cdylib', str(HERE/'threshold.rs'), '-o', str(lib)],
                       check=True, cwd=directory, env=env)
        # Worker exit releases the shared library before temporary-file cleanup.
        with ProcessPoolExecutor(max_workers=workers, initializer=load_engine, initargs=(lib,)) as pool:
            for check_group in CHECKS:
                name = check_group.__name__
                rows = groups[name]
                peak = 0
                for i, value in enumerate(pool.map(check_group, rows), 1):
                    assert type(value) is int and 0 < value < DENOM, (name, i)
                    peak = max(peak, value)
                    if i % 100 == 0:
                        print(name, i, 'of', len(rows), flush=True)
                assert rows and i == len(rows)
                worst = max(worst, peak)
                print('PASS', name, len(rows), 'rows max numerator', peak, 'denominator', DENOM, flush=True)
    print('PASS threshold max numerator', worst, 'denominator', DENOM)


if __name__ == '__main__':
    main()
