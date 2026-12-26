"""Exact bounds for two five-contact partitions. Python 3.9+."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O or -OO")

# 10000 ell, 10000 mu, feasible bases, ceiling of 10^8 times the maximum
WEIGHTS = (
    (3610, 1800, 50, 99764808),
    (3600, 1825, 50, 99823372),
    (3590, 1850, 50, 99967736),
    (3580, 1885, 51, 99895172),
    (3570, 1915, 51, 99947138),
    (3560, 1950, 51, 99910696),
    (3550, 1980, 48, 99938641),
    (3545, 2000, 48, 99848971),
)
# 10000 ell, 10000 U, 10000 m, feasible bases, ceiling as above
EDGES = (
    (3610, 3625, 2000, 50, 99915748),
    (3600, 3625, 1900, 50, 99898633),
    (3590, 3625, 1800, 51, 99929570),
    (3580, 3625, 1700, 51, 99996538),
    (3570, 3580, 1600, 51, 99578236),
    (3560, 3625, 1500, 51, 99714455),
    (3550, 3625, 1400, 50, 99524391),
    (3540, 3625, 1300, 43, 99491909),
    (3530, 3625, 1200, 43, 99661175),
)
U_MAX = F(3625, 10000)
C = F(63, 1000)
# Each tuple is 1000 t.
DIRECTIONS = {
    0: [(671, 0, 0, 0), (0, 548, 0, 0), (0, 0, 548, 0), (0, 0, 0, 671),
        (280, 312, 0, 0), (0, 280, 300, 0), (0, 0, 300, 240), (260, 0, 320, 0)],
    3: [(0, 0, 480, 40), (0, 0, 500, 0), (0, 155, 350, 0), (0, 285, 225, 0)],
    4: [(0, 0, 450, 70), (0, 0, 200, 250), (0, 0, 0, 370), (0, 240, 0, 210)],
}
J = range(1, 5)
B5 = [[5*min(i, j) - i*j for j in J] for i in J]
H5 = [[5 + 5*max(0, i+j-6) - i*j for j in J] for i in J]


def dot(x, y):
    assert len(x) == len(y) == 4
    return sum(a*b for a, b in zip(x, y))


def apply(matrix, x):
    return [dot(row, x) for row in matrix]


def lo(x):
    assert isinstance(x, (int, F)) and x >= 0
    return F(isqrt((x.numerator * 10**18) // x.denominator), 10**9)


def hi(x):
    return lo(x) + F(1, 10**9)


def chord(dm, dp):
    assert 0 < dm < 1 and 0 < dp < 1
    b = (lo(1+dp) - lo(1-dm))/(dm+dp)
    a = lo(1-dm) + b*dm
    assert a > b > 0
    T = 1/(4*b) + b - a
    assert T >= 0
    return a, b, T, a+T/2


def scale(value):
    return (lo(2) if value >= 0 else hi(2))*value


def weight_rows(ell, mu, k):
    """Return pairs (linear coefficients, right side), one per breakpoint."""
    G = 1 - 2*ell
    D = G/mu - 1
    eps = F(1, 5) - mu
    assert 0 < D < 1 and eps >= 0
    if k == 0:
        row = [-C*hi(2)*eps*(j + (1-lo(1-D))*hi(4*j*(5-j))) for j in J]
        return [(row, U_MAX)]

    assert k in (3, 4)
    n = 5-k
    a, b, T, p = chord(D, D)
    gamma = p - b
    assert T >= 0 and gamma > 0
    W = hi(F(k, 5*n) + 2*(1+C)*eps + (1+C)**2*20*eps**2)
    result = []
    for xi in (F(0), (1-5*mu)/mu, n*D):
        if xi > n*D:
            continue
        S = n*D - xi
        row = []
        for j in J:
            q = 1 - F(j, 5)
            delta = max(0, j-k)
            L = j*mu + (max(0, 1-5*mu-mu*xi) if j >= k else 0)
            F_j = q*(j*G-L)/mu - j*(S-delta*D)/5
            value = ((1+C)*gamma*L + (b-C*gamma)*j/5 - p*delta/n
                     - b*q*S/n - b*C*F_j/5 - T*W*hi(j*q)/2)
            row.append(scale(value))
        result.append((row, 1-ell-C*(1+S/n-5*G)/5))
    return result


def edge_rows(ell, U, m, k):
    """Return one pair after taking column minima over 192 intervals."""
    if k == 0:
        return [([0]*4, U)]
    assert k in (3, 4)
    G = 1-2*ell
    mu = (1-2*U-m)/(1-m)
    assert 0 < mu <= F(1, 5) <= G
    n = 5-k
    D = min(G/mu-1, 4*m)
    assert 0 < D < 1
    a, b, T, p = chord(min(D, 12*m/5), min(D, 7*m/5))

    def group(j, size):
        """Slope and intercept of F_{j,size}."""
        if j == 0:
            return F(0), F(0)
        if j == size:
            return F(1), F(0)
        t = G-j*m*mu
        assert 0 < j < size and t > 0
        v = (1-m)*mu/t
        return 1/(1+v), (v*j*mu-(size-j)*t)/(1+v)

    K = [F(0)]
    for j in J:
        slope, intercept = group(j, 5)
        K.append(max(j*mu, 1-(5-j)*G, slope+intercept))
    K.append(F(1))
    e2 = sum((s-t)**2 for s, t in zip(K, K[1:])) - F(1, 5)
    W = hi(F(k, 5*n) + 2*(F(1, 5)-K[n]/n) + e2)
    cap = min(D, k*m)
    rows = []
    for i in range(192):
        x, y = cap*i/192, cap*(i+1)/192
        t = x // m
        z = x-t*m
        assert 0 <= t < k and 0 <= z < m
        L0 = K[k]
        for A, B in [group(t, k), (0, K[t])]:
            for A1, B1 in [group(t+1, k), (0, K[t+1])]:
                slope = (m-z)*A + z*A1
                intercept = (m-z)*B + z*B1
                assert n*slope < 1
                L0 = max(L0, (1-n*G+n*intercept)/(1-n*slope))
        row = []
        for j in J:
            q = 1 - F(j, 5)
            delta = max(0, j-k)
            slope, intercept = group(min(j, k), k)
            L = max(K[j], L0+delta*mu-max(0, k-j)*G, slope*L0+intercept+delta*mu)
            if j > k:
                L = max(L, 1-G+mu*max(0, 2*x-3*m))
            loss = min(q*y, j*m-j*x/5) if j <= k else q*y
            value = (p-b)*L + b*j/5 - p*delta/n - b*loss - T*W*hi(j*q)/2
            if j == k:
                value = max(value, (a-b)*L + b*j/5 - b*loss - T*n*e2/4)
            row.append(scale(value))
        rows.append(row)
    return [([min(col) for col in zip(*rows)], 1-ell)]


def halfspaces(ell, candidates):
    """A row (a1,a2,a3,a4,h) represents a.z <= h."""
    rows = [tuple(-int(i == j) for i in J) + (0,) for j in J]
    for k, directions in DIRECTIONS.items():
        choices = candidates(k)
        for direction in directions:
            t = [F(i, 1000) for i in direction]
            Bt = [x/5 for x in apply(B5, t)]
            Q = dot(t, Bt)
            h = F(((ell if k == 0 else 1-ell) + Q)*10000 // 1, 10000)
            assert Q > 0 and h > 0 and all(h >= rhs for _, rhs in choices)
            cuts = []
            for row, rhs in choices:
                s = lo((h-rhs)/Q)
                cuts.append([(a+2*s*v)/h for a, v in zip(row, Bt)])
            rows.append(tuple(min(col)*10**7 // 1 for col in zip(*cuts)) + (10**7,))
    assert len(rows) == 20 and all(len(r) == 5 for r in rows)
    assert any(min(r) > 0 for r in rows)
    assert all(type(i) is int for r in rows for i in r)
    return rows


def minors(a, b):
    return [a[i]*b[j] - a[j]*b[i] for i, j in combinations(range(4), 2)]


def det(a, b, c, d):
    """Expand by the two leftmost columns."""
    x, y, z, t, u, v = minors(a, b)
    A, B, C0, D, E, F0 = minors(c, d)
    return x*F0 - y*E + z*D + t*C0 - u*B + v*A


def vertices(rows):
    """List the feasible bases, recording the vertex as x / p."""
    result = []
    for active in combinations(rows, 4):
        a, b, c, d, h = zip(*active)
        p = det(a, b, c, d)
        if p == 0:
            continue
        x = [det(h, b, c, d), det(a, h, c, d), det(a, b, h, d), det(a, b, c, h)]
        if p < 0:
            p, x = -p, [-i for i in x]
        if min(x) < 0 or any(dot(r[:4], x) > p*r[4] for r in rows):
            continue
        assert all(dot(r[:4], x) == p*r[4] for r in active)
        result.append((x, p, dot(x, apply(B5, x))))
        assert len(result) <= 200
    assert result
    return result


def maximum(points):
    best = F(0)
    for x, p, q in points:
        Hx = apply(H5, x)
        for y, t, r in points:
            best = max(best, F(q*t*t + r*p*p - 2*p*t*dot(Hx, y), 5*p*p*t*t))
    return best


def check(record, edges):
    *data, N, V = record
    ell, *params = (F(i, 10000) for i in data)
    if edges:
        U, m = params
        assert 0 < ell <= U <= U_MAX and 0 < m < F(1, 4)
        points = vertices(halfspaces(ell, lambda k: edge_rows(ell, U, m, k)))
    else:
        mu, = params
        assert 0 < ell <= U_MAX and 0 < mu <= F(1, 5)
        points = vertices(halfspaces(ell, lambda k: weight_rows(ell, mu, k)))
    upper = -((-maximum(points)*10**8) // 1)
    assert len(points) == N and upper == V and 0 < V < 10**8
    print(*data, len(points), upper)


if __name__ == "__main__":
    for record in WEIGHTS:
        check(record, False)
    for record in EDGES:
        check(record, True)
