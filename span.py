"""Exact transfer bounds for the deleted contact, for .030 <= h <= .090."""
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import edge_cases
import mixtures
import poles
import threshold as th
from threshold import root

assert HERE == edge_cases.HERE == mixtures.HERE == poles.HERE == th.HERE
assert th.UNIT == 10**8 and th.DENOM == 2**56
EPS = (132, 145, 155, 185, 185, 180, 196, 202, 207, 210, 203, 205,
       207, 207, 198, 197, 193, 190, 181, 176, 171, 166, 165, 162)
assert EPS[:20] == edge_cases.EPS == mixtures.EPS


def epsilon(a, b):
    """Minimum in thousandths over grid intervals with positive-length overlap."""
    assert type(a) is type(b) is int and 3000000 <= a < b <= 9000000
    left, right = (a-3000000)//250000, (b-1-3000000)//250000
    assert 0 <= left <= right < len(EPS)
    return min(EPS[left:right+1])


def make_box(lo, hi, a, b):
    """For M <= .20. Radius endpoints in 1e-4, heights in 1e-8."""
    assert type(lo) is type(hi) is int and 3610 <= lo <= hi <= 3615
    eps = Q(epsilon(a, b), 1000)
    box = [lo*10000, hi*10000, a, b, 0, 61000000]
    z = th.parameters(box)
    assert z is not None
    g, h = 1-2*z[0], z[2]
    cap = g/2+h*h/(g+2*h*h)
    assert 0 < cap < Q(167, 1000) < Q(7, 40) < Q(1, 5)
    assert z[4] == h*(1/cap-1)
    box[4] = (z[4]+eps*h)*th.UNIT//1
    assert 0 < box[4] <= box[5]
    return box


def ratios():
    """Check the sharpened height transfer on [.030, .090]."""
    def up(x):
        return Q(ceil(10**10*x), 10**10)

    def down(x):
        return Q(10**10*x//1, 10**10)

    lo, hi = Q('.361'), Q('.3625')
    g0, G = 1-2*hi, 1-2*lo
    assert len(EPS) == 24 and len(poles.BOUNDS) == 25
    gmin, hmax = Q('.277'), Q('.090')
    assert G/2+hmax**2/(gmin+2*hmax**2) < Q('.167')
    assert Q(1, 2)-(hmax/gmin)**2 > 0
    assert 1/Q('.167')-1-2*hmax**2/(gmin*(gmin/2)**2) > 0
    ratios = []
    for j, t in enumerate(EPS):
        a, b, eps = Q(12+j, 400), Q(13+j, 400), Q(t, 1000)
        assert epsilon(int(a*th.UNIT), int(b*th.UNIT)) == t
        cap = G/2+b*b/(g0+2*b*b)
        low = g0/(g0/2+b*b/(g0+2*b*b))-1
        high = G/(G/2+a*a/(G+2*a*a))-1
        assert 0 < low <= high < 1
        gap = Q(3, 8)-lo+b*b
        S = 16*gap/(1-8*gap)
        assert 0 < S < Q(1, 2) and lo-b*b > Q(1, 3)
        E = 2*G*eps*(1+cap*eps)
        B = E+S*S
        for _ in range(6):
            B = up(E+B*B/(1-S*S))
        assert 0 < 2*B < low*low and B < 1-S*S
        Y, Z = up(B/(low+root(low*low-2*B))), Q(1)
        for _ in range(10):
            Z = max(Z, down(((1+low)*(1-S)-Y/Z)/(1-S*S/3)))
            den = 2*low-(1+2/(Z*Z*(1-S)))*Y
            assert den > 0
            Y = min(Y, up(E/(den+2*g0*eps)))
        L, H = 1-high, 1-low+Y
        assert 4*Q('.10')**2 <= L <= H <= 4*Q('.35')**2
        feasible = [q for i, q in enumerate(poles.BOUNDS, 10)
                    if 4*Q(i, 100)**2 <= H and 4*Q(i+1, 100)**2 >= L]
        assert feasible
        cost = Y/Z/Q(min(feasible), 10000)
        assert 0 < cost <= 1
        ratios.append(ceil(10**8*cost))
    assert max(ratios[:20]) == 99999243
    assert ratios[20:] == [99217839, 99571687, 99999934, 99279802]
    return tuple(ratios)
