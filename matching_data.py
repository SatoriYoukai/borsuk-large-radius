"""Read the last three tables. See Section 8 of extension.pdf."""
from pathlib import Path
import json

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

HERE = Path(__file__).resolve().parent


def load(name, count):
    data = json.loads((HERE/(name+'.json')).read_text(encoding='ascii'))
    assert type(data) is list and len(data) == count
    for row in data:
        assert type(row) is list and len(row) == 12
        assert all(type(t) is int for t in row[:10])
        i, a, b, P, U, W, E0, J0, l, u, vec, prices = row
        # Integer units are different in the three parts of a record.
        # a,b and vec use 10^-8. P,U,W,E0,J0 use 10^-3. l,u use 10^-4.
        assert (l, u, U) == (3620, 3623, 150) and 0 <= i < 34
        assert 4470000 <= a < b <= 8000000 and 0 < P <= W <= 300
        assert 0 <= J0 <= E0 <= U
        E, J = max(E0, P//2), max(J0, P-U)
        assert 0 < E <= U and 0 <= J <= E and E+J <= W
        size = 12 if name == 'oriented' else 6
        assert len(vec) == 4+16*size and all(type(x) is int for x in vec)
        if name == 'bridge':
            assert vec[:4] == [100000000, 0, 0, 0]
            assert 5200000 <= a < b <= 7600000 and W <= 140
            lines = 12
        elif name == 'oriented':
            assert (P, W) == (140, 160)
            lines = 11
        else:
            assert name == 'tail' and 160 <= P and W in (190, 300)
            lines = 11 if W <= 190 else 9
        assert len(prices) == size
        for group in prices:
            assert len(group) == lines
            for vector in group:
                assert type(vector) is list and len(vector) in (49, 63, 70, 77)
                assert all(type(t) is int and t >= 0 for t in vector)
                # The geometric checks determine the exact required length.
    return data


def tables():
    return load('tail', 52), load('oriented', 62), load('bridge', 258)
