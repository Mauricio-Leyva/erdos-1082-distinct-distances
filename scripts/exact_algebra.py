"""exact_algebra.py -- tiny stdlib-only exact arithmetic in cyclotomic fields.

We represent elements of Q(zeta_n) (zeta_n = exp(2*pi*i/n)) as integer
polynomials in zeta of degree < phi(n) modulo the cyclotomic polynomial
Phi_n(x).  For the Xichuan 42-point configuration all coordinates (multiplied
by 2) are short integer combinations of powers of zeta_84, so this gives a
completely exact equality test for distances and collinearity determinants.
"""
from __future__ import annotations
from itertools import combinations


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return poly_trim(out)


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
    return poly_trim(out)


def poly_divmod_monic(a, b):
    """Exact polynomial division a = q*b + r with b monic, integer coeffs."""
    a = list(a)
    b = poly_trim(b)
    assert b[-1] == 1
    db = len(b) - 1
    if len(a) - 1 < db:
        return [0], poly_trim(a)
    q = [0] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        c = a[i]
        if c:
            q[i - db] = c
            for j in range(db + 1):
                a[i - db + j] -= c * b[j]
    r = poly_trim(a[:db] if db > 0 else [0])
    return poly_trim(q), r


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


_cyclo_cache = {}


def cyclotomic(n):
    """Return integer coefficient list (low to high) of Phi_n(x)."""
    if n in _cyclo_cache:
        return _cyclo_cache[n]
    p = [0] * (n + 1)
    p[0] = -1
    p[n] = 1  # x^n - 1
    for d in divisors(n):
        if d < n:
            p, r = poly_divmod_monic(p, cyclotomic(d))
            assert r == [0]
    _cyclo_cache[n] = p
    return p


class CycloField:
    """Q(zeta_n) in power basis modulo Phi_n."""

    def __init__(self, n: int):
        self.n = n
        self.phi = cyclotomic(n)
        self.deg = len(self.phi) - 1
        assert self.phi[-1] == 1

    def reduce_list(self, coeffs):
        """Reduce integer list of length <= n (or arbitrary) mod Phi_n."""
        n = self.n
        deg = self.deg
        # first reduce exponents mod n using zeta^n = 1
        arr = [0] * max(n, len(coeffs))
        for i, c in enumerate(coeffs):
            if c:
                arr[i % n] += c
        # now degree < n, reduce mod Phi
        for i in range(len(arr) - 1, deg - 1, -1):
            c = arr[i]
            if c:
                # x^i = x^{i-deg} * (x^deg - (Phi - x^deg))
                for j in range(deg + 1):
                    arr[i - deg + j] -= c * self.phi[j]
                # arr[i] -= c*1
        return tuple(arr[:deg])

    def reduce(self, coeffs):
        return self.reduce_list(coeffs)

    # --- sparse polynomial helpers: dict exponent -> int coeff (mod n) ---
    def sparse_reduce(self, d):
        arr = [0] * self.n
        for e, c in d.items():
            arr[e % self.n] += c
        return self.reduce_list(arr)

    def sparse_mul(self, a, b):
        out = {}
        for ea, ca in a.items():
            for eb, cb in b.items():
                e = (ea + eb) % self.n
                out[e] = out.get(e, 0) + ca * cb
        return {e: c for e, c in out.items() if c}

    def sparse_add(self, a, b, sign=1):
        out = dict(a)
        for e, c in b.items():
            out[e] = out.get(e, 0) + sign * c
        return {e: c for e, c in out.items() if c}

    def zpow(self, k, coeff=1):
        return {k % self.n: coeff}

    def one(self):
        return tuple([1] + [0] * (self.deg - 1))

    def zero(self):
        return tuple([0] * self.deg)

    def from_int(self, k):
        return tuple([k] + [0] * (self.deg - 1))


def test_cyclotomic_basic():
    f = CycloField(84)
    assert f.deg == 24
    assert f.sparse_reduce(f.zpow(84)) == f.one()
    # i = zeta_84^21 has i^2 = -1
    i_elem = f.sparse_reduce(f.zpow(21))
    i2 = f.reduce([0] * 0)  # dummy
    assert f.sparse_reduce(f.sparse_mul(f.zpow(21), f.zpow(21))) == f.reduce_list(
        [-1] + [0] * 83
    )
    # zeta^42 = -1
    assert f.sparse_reduce(f.zpow(42)) == f.reduce_list([-1] + [0] * 83)
    print("cyclotomic basic tests OK, deg", f.deg)
    return f


if __name__ == "__main__":
    test_cyclotomic_basic()
