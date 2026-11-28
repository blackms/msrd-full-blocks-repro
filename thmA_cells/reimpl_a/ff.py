"""Minimal finite-field arithmetic GF(p^n) via log/exp tables (own code of the reimpl_a programs)."""
import itertools


def _is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def factor_prime_power(Q):
    for p in range(2, Q + 1):
        if _is_prime(p) and Q % p == 0:
            n = 0
            x = Q
            while x % p == 0:
                x //= p
                n += 1
            assert x == 1, "not a prime power"
            return p, n
    raise ValueError


class GF:
    """Elements are ints 0..Q-1 (base-p digits = polynomial coefficients)."""

    def __init__(self, Q):
        self.Q = Q
        self.p, self.n = factor_prime_power(Q)
        p, n = self.p, self.n
        if n == 1:
            # find primitive root
            for g in range(1, p):
                seen = set()
                x = 1
                for _ in range(p - 1):
                    seen.add(x)
                    x = x * g % p
                if len(seen) == p - 1:
                    break
            self.exp = [pow(g, e, p) for e in range(p - 1)]
            self.modpoly = None
        else:
            found = False
            for coeffs in itertools.product(range(p), repeat=n):
                # monic poly x^n + c_{n-1} x^{n-1} + ... + c_0 ; coeffs = (c_0..c_{n-1})
                if coeffs[0] == 0:
                    continue
                exp = self._try(coeffs)
                if exp is not None:
                    found = True
                    self.modpoly = coeffs
                    self.exp = exp
                    break
            assert found
        self.log = [None] * Q
        for e, x in enumerate(self.exp):
            self.log[x] = e
        assert all(self.log[x] is not None for x in range(1, Q))
        # addition table
        self._digits = [self._to_digits(x) for x in range(Q)]
        self.addt = [[self._from_digits([(a + b) % p for a, b in zip(self._digits[x], self._digits[y])])
                      for y in range(Q)] for x in range(Q)]
        self.negt = [self._from_digits([(-a) % p for a in self._digits[x]]) for x in range(Q)]

    def _to_digits(self, x):
        d = []
        for _ in range(self.n):
            d.append(x % self.p)
            x //= self.p
        return d

    def _from_digits(self, d):
        x = 0
        for a in reversed(d):
            x = x * self.p + a
        return x

    def _try(self, coeffs):
        p, n, Q = self.p, self.n, self.Q
        # multiply by x repeatedly; element as digit list
        cur = [1] + [0] * (n - 1)
        exp = []
        seen = set()
        for _ in range(Q - 1):
            v = 0
            for a in reversed(cur):
                v = v * p + a
            if v in seen:
                return None
            seen.add(v)
            exp.append(v)
            top = cur[-1]
            cur = [0] + cur[:-1]
            if top:
                cur = [(c - top * m) % p for c, m in zip(cur, coeffs)]
        v = 0
        for a in reversed(cur):
            v = v * p + a
        if v != 1:
            return None
        return exp

    def add(self, x, y):
        return self.addt[x][y]

    def neg(self, x):
        return self.negt[x]

    def sub(self, x, y):
        return self.addt[x][self.negt[y]]

    def mul(self, x, y):
        if x == 0 or y == 0:
            return 0
        return self.exp[(self.log[x] + self.log[y]) % (self.Q - 1)]

    def inv(self, x):
        assert x != 0
        return self.exp[(-self.log[x]) % (self.Q - 1)]

    def pow(self, x, e):
        if x == 0:
            return 0 if e != 0 else 1
        return self.exp[(self.log[x] * e) % (self.Q - 1)]

    def subfield(self, q):
        """elements of the subfield of order q (as a sorted list)"""
        return sorted(x for x in range(self.Q) if self.pow(x, q) == x)

    def norm(self, x, q):
        return self.pow(x, (self.Q - 1) // (q - 1))

    def trace(self, x, q):
        t = 0
        y = x
        m = 0
        QQ = 1
        while QQ < self.Q:
            t = self.add(t, y)
            y = self.pow(y, q)
            QQ *= q
        return t
