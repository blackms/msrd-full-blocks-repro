"""Exact arithmetic in F_Q, Q = p^n (integer tables only, no floating point).

Element encoding: e = sum_i d_i p^i  <->  sum_i d_i x^i  in F_p[x]/(f),
f = x^n + sum_i c_i x^i, where (c_0..c_{n-1}) is the FIRST tuple (in the order of the
integer c = sum c_i p^i, c = 0,1,2,...) for which the quotient ring has no zero divisors
(a finite commutative ring without zero divisors is a field).  The C implementation uses
the same rule, so both programs work in the same representation of F_Q.
"""


def _digits(e, p, n):
    d = []
    for _ in range(n):
        d.append(e % p)
        e //= p
    return d


def _undigits(d, p):
    e = 0
    for x in reversed(d):
        e = e * p + x
    return e


def _mulmod(a, b, p, n, low):
    """a,b digit lists (len n); low = digits of the low part of f. Returns digits of a*b mod f."""
    prod = [0] * (2 * n - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                prod[i + j] = (prod[i + j] + ai * bj) % p
    # reduce: x^n = -low
    for k in range(2 * n - 2, n - 1, -1):
        c = prod[k]
        if c:
            prod[k] = 0
            for i in range(n):
                prod[k - n + i] = (prod[k - n + i] - c * low[i]) % p
    return prod[:n]


class GF:
    def __init__(self, p, n):
        self.p, self.n = p, n
        Q = self.Q = p ** n
        dig = [_digits(e, p, n) for e in range(Q)]
        self.add = [[_undigits([(x + y) % p for x, y in zip(dig[a], dig[b])], p) for b in range(Q)] for a in range(Q)]
        self.neg = [_undigits([(-x) % p for x in dig[a]], p) for a in range(Q)]
        self.modulus = None
        for c in range(Q):
            low = dig[c]
            mul = [[_undigits(_mulmod(dig[a], dig[b], p, n, low), p) for b in range(Q)] for a in range(Q)]
            if all(mul[a][b] != 0 for a in range(1, Q) for b in range(a, Q)):
                self.modulus = c
                self.mul = mul
                break
        assert self.modulus is not None
        self.inv = [0] * Q
        for a in range(1, Q):
            for b in range(1, Q):
                if self.mul[a][b] == 1:
                    self.inv[a] = b
                    break
            assert self.inv[a]
        # a primitive element (smallest encoding)
        self.prim = None
        for g in range(2, Q) if Q > 2 else [1]:
            x, k = g, 1
            while x != 1:
                x = self.mul[x][g]
                k += 1
            if k == Q - 1:
                self.prim = g
                break
        assert self.prim is not None

    def sub(self, a, b):
        return self.add[a][self.neg[b]]

    def pow(self, a, k):
        r = 1
        for _ in range(k):
            r = self.mul[r][a]
        return r

    def subfield(self, q):
        """Elements of the subfield F_q (fixed points of x -> x^q)."""
        S = [a for a in range(self.Q) if self.pow(a, q) == a]
        assert len(S) == q
        return S

    def selfcheck(self):
        Q, add, mul = self.Q, self.add, self.mul
        R = range(Q)
        assert all(add[a][b] == add[b][a] and mul[a][b] == mul[b][a] for a in R for b in R)
        assert all(add[a][0] == a and mul[a][1] == a and mul[a][0] == 0 for a in R)
        assert all(add[a][self.neg[a]] == 0 for a in R)
        if Q <= 32:
            assert all(mul[a][add[b][c]] == add[mul[a][b]][mul[a][c]] for a in R for b in R for c in R)
            assert all(mul[a][mul[b][c]] == mul[mul[a][b]][c] for a in R for b in R for c in R)
            assert all(add[a][add[b][c]] == add[add[a][b]][c] for a in R for b in R for c in R)
        # characteristic p
        for a in R:
            x = 0
            for _ in range(self.p):
                x = add[x][a]
            assert x == 0
        return True


PARAMS = {3: (3, 2), 4: (2, 4), 5: (5, 2), 7: (7, 2), 8: (2, 6), 9: (3, 4), 2: (2, 2), 11: (11, 2)}  # q -> (p, n) with Q = q^2 = p^n


def field_for_q(q):
    p, n = PARAMS[q]
    F = GF(p, n)
    assert F.Q == q * q
    return F
