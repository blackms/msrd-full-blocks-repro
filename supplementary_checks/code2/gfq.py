"""Own finite-field code of the programs in this directory (imports no other module).
GF(p^e) with elements 0..Q-1 (base-p digit vectors), log/antilog multiplication."""
import itertools

class GF:
    def __init__(self, p, e):
        self.p, self.e, self.Q = p, e, p ** e
        Q = self.Q
        self.digits = [self._dig(x) for x in range(Q)]
        # find monic irreducible f of degree e with t primitive
        found = False
        for low in itertools.product(range(p), repeat=e):
            # f = t^e + sum low[i] t^i ; reduction: t^e = -sum low[i] t^i
            red = [(-c) % p for c in low]
            exp = [None] * (Q - 1)
            cur = [0] * e
            cur[0] = 1
            if e == 1:
                cur = [1]
            seen = set()
            ok = True
            x = tuple(cur)
            # generator: t (for e=1 use element g found separately)
            for i in range(Q - 1):
                if x in seen:
                    ok = False
                    break
                seen.add(x)
                exp[i] = self._undig(x)
                # multiply by t
                carry = x[-1]
                y = [0] + list(x[:-1])
                y = [(y[j] + carry * red[j]) % p for j in range(e)]
                x = tuple(y)
            if ok and x == tuple([1] + [0] * (e - 1)) and len(seen) == Q - 1:
                found = True
                self.modulus = low
                break
        if not found:
            raise RuntimeError("no primitive polynomial")
        self.exp = exp + exp  # doubled for fast mul
        self.log = [None] * Q
        for i in range(Q - 1):
            self.log[exp[i]] = i
        self.addt = [[self._undig(tuple((a + b) % p for a, b in zip(self.digits[x], self.digits[y])))
                      for y in range(Q)] for x in range(Q)]
        self.negt = [self._undig(tuple((-a) % p for a in self.digits[x])) for x in range(Q)]

    def _dig(self, x):
        d = []
        for _ in range(self.e):
            d.append(x % self.p)
            x //= self.p
        return tuple(d)

    def _undig(self, d):
        x = 0
        for c in reversed(d):
            x = x * self.p + c
        return x

    def add(self, a, b):
        return self.addt[a][b]

    def neg(self, a):
        return self.negt[a]

    def sub(self, a, b):
        return self.addt[a][self.negt[b]]

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError
        return self.exp[(self.Q - 1 - self.log[a]) % (self.Q - 1)]

    def pw(self, a, n):
        if a == 0:
            return 0 if n != 0 else 1
        return self.exp[(self.log[a] * n) % (self.Q - 1)]

    # ---- linear algebra over the field
    def rref(self, M):
        M = [row[:] for row in M]
        piv = []
        r = 0
        ncol = len(M[0]) if M else 0
        for c in range(ncol):
            pr = None
            for i in range(r, len(M)):
                if M[i][c] != 0:
                    pr = i
                    break
            if pr is None:
                continue
            M[r], M[pr] = M[pr], M[r]
            iv = self.inv(M[r][c])
            M[r] = [self.mul(iv, x) for x in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [self.sub(x, self.mul(f, y)) for x, y in zip(M[i], M[r])]
            piv.append(c)
            r += 1
            if r == len(M):
                break
        return M[:r], piv

    def rank(self, M):
        return len(self.rref(M)[1])

    def nullspace(self, M, ncol=None):
        """basis of {x : M x = 0}"""
        if ncol is None:
            ncol = len(M[0])
        R, piv = self.rref(M) if M else ([], [])
        free = [c for c in range(ncol) if c not in piv]
        basis = []
        for f in free:
            v = [0] * ncol
            v[f] = 1
            for i, c in enumerate(piv):
                v[c] = self.neg(R[i][f])
            basis.append(v)
        return basis

    def dot(self, u, v):
        s = 0
        for a, b in zip(u, v):
            s = self.addt[s][self.mul(a, b)]
        return s


def field_qm(q, m):
    """returns (GF(q^m), p)."""
    p = None
    for cand in (2, 3, 5, 7):
        x = q
        while x % cand == 0:
            x //= cand
        if x == 1:
            p = cand
            break
    r = 0
    x = q
    while x > 1:
        x //= p
        r += 1
    return GF(p, r * m)


def span_size_Fq(F, q, vecs):
    """size of the F_q-span of a list of field elements (F_q = {x: x^q = x})."""
    Fq = [x for x in range(F.Q) if F.pw(x, q) == x]
    S = {0}
    for v in vecs:
        S = {F.add(s, F.mul(c, v)) for s in S for c in Fq}
    return len(S)


def ilog(n, q):
    d = 0
    while n > 1:
        assert n % q == 0
        n //= q
        d += 1
    return d
