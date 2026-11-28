"""Small exact finite-field toolkit of the programs in this directory (imports no other module).

GF(p, e): field with Q = p^e elements; an element is an int in [0, Q) whose base-p digits are the
coefficients of a polynomial modulo a primitive polynomial found by brute force.
Linear algebra over the field: rref, rank, nullspace, row-space equality.
"""
import itertools


class GF:
    def __init__(self, p, e):
        self.p, self.e, self.Q = p, e, p ** e
        Q = self.Q
        self.digits = [self._dig(a) for a in range(Q)]
        self.poly = self._find_primitive()
        # exp / log tables for the generator x (the int p, or 1 if e == 1 handled below)
        self.exp = [0] * (2 * (Q - 1))
        self.log = [0] * Q
        g = self._gen
        a = 1
        for i in range(Q - 1):
            self.exp[i] = a
            self.log[a] = i
            a = self._mulx(a) if e > 1 else (a * g) % p
        assert a == 1
        for i in range(Q - 1, 2 * (Q - 1)):
            self.exp[i] = self.exp[i - (Q - 1)]
        if p == 2:
            self.add = lambda a, b: a ^ b
            self.neg = lambda a: a
            self.sub = lambda a, b: a ^ b
        else:
            self._addt = [[self._add(a, b) for b in range(Q)] for a in range(Q)]
            self._negt = [self._neg(a) for a in range(Q)]
            self.add = lambda a, b: self._addt[a][b]
            self.neg = lambda a: self._negt[a]
            self.sub = lambda a, b: self._addt[a][self._negt[b]]

    # ----- construction helpers
    def _dig(self, a):
        d = []
        for _ in range(self.e):
            d.append(a % self.p)
            a //= self.p
        return d

    def _undig(self, d):
        a = 0
        for c in reversed(d):
            a = a * self.p + c
        return a

    def _add(self, a, b):
        return self._undig([(x + y) % self.p for x, y in zip(self.digits[a], self.digits[b])])

    def _neg(self, a):
        return self._undig([(-x) % self.p for x in self.digits[a]])

    def _mulx_with(self, a, low):
        # multiply by x modulo x^e = -(low polynomial): low = digits c_0..c_{e-1} of the monic poly
        d = self.digits[a]
        top = d[-1]
        nd = [0] + d[:-1]
        nd = [(nd[i] - top * low[i]) % self.p for i in range(self.e)]
        return self._undig(nd)

    def _find_primitive(self):
        p, e, Q = self.p, self.e, self.Q
        if e == 1:
            for g in range(1, p):
                a, n = 1, 0
                while True:
                    a = (a * g) % p
                    n += 1
                    if a == 1:
                        break
                if n == p - 1:
                    self._gen = g
                    return None
        for low in itertools.product(range(p), repeat=e):
            if low[0] == 0:
                continue
            a, n = 1, 0
            ok = True
            while True:
                a = self._mulx_with(a, low)
                n += 1
                if a == 1:
                    break
                if a == 0 or n > Q:
                    ok = False
                    break
            if ok and n == Q - 1:
                self._low = low
                self._gen = p
                return low
        raise RuntimeError("no primitive polynomial")

    def _mulx(self, a):
        return self._mulx_with(a, self._low)

    # ----- arithmetic
    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        assert a != 0
        return self.exp[(self.Q - 1 - self.log[a]) % (self.Q - 1)]

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def pw(self, a, n):
        if a == 0:
            return 0 if n != 0 else 1
        return self.exp[(self.log[a] * n) % (self.Q - 1)]

    def gen(self):
        return self.exp[1] if self.Q > 2 else 1

    def elements(self):
        return range(self.Q)

    def subfield(self, q):
        """elements a with a^q = a"""
        return [a for a in range(self.Q) if self.pw(a, q) == a]

    def norm(self, a, q):
        """norm from F_Q to F_q (Q a power of q)"""
        return self.pw(a, (self.Q - 1) // (q - 1))

    def trace(self, a, q):
        s, t = 0, a
        while True:
            s = self.add(s, t)
            t = self.pw(t, q)
            if t == a:
                return s

    def sum(self, xs):
        s = 0
        for x in xs:
            s = self.add(s, x)
        return s

    # ----- linear algebra over the field (matrices = lists of lists)
    def rref(self, M):
        M = [row[:] for row in M]
        if not M:
            return M, []
        rows, cols = len(M), len(M[0])
        piv = []
        r = 0
        for c in range(cols):
            pr = None
            for i in range(r, rows):
                if M[i][c] != 0:
                    pr = i
                    break
            if pr is None:
                continue
            M[r], M[pr] = M[pr], M[r]
            iv = self.inv(M[r][c])
            M[r] = [self.mul(iv, x) for x in M[r]]
            for i in range(rows):
                if i != r and M[i][c] != 0:
                    f = M[i][c]
                    M[i] = [self.sub(x, self.mul(f, y)) for x, y in zip(M[i], M[r])]
            piv.append(c)
            r += 1
            if r == rows:
                break
        return M[:r], piv

    def rank(self, M):
        return len(self.rref(M)[1])

    def nullspace(self, M, ncols=None):
        """basis of {v : M v^T = 0}"""
        if not M:
            return [[1 if i == j else 0 for j in range(ncols)] for i in range(ncols)]
        R, piv = self.rref(M)
        cols = len(M[0])
        free = [c for c in range(cols) if c not in piv]
        basis = []
        for f in free:
            v = [0] * cols
            v[f] = 1
            for i, pc in enumerate(piv):
                v[pc] = self.neg(R[i][f])
            basis.append(v)
        return basis

    def same_rowspace(self, A, B):
        ra, rb = self.rank(A), self.rank(B)
        return ra == rb and self.rank(A + B) == ra

    def matvec(self, M, v):
        return [self.sum(self.mul(a, b) for a, b in zip(row, v)) for row in M]

    def dot(self, u, v):
        return self.sum(self.mul(a, b) for a, b in zip(u, v))


def fq_rank(F, q, vec):
    """F_q-dimension of the F_q-span of the entries of vec (entries in F_Q)."""
    # express each entry in an F_q-basis via brute force span growth
    span = {0}
    sub = F.subfield(q)
    dim = 0
    for a in vec:
        if a in span:
            continue
        new = set()
        for s in span:
            for c in sub:
                new.add(F.add(s, F.mul(c, a)))
        span = new
        dim += 1
    return dim


def sumrank_weight(F, q, word, profile):
    w, pos = 0, 0
    for n in profile:
        w += fq_rank(F, q, word[pos:pos + n])
        pos += n
    return w


def fq_basis(F, q):
    """an F_q-basis of F_Q (greedy)"""
    sub = F.subfield(q)
    span = {0}
    basis = []
    for a in range(1, F.Q):
        if a in span:
            continue
        basis.append(a)
        span = {F.add(s, F.mul(c, a)) for s in span for c in sub}
        if len(span) == F.Q:
            break
    return basis
