"""Exact finite fields GF(p^n) in pure Python (log/antilog tables). Elements are ints 0..p^n-1
(base-p digit vectors of polynomial coefficients)."""
import itertools

def _polymulmod(a, b, mod, p, n):
    # a, b lists of length n (coeffs low->high), mod = monic poly coeffs length n+1
    res = [0] * (2 * n - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] = (res[i + j] + ai * bj) % p
    for d in range(2 * n - 2, n - 1, -1):
        c = res[d]
        if c:
            for k in range(n + 1):
                res[d - n + k] = (res[d - n + k] - c * mod[k]) % p
    return res[:n]

class GF:
    def __init__(self, p, n):
        self.p, self.n, self.size = p, n, p ** n
        size = self.size
        self.digits = [self._to_digits(a) for a in range(size)]
        # find a primitive polynomial: monic degree n with x primitive
        found = False
        for low in itertools.product(range(p), repeat=n):
            if n > 0 and low[0] == 0:
                continue
            mod = list(low) + [1]
            x = [0] * n
            if n == 1:
                x[0] = (-mod[0]) % p
            else:
                x[1] = 1
            cur = [1] + [0] * (n - 1)
            seen = 0
            exp = []
            ok = True
            s = set()
            for e in range(size - 1):
                v = self._from_digits(cur)
                if v in s:
                    ok = False
                    break
                s.add(v)
                exp.append(v)
                cur = _polymulmod(cur, x, mod, p, n)
            if ok and self._from_digits(cur) == 1:
                found = True
                self.mod = mod
                break
        assert found
        self.exp = exp + exp  # doubled
        self.log = [None] * size
        for e, v in enumerate(exp):
            self.log[v] = e
        self.order = size - 1
        if p == 2:
            self.add = lambda a, b: a ^ b
            self.neg = lambda a: a
        else:
            dg = self.digits
            fd = self._from_digits
            self._addtab = None
            if size <= 729:
                self._addtab = [[fd([(x + y) % p for x, y in zip(dg[a], dg[b])]) for b in range(size)] for a in range(size)]
                at = self._addtab
                self.add = lambda a, b: at[a][b]
            else:
                self.add = lambda a, b: fd([(x + y) % p for x, y in zip(dg[a], dg[b])])
            self._negtab = [fd([(-x) % p for x in dg[a]]) for a in range(size)]
            nt = self._negtab
            self.neg = lambda a: nt[a]

    def _to_digits(self, a):
        d = []
        for _ in range(self.n):
            d.append(a % self.p)
            a //= self.p
        return d

    def _from_digits(self, d):
        v = 0
        for c in reversed(d):
            v = v * self.p + c
        return v

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        assert a != 0
        return self.exp[(self.order - self.log[a]) % self.order]

    def div(self, a, b):
        assert b != 0
        if a == 0:
            return 0
        return self.exp[(self.log[a] - self.log[b]) % self.order]

    def pow(self, a, e):
        if a == 0:
            return 0 if e > 0 else 1
        return self.exp[(self.log[a] * e) % self.order]

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def subfield(self, q):
        """elements of the subfield of order q (q-1 | size-1)"""
        assert (self.size - 1) % (q - 1) == 0
        step = (self.size - 1) // (q - 1)
        return [0] + [self.exp[step * i] for i in range(q - 1)]

    def sum(self, xs):
        s = 0
        for x in xs:
            s = self.add(s, x)
        return s

def det(F, M):
    """determinant over F by Gaussian elimination"""
    M = [row[:] for row in M]
    n = len(M)
    d = 1
    for c in range(n):
        piv = None
        for r in range(c, n):
            if M[r][c]:
                piv = r
                break
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = F.neg(d)
        d = F.mul(d, M[c][c])
        iv = F.inv(M[c][c])
        for r in range(c + 1, n):
            if M[r][c]:
                f = F.mul(M[r][c], iv)
                M[r] = [F.sub(a, F.mul(f, b)) for a, b in zip(M[r], M[c])]
    return d
