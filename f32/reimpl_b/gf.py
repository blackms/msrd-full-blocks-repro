"""Own finite-field tables of the reimpl_b programs. No imports from the main programs.

GF(Q), Q = p^n, elements = ints 0..Q-1 (base-p digits = coefficients in the polynomial basis 1, X, ..., X^{n-1}).
"""
import numpy as np


def _factor_prime_power(Q):
    for p in range(2, Q + 1):
        if Q % p == 0:
            n, t = 0, Q
            while t % p == 0:
                t //= p
                n += 1
            assert t == 1, "not a prime power"
            return p, n
    raise ValueError


class GF:
    def __init__(self, Q):
        self.Q = Q
        self.p, self.n = _factor_prime_power(Q)
        p, n = self.p, self.n
        if n == 1:
            # prime field: find primitive root
            for g in range(1, p):
                o, x = 1, g
                while x != 1:
                    x = x * g % p
                    o += 1
                if o == p - 1 or p == 2:
                    break
            exp = [1]
            for _ in range(p - 2):
                exp.append(exp[-1] * g % p)
            self.modpoly = None
        else:
            exp = None
            # search monic polynomials X^n + sum c_i X^i with X primitive
            for low in range(Q):
                coeffs = [(low // p ** i) % p for i in range(n)]  # c_0..c_{n-1}
                if coeffs[0] == 0:
                    continue
                # multiply-by-X map on digit vectors
                def mulx(v):
                    top = v[-1]
                    w = [0] + v[:-1]
                    return [(w[i] - top * coeffs[i]) % p for i in range(n)]
                v = [1] + [0] * (n - 1)
                seq = []
                seen = set()
                ok = True
                for _ in range(Q - 1):
                    code = sum(v[i] * p ** i for i in range(n))
                    if code in seen:
                        ok = False
                        break
                    seen.add(code)
                    seq.append(code)
                    v = mulx(v)
                if ok and sum(v[i] * p ** i for i in range(n)) == 1:
                    exp = seq
                    self.modpoly = coeffs
                    break
            assert exp is not None
        self.exp = np.array(exp + exp, dtype=np.int64)  # doubled for index sums
        self.log = np.full(Q, -1, dtype=np.int64)
        for i, e in enumerate(exp):
            self.log[e] = i
        # addition table
        a = np.arange(Q)
        if p == 2:
            self.addt = (a[:, None] ^ a[None, :]).astype(np.int64)
        else:
            dig = np.stack([(a // p ** i) % p for i in range(n)], axis=1)  # Q x n
            s = (dig[:, None, :] + dig[None, :, :]) % p
            self.addt = (s * (p ** np.arange(n))[None, None, :]).sum(axis=2).astype(np.int64)
        self.negt = np.zeros(Q, dtype=np.int64)
        for x in range(Q):
            self.negt[x] = int(np.nonzero(self.addt[x] == 0)[0][0])
        # multiplication table
        L = self.log
        mt = np.zeros((Q, Q), dtype=np.int64)
        nz = np.arange(1, Q)
        mt[np.ix_(nz, nz)] = self.exp[(L[nz][:, None] + L[nz][None, :])]
        self.mult = mt
        self.invt = np.zeros(Q, dtype=np.int64)
        self.invt[nz] = self.exp[(Q - 1 - L[nz]) % (Q - 1)]

    # scalar ops (python ints)
    def add(self, a, b):
        return int(self.addt[a, b])

    def sub(self, a, b):
        return int(self.addt[a, self.negt[b]])

    def mul(self, a, b):
        return int(self.mult[a, b])

    def inv(self, a):
        assert a != 0
        return int(self.invt[a])

    def pw(self, a, e):
        if a == 0:
            return 0 if e != 0 else 1
        return int(self.exp[(int(self.log[a]) * e) % (self.Q - 1)])

    def pw_table(self, e):
        """table x -> x^e (e >= 1)"""
        t = np.zeros(self.Q, dtype=np.int64)
        nz = np.arange(1, self.Q)
        t[nz] = self.exp[(self.log[nz] * e) % (self.Q - 1)]
        return t

    def subfield(self, q):
        """elements of the subfield of order q"""
        return [x for x in range(self.Q) if self.pw(x, q) == x]

    def norm_table(self, q):
        """N_{Q/q}(x) = x^{(Q-1)/(q-1)}"""
        return self.pw_table((self.Q - 1) // (q - 1))


def ilog(q, v):
    """exact log_q of a power of q"""
    d = 0
    while v > 1:
        assert v % q == 0, (q, v)
        v //= q
        d += 1
    return d


def self_test():
    for Q in (2, 3, 4, 5, 8, 9, 16, 27, 32, 64, 25, 49, 81):
        F = GF(Q)
        a = np.arange(Q)
        # field axioms spot checks (exhaustive for small Q)
        assert (F.addt == F.addt.T).all() and (F.mult == F.mult.T).all()
        assert (F.addt[0] == a).all() and (F.mult[1] == a).all()
        # distributivity exhaustive
        for x in range(Q):
            lhs = F.mult[x][F.addt]          # x*(a+b)
            rhs = F.addt[F.mult[x][:, None], F.mult[x][None, :]]
            assert (lhs == rhs).all()
        # associativity of mult exhaustive for Q <= 32
        if Q <= 32:
            for x in range(Q):
                assert (F.mult[F.mult[x]][:, :] == F.mult[x][F.mult]).all()
        # each row of mult (x != 0) is a permutation; each row of add too
        for x in range(1, Q):
            assert len(set(F.mult[x].tolist())) == Q
        for x in range(Q):
            assert len(set(F.addt[x].tolist())) == Q
        # Frobenius additive
        fp = F.pw_table(F.p)
        assert (fp[F.addt] == F.addt[fp[:, None], fp[None, :]]).all()
    print("gf self-test ok")


if __name__ == "__main__":
    self_test()
