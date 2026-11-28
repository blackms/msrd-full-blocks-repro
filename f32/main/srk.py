"""Common tools of the main programs: exact arithmetic in GF(q^m), F_q-subspaces of F^k, sum-rank weights from the definition.
A block is given by an F_q-basis (list of vectors in F^k, F = GF(q^m)).  wt_U(H) = dim_{F_q}(U cap H).
MSRD (definition, Thm 2.20 of arXiv:2610.23633): the blocks span F^k and  sum_i wt_{U_i}(H) <= k-1  for every hyperplane H."""
import itertools, math
from gf import GF

class Ctx:
    def __init__(self, p, e, m):
        self.p, self.e, self.m = p, e, m
        self.q = p ** e
        self.F = GF(p, e * m)
        self.Q = self.F.size
        self.Fq = self.F.subfield(self.q)
        F = self.F
        # F_q-linear coordinates: map each element of F to a vector in F_q^m, via a basis found greedily
        basis = []
        span = {0}
        for a in range(1, self.Q):
            if a not in span:
                basis.append(a)
                span = {F.add(s, F.mul(c, a)) for s in span for c in self.Fq}
            if len(basis) == m:
                break
        self.basis = basis
        self.coord = {}
        for cs in itertools.product(self.Fq, repeat=m):
            v = 0
            for c, b in zip(cs, basis):
                v = F.add(v, F.mul(c, b))
            self.coord[v] = cs
        assert len(self.coord) == self.Q

    def frob(self, a, s=1):
        return self.F.pow(a, self.q ** (s % self.m))

    def norm(self, a):
        return self.F.pow(a, (self.Q - 1) // (self.q - 1))

    def rank_q(self, elems):
        """F_q-rank of a list of elements of F (Gaussian elimination on coordinate vectors over F_q)"""
        F = self.F
        rows = [list(self.coord[a]) for a in elems if a]
        r = 0
        ncol = self.m
        for c in range(ncol):
            piv = None
            for i in range(r, len(rows)):
                if rows[i][c]:
                    piv = i
                    break
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            iv = F.inv(rows[r][c])
            for i in range(len(rows)):
                if i != r and rows[i][c]:
                    f = F.mul(rows[i][c], iv)
                    rows[i] = [F.sub(x, F.mul(f, y)) for x, y in zip(rows[i], rows[r])]
            r += 1
            if r == len(rows):
                break
        return r

    def dot(self, lam, u):
        F = self.F
        s = 0
        for a, b in zip(lam, u):
            if a and b:
                s = F.add(s, F.mul(a, b))
        return s

    def proj_points(self, k):
        """normalized representatives of PG(k-1, Q): first non-zero coordinate 1"""
        Q = self.Q
        for lead in range(k):
            for tail in itertools.product(range(Q), repeat=k - lead - 1):
                yield (0,) * lead + (1,) + tail

    def weight(self, blocks, lam):
        """sum_i dim_{F_q}(U_i cap ker lam), from the definition"""
        w = 0
        for B in blocks:
            w += len(B) - self.rank_q([self.dot(lam, u) for u in B])
        return w

    def is_msrd(self, blocks, k, return_hist=False):
        """direct check from the definition over all hyperplanes; also checks that every block has full F_q-rank
        and that the blocks span F^k (no hyperplane contains all blocks)"""
        N = sum(len(B) for B in blocks)
        hist = {}
        ok = True
        for lam in self.proj_points(k):
            w = self.weight(blocks, lam)
            hist[w] = hist.get(w, 0) + 1
            if w > k - 1:
                ok = False
                if not return_hist:
                    return False
        if N in hist:
            ok = False
        # blocks must be F_q-independent sets: rank of block = len(B)
        for B in blocks:
            if self.block_rank(B) != len(B):
                ok = False
        return (ok, hist) if return_hist else ok

    def block_rank(self, B):
        """F_q-dimension of the F_q-span of the vectors in B (vectors in F^k) """
        F = self.F
        rows = []
        for u in B:
            r = []
            for a in u:
                r.extend(self.coord[a])
            rows.append(r)
        rk = 0
        ncol = len(rows[0])
        for c in range(ncol):
            piv = None
            for i in range(rk, len(rows)):
                if rows[i][c]:
                    piv = i
                    break
            if piv is None:
                continue
            rows[rk], rows[piv] = rows[piv], rows[rk]
            iv = F.inv(rows[rk][c])
            for i in range(len(rows)):
                if i != rk and rows[i][c]:
                    f = F.mul(rows[i][c], iv)
                    rows[i] = [F.sub(x, F.mul(f, y)) for x, y in zip(rows[i], rows[rk])]
            rk += 1
            if rk == len(rows):
                break
        return rk

    def fq_basis_of_F(self):
        return list(self.basis)

def lrs_blocks(C, k, s=1, norms=None, ext=()):
    """linearized Reed-Solomon system: blocks {(x, a x^s, N_2(a) x^{s^2}, ...)}, one a for each norm in `norms`
    (default: all of F_q^*), sigma = q^s.  ext: subset of coordinate indices e_i added as rank-1 blocks."""
    F = C.F
    if norms is None:
        norms = [c for c in C.Fq if c]
    blocks = []
    for c in norms:
        a = next(x for x in range(1, C.Q) if C.norm(x) == c)
        B = []
        for b in C.basis:
            vec = []
            coef = 1
            xb = b
            for i in range(k):
                vec.append(F.mul(coef, xb))
                # N_{i+1}(a) = N_i(a) * sigma^i(a)
                coef = F.mul(coef, C.frob(a, s * i))
                xb = C.frob(xb, s)
            B.append(tuple(vec))
        blocks.append(B)
    for i in ext:
        blocks.append([tuple(1 if j == i else 0 for j in range(k))])
    return blocks

if __name__ == "__main__":
    # self-test: LRS codes are MSRD; doubly extended too
    for (p, e, m, k) in [(3, 1, 2, 2), (3, 1, 2, 3), (2, 2, 2, 3), (3, 1, 3, 3), (2, 2, 3, 3), (5, 1, 2, 3), (2, 1, 3, 3), (2, 1, 4, 3)]:
        C = Ctx(p, e, m)
        for s in range(1, m):
            if math.gcd(s, m) != 1:
                continue
            ok1, h1 = C.is_msrd(lrs_blocks(C, k, s), k, True)
            ok2, h2 = C.is_msrd(lrs_blocks(C, k, s, ext=(0, k - 1)), k, True)
            print((C.q, m, k, s), "LRS MSRD:", ok1, "doubly ext:", ok2, sorted(h2.items()))
