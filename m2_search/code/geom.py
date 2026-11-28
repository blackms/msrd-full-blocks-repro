"""PG(2,Q), Q = q^2: points, lines, Baer sublines (as an orbit), collineations.  numpy integer tables only.

Construction of the sublines here (orbit of the canonical subline B_1 under generators of PGL(3,Q))
is deliberately different from the one in the C program (all pairs (u,v) spanning a 2-dim F_q-space).
"""
import numpy as np
from gf import field_for_q

M64 = (1 << 64) - 1


def splitmix64(x):
    x = (x + 0x9E3779B97F4A7C15) & M64
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def subline_key(codes):
    """64-bit key of a subline from its point codes (canonical: codes sorted ascending)."""
    k = 0x9E3779B97F4A7C15
    for c in sorted(codes):
        k = splitmix64(k ^ c)
    return k


def config_key(subkeys):
    h = 0x1234567
    for k in sorted(subkeys):
        h = splitmix64(h ^ k)
    return h


class Geom:
    def __init__(self, q, build_sublines=True, verbose=False):
        self.q = q
        F = self.F = field_for_q(q)
        Q = self.Q = F.Q
        self.Fq = F.subfield(q)
        self.MUL = np.array(F.mul, dtype=np.int64)
        self.ADD = np.array(F.add, dtype=np.int64)
        self.INV = np.array(F.inv, dtype=np.int64)
        # normalised vectors (first nonzero coordinate 1), sorted by code x*Q^2 + y*Q + z
        vec = [(0, 0, 1)] + [(0, 1, z) for z in range(Q)] + [(1, y, z) for y in range(Q) for z in range(Q)]
        self.pts = np.array(vec, dtype=np.int64)
        self.NP = NP = len(vec)
        assert NP == Q * Q + Q + 1
        self.codes = self.pts[:, 0] * Q * Q + self.pts[:, 1] * Q + self.pts[:, 2]
        assert np.all(np.diff(self.codes) > 0)
        self.code2idx = np.full(Q ** 3, -1, dtype=np.int64)
        self.code2idx[self.codes] = np.arange(NP)
        # lines: dual coordinates = same list; incidence <=> dot product 0
        P, A, Mu = self.pts, self.ADD, self.MUL
        inc = np.zeros((NP, NP), dtype=bool)  # inc[L, P]
        for L in range(NP):
            a, b, c = vec[L]
            d = A[A[Mu[a, P[:, 0]], Mu[b, P[:, 1]]], Mu[c, P[:, 2]]]
            inc[L] = d == 0
        assert np.all(inc.sum(axis=1) == Q + 1) and np.all(inc.sum(axis=0) == Q + 1)
        self.inc = inc
        self.line_pts = np.nonzero(inc)[1].reshape(NP, Q + 1)
        self.pt_lines = np.nonzero(inc.T)[1].reshape(NP, Q + 1)
        self.NL = NP
        # canonical subline B_1: points (x:y:0), x,y in F_q
        b1 = sorted({self._norm_code((x, y, 0)) for x in self.Fq for y in self.Fq if (x, y) != (0, 0)})
        assert len(b1) == q + 1
        self.B1_pts = np.sort(self.code2idx[np.array(b1)])
        if build_sublines:
            self._build_sublines(verbose)

    # ---------- vectors / collineations ----------
    def _norm_code(self, v):
        F, Q = self.F, self.Q
        for x in v:
            if x:
                s = F.inv[x]
                break
        w = [F.mul[s][x] for x in v]
        return w[0] * Q * Q + w[1] * Q + w[2]

    def normalise_idx(self, V):
        """V: (k,3) array of nonzero vectors -> point indices."""
        Q, Mu = self.Q, self.MUL
        lead = np.where(V[:, 0] != 0, V[:, 0], np.where(V[:, 1] != 0, V[:, 1], V[:, 2]))
        s = self.INV[lead]
        W = Mu[s[:, None], V]
        idx = self.code2idx[W[:, 0] * Q * Q + W[:, 1] * Q + W[:, 2]]
        assert np.all(idx >= 0)
        return idx

    def collineation(self, M, frob=0):
        """Point permutation of P -> M * (P^(p^frob)) (column vectors). Returns perm array."""
        A, Mu, P = self.ADD, self.MUL, self.pts.copy()
        for _ in range(frob):
            Pp = P.copy()
            for _ in range(self.F.p - 1):
                Pp = Mu[Pp, P]
            P = Pp
        rows = []
        for i in range(3):
            rows.append(A[A[Mu[M[i][0], P[:, 0]], Mu[M[i][1], P[:, 1]]], Mu[M[i][2], P[:, 2]]])
        V = np.stack(rows, axis=1)
        perm = self.normalise_idx(V)
        assert len(np.unique(perm)) == self.NP, "not a bijection (singular matrix?)"
        return perm

    def is_collineation(self, perm):
        """Check that perm maps every line onto a line (as point sets)."""
        img = np.sort(perm[self.line_pts], axis=1)
        L = self.join(img[:, 0], img[:, 1])
        return bool(np.all(np.sort(self.line_pts[L], axis=1) == img))

    def join(self, i, j):
        """Line index through points i != j (arrays): cross product of the coordinate vectors."""
        A, Mu, P, neg = self.ADD, self.MUL, self.pts, np.array(self.F.neg)
        a, b = P[i], P[j]

        def det2(x1, y1, x2, y2):
            return A[Mu[x1, y2], neg[Mu[y1, x2]]]
        V = np.stack([det2(a[..., 1], a[..., 2], b[..., 1], b[..., 2]),
                      det2(a[..., 2], a[..., 0], b[..., 2], b[..., 0]),
                      det2(a[..., 0], a[..., 1], b[..., 0], b[..., 1])], axis=-1)
        return self.normalise_idx(V.reshape(-1, 3)).reshape(np.shape(i))

    def pgl_generators(self):
        w = self.F.prim
        return [self.collineation([[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
                self.collineation([[1, 1, 0], [0, 1, 0], [0, 0, 1]]),
                self.collineation([[w, 0, 0], [0, 1, 0], [0, 0, 1]])]

    def frobenius(self):
        return self.collineation([[1, 0, 0], [0, 1, 0], [0, 0, 1]], frob=1)

    def stab_generators(self, with_frobenius=True):
        """Collineations fixing B_1 = PG(1,q) on z=0 (verified by the caller via fixes_B1)."""
        w = self.F.prim
        g = self.F.pow(w, self.q + 1)  # primitive element of F_q
        gens = [self.collineation([[1, 1, 0], [0, 1, 0], [0, 0, 1]]),
                self.collineation([[0, 1, 0], [1, 0, 0], [0, 0, 1]]),
                self.collineation([[g, 0, 0], [0, 1, 0], [0, 0, 1]]),
                self.collineation([[1, 0, 1], [0, 1, 0], [0, 0, 1]]),
                self.collineation([[1, 0, 0], [0, 1, 0], [0, 0, w]])]
        if with_frobenius:
            gens.append(self.frobenius())
        for p in gens:
            assert self.is_collineation(p)
            assert np.array_equal(np.sort(p[self.B1_pts]), self.B1_pts)
        return gens

    # ---------- sublines ----------
    def keys3(self, rows):
        return (rows[:, 0] * self.NP + rows[:, 1]) * self.NP + rows[:, 2]

    def _build_sublines(self, verbose=False):
        gens = self.pgl_generators()
        for g in gens:
            assert self.is_collineation(g)
        first = self.B1_pts[None, :]
        known = self.keys3(first)
        allrows = [first]
        frontier = first
        while len(frontier):
            cand = np.concatenate([np.sort(g[frontier], axis=1) for g in gens])
            keys = self.keys3(cand)
            uk, ui = np.unique(keys, return_index=True)
            pos = np.searchsorted(known, uk)
            pos[pos == len(known)] = 0
            isnew = known[pos] != uk
            frontier = cand[ui[isnew]]
            if len(frontier):
                known = np.union1d(known, uk[isnew])
                allrows.append(frontier)
            if verbose:
                print("  subline BFS:", len(known), flush=True)
        rows = np.concatenate(allrows)
        keys = self.keys3(rows)
        o = np.argsort(keys)
        self.sub_pts = rows[o]
        self.sub_keys3 = keys[o]
        self.NS = len(rows)
        q, Q = self.q, self.Q
        assert self.NS == (Q * Q + Q + 1) * q * (Q + 1), (self.NS,)
        self.sub_line = self.join(self.sub_pts[:, 0], self.sub_pts[:, 1])
        # all points of each subline on its line
        assert np.all(self.inc[self.sub_line[:, None], self.sub_pts])
        assert np.all(np.bincount(self.sub_line, minlength=self.NL) == q * (Q + 1))
        self.B1 = int(np.searchsorted(self.sub_keys3, self.keys3(self.B1_pts[None, :]))[0])
        assert np.array_equal(self.sub_pts[self.B1], self.B1_pts)

    def subline_perm(self, perm):
        img = np.sort(perm[self.sub_pts], axis=1)
        k = self.keys3(img)
        pos = np.searchsorted(self.sub_keys3, k)
        assert np.all(self.sub_keys3[pos] == k)
        return pos

    def subline_hashkeys(self):
        """Canonical 64-bit keys of all sublines (python ints), from sorted point codes."""
        return [subline_key([int(c) for c in self.codes[row]]) for row in self.sub_pts]

    def subline_codes(self, s):
        return sorted(int(c) for c in self.codes[self.sub_pts[s]])

    # ---------- link to codes: a subline -> an F_q-basis (two columns of a generator block) ----------
    def block_of_subline(self, s):
        """Return (u, v), u, v in F_Q^3 with L_<u,v>_{F_q} = subline s (checked)."""
        F, q = self.F, self.q
        P = [tuple(int(x) for x in self.pts[i]) for i in self.sub_pts[s]]
        a, b, c = P[0], P[1], P[2]
        # c = alpha*a + beta*b : solve by brute force over (alpha, beta)
        sol = None
        for al in range(1, F.Q):
            for be in range(1, F.Q):
                if all(F.add[F.mul[al][a[i]]][F.mul[be][b[i]]] == c[i] for i in range(3)):
                    sol = (al, be)
                    break
            if sol:
                break
        assert sol
        u = tuple(F.mul[sol[0]][x] for x in a)
        v = tuple(F.mul[sol[1]][x] for x in b)
        got = set()
        for l in self.Fq:
            for m in self.Fq:
                if (l, m) != (0, 0):
                    got.add(self._norm_code(tuple(F.add[F.mul[l][u[i]]][F.mul[m][v[i]]] for i in range(3))))
        assert got == set(self.subline_codes(s))
        return u, v

    def subline_of_block(self, u, v):
        """Subline index of L_<u,v>, or None if <u,v>_{F_q} is not scattered of rank 2."""
        F = self.F
        got = set()
        for l in self.Fq:
            for m in self.Fq:
                if (l, m) != (0, 0):
                    w = tuple(F.add[F.mul[l][u[i]]][F.mul[m][v[i]]] for i in range(3))
                    if w == (0, 0, 0):
                        return None
                    got.add(self._norm_code(w))
        if len(got) != self.q + 1:
            return None
        row = np.sort(self.code2idx[np.array(sorted(got))])[None, :]
        k = self.keys3(row)[0]
        pos = int(np.searchsorted(self.sub_keys3, k))
        assert self.sub_keys3[pos] == k and np.array_equal(self.sub_pts[pos], row[0])
        return pos
