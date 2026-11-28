"""S1 from the definition: sum-rank weight distributions of the F_32 codes (own code).

Code: generator (A | I_k), A = k x 5 Moore matrix (beta_j^{2^i}), i = 0..k-1, beta an F_2-basis of F_32.
Sum-rank weight of c = (c_1..c_5 | c_6.. ) = rank_{F_2}(c_1..c_5) + #{nonzero remaining entries}.
Also the duals (generator (I_5 | A^T) in char 2), and the profile with one point deleted.
"""
import sys
import numpy as np
from gf import GF

F = GF(32)
Q = 32


def rank2(cols):
    """F_2-rank of the tuple of field elements (bit-vectors) cols[j] (arrays of equal length), vectorised."""
    n = len(cols[0])
    basis = [np.zeros(n, dtype=np.int64) for _ in range(5)]
    rk = np.zeros(n, dtype=np.int64)
    for v in cols:
        v = v.copy()
        for b in range(4, -1, -1):
            has = ((v >> b) & 1) == 1
            piv = basis[b] != 0
            red = has & piv
            v = np.where(red, v ^ basis[b], v)
            new = has & ~piv
            basis[b] = np.where(new, v, basis[b])
            rk += new
            v = np.where(new, 0, v)
    return rk


def all_vectors(k, lo, hi):
    """rows lo..hi-1 of the enumeration of F^k (base-32 digits)"""
    idx = np.arange(lo, hi, dtype=np.int64)
    return [(idx >> (5 * i)) & 31 for i in range(k)]


def lin_comb(coefs, consts):
    """sum_i coefs[i] * consts[i], coefs arrays, consts python ints"""
    acc = np.zeros(len(coefs[0]), dtype=np.int64)
    for c, g in zip(coefs, consts):
        acc ^= F.mult[g][c]
    return acc


def weight_distribution(k, blockcols, pointcols, chunk=1 << 20):
    """blockcols: list of 5 columns (each a length-k list of field elements) forming the rank block;
    pointcols: list of columns (length k) = Hamming coordinates."""
    N = 5 + len(pointcols)
    hist = np.zeros(N + 1, dtype=np.int64)
    total = Q ** k
    for lo in range(0, total, chunk):
        a = all_vectors(k, lo, min(total, lo + chunk))
        blk = [lin_comb(a, col) for col in blockcols]
        w = rank2(blk)
        for col in pointcols:
            w = w + (lin_comb(a, col) != 0)
        hist += np.bincount(w, minlength=N + 1)
    return hist


def moore(k, beta):
    return [[F.pw(b, 2 ** i) for b in beta] for i in range(k)]  # k x 5


def run(beta, label):
    print("== basis", label, beta)
    # basis check
    assert rank2([np.array([b]) for b in beta])[0] == 5
    for (k, npts) in ((4, 4), (4, 3), (5, 5), (5, 4), (3, 3)):
        A = moore(k, beta)
        blockcols = [[A[i][j] for i in range(k)] for j in range(5)]
        pointcols = [[1 if i == j else 0 for i in range(k)] for j in range(npts)]
        N = 5 + npts
        h = weight_distribution(k, blockcols, pointcols)
        d = int(np.nonzero(h[1:])[0][0]) + 1
        M = 31 + npts
        kappa = min(k, N - k)
        print(f"profile (5,1^{npts}) k={k}: N={N} d={d} Singleton={N-k+1} MSRD={d==N-k+1} "
              f"kappa={kappa} M={M} Q+1=33 weightdist={h.tolist()}")
        # dual: generator (I_5 | A^T) restricted to the kept point columns when npts == k
        if npts == k:
            kd = N - k  # = 5
            blockcols_d = [[1 if i == j else 0 for i in range(5)] for j in range(5)]
            pointcols_d = [[A[r][i] for i in range(5)] for r in range(k)]  # column r = row r of A
            # orthogonality check G H^T = 0 : row i of G = (A[i][:], e_i), row u of H = (e_u, A[:,u])
            for i in range(k):
                for u in range(5):
                    assert F.add(A[i][u], A[i][u]) == 0
            hd = weight_distribution(kd, blockcols_d, pointcols_d)
            dd = int(np.nonzero(hd[1:])[0][0]) + 1
            print(f"   dual: dim={kd} d={dd} Singleton={N-kd+1} MSRD={dd==N-kd+1} weightdist={hd.tolist()}")


if __name__ == "__main__":
    # basis 1: polynomial basis 1, X, X^2, X^3, X^4 = ints 1,2,4,8,16
    run([1, 2, 4, 8, 16], "polynomial")
    # basis 2: a normal basis if g^(2^i) independent, else a random independent 5-tuple
    rng = np.random.default_rng(7)
    while True:
        beta = [int(x) for x in rng.integers(1, 32, size=5)]
        if rank2([np.array([b]) for b in beta])[0] == 5:
            break
    run(beta, "random")
