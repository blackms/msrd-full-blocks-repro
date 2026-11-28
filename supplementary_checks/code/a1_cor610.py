"""Cor. 6.10 of the source on the three F_32 profiles of Theorem E.

(1) lambda_j(n) from its definition (minimum over 0 <= a <= n, |a| = j), M(n), the bound Q+1+lambda_{kappa-2}(n).
(2) the three systems G_k (minus points) are MSRD: complete test on all hyperplanes, from the definition
    wt(H) = sum_i dim_{F_2}(U_i cap H), own field code.
"""
import sys as _pk  # packaging change (4 lines): usage message; no line of the computation is touched
if __name__ == "__main__" and len(_pk.argv) > 1 and _pk.argv[1] in ("-h", "--help"):
    print("usage: python a1_cor610.py [full]      (full: also the system G_5 with 5 points, about 25 s)")
    _pk.exit(0)
import itertools
import sys
from ff import GF

q, m = 2, 5
Q = q ** m


def theta(n):
    return (q ** (n + 1) - 1) // (q - 1) if n >= 0 else 0


def lam(j, n):
    best = None
    for a in itertools.product(*[range(x + 1) for x in n]):
        if sum(a) != j:
            continue
        v = sum(theta(ni - 1) - theta(ni - ai - 1) for ni, ai in zip(n, a))
        best = v if best is None else min(best, v)
    return best


print("q = 2, m = 5, Q + 1 =", Q + 1)
print("profile | k | N | kappa | M(n) | lambda_{kappa-2} | Q+1+lambda | attained")
rows = [((5, 1, 1, 1), 4), ((5, 1, 1, 1, 1), 4), ((5, 1, 1, 1, 1), 5), ((5, 1, 1, 1, 1, 1), 5)]
for n, k in rows:
    N = sum(n)
    kappa = min(k, N - k)
    M = sum(theta(x - 1) for x in n)
    l = lam(kappa - 2, n)
    print(n, "|", k, "|", N, "|", kappa, "|", M, "|", l, "|", Q + 1 + l, "|", "EQUALITY" if M == Q + 1 + l else "not attained (slack %d)" % (Q + 1 + l - M))

# (2) MSRD test from the definition
F = GF(2, 5)


def kerdim(coefs):
    """dim_{F_2} of the kernel of x -> sum_i coefs[i] x^(2^i) on F_32"""
    z = 0
    for x in range(Q):
        v = 0
        for i, c in enumerate(coefs):
            if c:
                v ^= F.mul(c, F.pw(x, 2 ** i))
        if v == 0:
            z += 1
    return z.bit_length() - 1


kd_cache = {}


def max_weight(k, npoints):
    """system ( {(x, x^2, ..., x^(2^(k-1)))}, <e_1>, ..., <e_npoints> ) in F^k: max hyperplane weight"""
    best = 0
    # hyperplanes = non-zero l up to scalars: first non-zero coordinate 1
    for lead in range(k):
        for rest in itertools.product(range(Q), repeat=k - lead - 1):
            l = (0,) * lead + (1,) + rest
            if l not in kd_cache:
                kd_cache[l] = kerdim(l)
            w = kd_cache[l] + sum(1 for i in range(npoints) if l[i] == 0)
            if w > best:
                best = w
    return best


for k, npts in [(4, 3), (4, 4)]:
    kd_cache.clear()
    mw = max_weight(k, npts)
    N = 5 + npts
    print("G_%d with %d points: N = %d, max hyperplane weight = %d, d = %d, Singleton N-k+1 = %d, MSRD: %s"
          % (k, npts, N, mw, N - mw, N - k + 1, N - mw == N - k + 1))
if len(sys.argv) > 1 and sys.argv[1] == "full":
    kd_cache.clear()
    k, npts = 5, 5
    mw = max_weight(k, npts)
    N = 10
    print("G_5 with 5 points: N = 10, max hyperplane weight = %d, d = %d, Singleton = %d, MSRD: %s" % (mw, N - mw, N - k + 1, N - mw == N - k + 1))

# hyperplane-weight histogram of (5,1^4), k = 4 (compare with f32/main/c8_verify_cex.c: 8680 / 18910 / 5270 / 965)
hist = {}
k, npts = 4, 4
for lead in range(k):
    for rest in itertools.product(range(Q), repeat=k - lead - 1):
        l = (0,) * lead + (1,) + rest
        w = kerdim(l) + sum(1 for i in range(npts) if l[i] == 0)
        hist[w] = hist.get(w, 0) + 1
print("hyperplane-weight histogram of (5,1^4), k = 4:", sorted(hist.items()),
      "; codeword weight distribution 31 * (hyperplanes of weight N - w):", sorted((9 - w, 31 * c) for w, c in hist.items()))
