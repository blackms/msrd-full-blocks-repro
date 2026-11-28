"""Check of the bookkeeping in the proof of Lemma GF (pure Python, exact).
 (i)  for random scattered g:  det(D_g - diag(Z^{q^j})) = sum_S (-1)^{|S|} M(S^c) Z^{e(S)}  equals (-1)^m prod_{w in L_g}(Z - w)
      coefficient by coefficient (principal-minor expansion, signs, exponents);
 (ii) for the norm partition g_i = delta_i x^{q^s}:  prod_i p_i(y) = Y^{q-1} + d  in F[y_0..y_{m-1}];
 (iii) for random scattered g: proper principal minors all zero  <=>  g monomial.
"""
import itertools, random
from gf import GF, det
from flock_checks import prime_power

def dickson(F, q, m, coeffs):
    return [[F.pow(coeffs[(k - j) % m], q ** j) for k in range(m)] for j in range(m)]

def minors(F, G, m):
    M = {}
    for r in range(m + 1):
        for T in itertools.combinations(range(m), r):
            M[T] = 1 if r == 0 else det(F, [[G[a][b] for b in T] for a in T])
    return M

def polymul(F, A, B):
    C = {}
    for ea, ca in A.items():
        for eb, cb in B.items():
            e = ea + eb if isinstance(ea, int) else tuple(x + y for x, y in zip(ea, eb))
            C[e] = F.add(C.get(e, 0), F.mul(ca, cb))
    return {e: c for e, c in C.items() if c}

def run(q, m, trials=30):
    p, e = prime_power(q)
    F = GF(p, e * m)
    rnd = random.Random(q * 100 + m)
    theta = (q ** m - 1) // (q - 1)
    full = tuple(range(m))
    n_sc = n_mono = 0
    while n_sc < trials:
        if rnd.random() < 0.3:
            s = rnd.choice([s for s in range(1, m)])
            coeffs = [0] * m
            coeffs[s] = rnd.randrange(1, F.size)
        else:
            coeffs = [rnd.randrange(F.size) for _ in range(m)]
        g = lambda x: F.sum(F.mul(c, F.pow(x, q ** i)) for i, c in enumerate(coeffs))
        L = set(F.div(g(x), x) for x in range(1, F.size))
        if len(L) != theta or 0 in L:
            continue
        n_sc += 1
        G = dickson(F, q, m, coeffs)
        M = minors(F, G, m)
        # (i)
        lhs = {}
        for T, val in M.items():
            S = [j for j in range(m) if j not in T]
            ex = sum(q ** j for j in S)
            c = val if len(S) % 2 == 0 else F.neg(val)
            if c:
                lhs[ex] = F.add(lhs.get(ex, 0), c)
        rhs = {0: 1 if m % 2 == 0 else F.neg(1)}
        for w in L:
            rhs = polymul(F, rhs, {1: 1, 0: F.neg(w)})
        assert {k: v for k, v in lhs.items() if v} == rhs, (q, m, coeffs)
        # (iii)
        proper_zero = all(M[T] == 0 for T in M if 0 < len(T) < m)
        mono = sum(1 for c in coeffs if c) == 1
        assert proper_zero == mono, (q, m, coeffs)
        n_mono += mono
    # (ii)
    Fq = F.subfield(q)
    N = lambda z: F.pow(z, theta)
    for s in [s for s in range(1, m) if __import__("math").gcd(s, m) == 1]:
        prod = {tuple([0] * m): 1}
        d = 1
        for c in Fq[1:]:
            delta = next(z for z in range(1, F.size) if N(z) == c)
            coeffs = [0] * m
            coeffs[s] = delta
            G = dickson(F, q, m, coeffs)
            M = minors(F, G, m)
            pi = {}
            for T, val in M.items():
                if val:
                    ex = tuple(0 if j in T else 1 for j in range(m))
                    pi[ex] = val
            prod = polymul(F, prod, pi)
            d = F.mul(d, M[full])
        expect = {tuple([q - 1] * m): 1, tuple([0] * m): d}
        assert prod == expect, (q, m, s)
    print(f"q={q}, m={m}: (i) expansion = (-1)^m prod (Z-w) on {n_sc} scattered g ({n_mono} monomial); "
          f"(iii) proper principal minors vanish <=> monomial; (ii) prod p_i = Y^(q-1)+d for the norm partition: OK")

if __name__ == "__main__":
    for (q, m) in [(3, 2), (4, 2), (5, 2), (2, 3), (3, 3), (4, 3), (2, 4), (3, 4), (2, 5)]:
        run(q, m)
