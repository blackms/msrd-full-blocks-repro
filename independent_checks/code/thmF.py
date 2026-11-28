"""Theorem F(b),(c): number of equivalence classes of two-dimensional MSRD systems with profile (m^{q-1},1,1),
counted on actual subspaces, from the definition of equivalence (GL(2,Q), one scalar per block, block permutations).
The two points are normalised to <(1,0)>, <(0,1)> (GL(2,Q) is transitive on ordered pairs of points); the remaining
group is {diag(alpha,beta)} and the swap of coordinates; diag(alpha,beta) = beta * diag(alpha/beta,1) and the global
scalar is absorbed by block scalars.  Blocks = graphs {(f(x),x)} of q-polynomials given by VALUE TABLES.
mode full: candidates = ALL q-polynomials whose value sets f(x)/x are scattered, avoid 0, and lie in an exact cover of F^*
           (no use of Lemma L);  mode mono: candidates = delta*x^(q^s), gcd(s,m)=1 (uses Lemma L).
Usage: thmF.py p n e mode"""
import sys, itertools
from math import gcd
import numpy as np
p, n, e, mode = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
Q, q, m = p**n, p**e, n // e
th = (Q - 1) // (q - 1)
def digs(a): return [(a // p**i) % p for i in range(n)]
def undig(d): return sum(x * p**i for i, x in enumerate(d))
def addraw(a, b): return undig([(x + y) % p for x, y in zip(digs(a), digs(b))])
def smul(a, s): return undig([(x * s) % p for x in digs(a)])
top = Q // p
EXP = None
for t in range(1, Q):
    red = smul(t, p - 1); a = 1; seq = [1]; ok = True
    for i in range(1, Q):
        d = a // top; a = (a % top) * p
        if d: a = addraw(a, smul(red, d))
        if i < Q - 1:
            if a == 1: ok = False; break
            seq.append(a)
    if ok and a == 1: EXP = seq; break
EXPa = np.array(EXP * 3, dtype=np.int64); LOG = np.zeros(Q, dtype=np.int64); LOG[np.array(EXP)] = np.arange(Q - 1)
if p == 2:
    def vadd(a, b): return a ^ b
else:
    D = np.array([digs(a) for a in range(Q)], dtype=np.int64); W = np.array([p**i for i in range(n)], dtype=np.int64)
    def vadd(a, b): return ((D[a] + D[b]) % p) @ W
def vmul(a, b):
    a = np.asarray(a); b = np.asarray(b); r = EXPa[(LOG[a] + LOG[b]) % (Q - 1)]; return np.where((a == 0) | (b == 0), 0, r)
X = np.arange(Q, dtype=np.int64)
def frob(i): return np.where(X == 0, 0, EXPa[(LOG[X] * pow(q, i, Q - 1)) % (Q - 1)])
FR = [frob(i) for i in range(m)]
def table(coef):
    v = np.zeros(Q, dtype=np.int64)
    for i, c in enumerate(coef):
        if c: v = vadd(v, vmul(c, FR[i]))
    return v
def valueset(T):  # logs of T(x)/x over representatives, or None if not theta distinct non-zero values
    xs = np.array(EXP[:th]); v = T[xs]
    if (v == 0).any(): return None
    l = (LOG[v] - LOG[xs]) % (Q - 1)
    return frozenset(l.tolist()) if len(set(l.tolist())) == th else None
cands = []  # (valueset, table)
if mode == 'full':
    bysets = {}
    for coef in itertools.product(range(Q), repeat=m):
        T = table(coef); vs = valueset(T)
        if vs is not None: bysets.setdefault(vs, []).append(T)
    sets = list(bysets); full = frozenset(range(Q - 1)); covers = []
    def dfs(cur, chosen):
        if len(chosen) == q - 1:
            if cur == full: covers.append(list(chosen))
            return
        low = min(full - cur)
        for s in sets:
            if low in s and not (s & cur): dfs(cur | s, chosen + [s])
    dfs(frozenset(), [])
    print(f"(q,m)=({q},{m}) full mode: scattered value sets avoiding 0: {len(sets)}; exact covers of F^*: {len(covers)}")
    assert len(covers) == 1
    cover = covers[0]
    for s in cover:
        for T in bysets[s]: cands.append((s, T))
else:
    cover = [frozenset(range(c, Q - 1, q - 1)) for c in range(q - 1)]
    for s in (range(1, m) if mode == 'mono' else []):
        if gcd(s, m) != 1: continue
        for l in range(Q - 1):
            coef = [0] * m; coef[s] = EXP[l]; T = table(coef); cands.append((cover[(l * th) % (Q - 1) % (q - 1)] if False else valueset(T), T))
# block classes up to F^*-scalar: a*graph(T) = graph(y -> a*T(y/a)).  Identify classes by canonical representative search.
reps = []  # list of (valueset, table)
def same_class(T, R):
    # exists a with T(a y) = a R(y) for all y; y=1 gives T(a) = a R(1): candidates a
    r1 = R[1]
    A = X[1:][T[X[1:]] == vmul(X[1:], r1)]
    for a in A[:1] if len(A) else []:  # all such a differ by F_q^* scalars (scattered); one test suffices
        ay = vmul(a, X)
        if np.array_equal(T[ay], vmul(a, R)): return True
    return False
def classify(T, vs):
    for i, (vs2, R) in enumerate(reps):
        if vs2 == vs and same_class(T, R): return i
    return None
if mode == 'fast':  # representatives delta = g^c (c < q-1), s unit: uses the addendum of Lemma L for completeness; distinctness is tested
    cands = []
    for s in range(1, m):
        if gcd(s, m) != 1: continue
        for c in range(q - 1):
            coef = [0] * m; coef[s] = EXP[c]; T = table(coef); vs = valueset(T); assert classify(T, vs) is None; reps.append((vs, T))
for vs, T in cands:
    if classify(T, vs) is None: reps.append((vs, T))
nc = len(reps); per = {s: [i for i, (v, _) in enumerate(reps) if v == s] for s in cover}
print(f"(q,m)=({q},{m}) {mode}: candidate q-polys {len(cands)}; blocks up to scalar: {nc} ({[len(per[s]) for s in cover]} per value set)")
# generators: diag(g,1): T -> g*T ; swap: T -> T^{-1} (inverse map)
g = EXP[1]
def act_scale(T): return vmul(g, T)
def act_swap(T):
    inv = np.zeros(Q, dtype=np.int64); inv[T] = X; return inv
def perm(act):
    out = []
    for vs, T in reps:
        T2 = act(T); vs2 = valueset(T2); j = classify(T2, vs2); assert j is not None; out.append(j)
    return out
P1, P2 = perm(act_scale), perm(act_swap)
systems = [frozenset(c) for c in itertools.product(*[per[s] for s in cover])]
seen = set(); norb = 0
for S in systems:
    if S in seen: continue
    norb += 1; stack = [S]; seen.add(S)
    while stack:
        A = stack.pop()
        for P in (P1, P2):
            Bs = frozenset(P[i] for i in A)
            if Bs not in seen: seen.add(Bs); stack.append(Bs)
assert seen == set(systems)
phi = sum(1 for s in range(1, m) if gcd(s, m) == 1)
if m == 2: formula = 1
else: formula = (sum(phi**gcd(r, q - 1) for r in range(q - 1)) + ((q % 2) * ((q - 1) // 2) * phi**((q - 1) // 2))) // (2 * (q - 1))
print(f"systems up to block scalars: {len(systems)}; ORBITS (equivalence classes): {norb}; formula of Theorem F(c): {formula}; {'MATCH' if norb == formula else '*** MISMATCH ***'}")
