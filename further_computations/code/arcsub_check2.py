#!/usr/bin/env python3
"""arcsub_check2.py -- independent re-computation over F_9 of the two-block case of arcsub.c:
E = <e1,e2>_{F_3}, E' = <e3,e4>_{F_3}, points of PG(3,9); all point sets (no forced point, no symmetry) of size 1, 2, 3.
weight(plane h) = (2 - rk(h1,h2)) + (2 - rk(h3,h4)) + #points on h  <= 3."""
import itertools
def add(x, y): return ((x // 3 + y // 3) % 3) * 3 + (x % 3 + y % 3) % 3
def mul(x, y):
    a, b, c, d = x // 3, x % 3, y // 3, y % 3
    return ((a * c - b * d) % 3) * 3 + (a * d + b * c) % 3
ADD = [[add(x, y) for y in range(9)] for x in range(9)]; MUL = [[mul(x, y) for y in range(9)] for x in range(9)]
pts = [v for v in itertools.product(range(9), repeat=4) if any(v) and next(c for c in v if c) == 3]
n = len(pts)
def dot(u, v):
    s = 0
    for a, b in zip(u, v): s = ADD[s][MUL[a][b]]
    return s
def rk(a, b):
    if a == 0 and b == 0: return 0
    if a == 0 or b == 0: return 1
    return 1 if any(MUL[a][c] == b for c in (3, 6)) else 2
w0 = [4 - rk(h[0], h[1]) - rk(h[2], h[3]) for h in pts]
assert max(w0) <= 3
thr = [[h for h in range(n) if dot(pts[h], pts[x]) == 0] for x in range(n)]      # planes through point x
ok1 = [x for x in range(n) if all(w0[h] <= 2 for h in thr[x])]
print("admissible single points:", len(ok1))
thrset = [set(t) for t in thr]
pairs = [(x, y) for i, x in enumerate(ok1) for y in ok1[i + 1:] if all(w0[h] <= 1 for h in thrset[x] & thrset[y])]
print("admissible pairs:", len(pairs))
nb = {x: set() for x in ok1}
for x, y in pairs: nb[x].add(y)
tr = 0
for x, y in pairs:
    for z in nb[x] & nb[y]:
        if z > y and all(w0[h] <= 0 for h in thrset[x] & thrset[y] & thrset[z]): tr += 1
print("admissible triples (profile (2,2,1,1,1)):", tr)
