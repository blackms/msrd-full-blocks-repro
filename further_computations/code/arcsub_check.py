#!/usr/bin/env python3
"""arcsub_check.py -- independent re-computation (own field code, no masks, no incremental counters) of the
exhaustive search of arcsub.c over F_9, dimension 4, one block E = <e1,e2>_{F_3} and points e3, e4 + others.
F_9 = F_3[i]/(i^2+1), elements a+bi coded as 3a+b.  Weight of a plane h: 2 - rank_{F_3}(h1,h2) + #points on h."""
import itertools, sys
def add(x, y): return ((x // 3 + y // 3) % 3) * 3 + (x % 3 + y % 3) % 3
def mul(x, y):
    a, b, c, d = x // 3, x % 3, y // 3, y % 3            # (a+bi)(c+di) = ac-bd + (ad+bc)i
    return ((a * c - b * d) % 3) * 3 + (a * d + b * c) % 3
ADD = [[add(x, y) for y in range(9)] for x in range(9)]; MUL = [[mul(x, y) for y in range(9)] for x in range(9)]
pts = [v for v in itertools.product(range(9), repeat=4) if any(v) and next(c for c in v if c) == 3]   # leading coeff 1 (=3)
n = len(pts); assert n == 820
def dot(u, v):
    s = 0
    for a, b in zip(u, v): s = ADD[s][MUL[a][b]]
    return s
def rk(a, b):                                           # rank over F_3 of two elements of F_9
    if a == 0 and b == 0: return 0
    if a == 0 or b == 0: return 1
    return 1 if any(MUL[a][c] == b for c in (3, 6)) else 2    # b = +-a
w0 = [2 - rk(h[0], h[1]) for h in pts]
on = [[x for x in range(n) if dot(pts[h], pts[x]) == 0] for h in range(n)]     # points on plane h
onset = [frozenset(o) for o in on]
def valid(S):
    S = set(S)
    return all(w0[h] + len(S & onset[h]) <= 3 for h in range(n))
e3 = pts.index((0, 0, 3, 0)); e4 = pts.index((0, 0, 0, 3))
assert valid([e3, e4])
L1 = [x for x in range(n) if x not in (e3, e4) and valid([e3, e4, x])]
print("points x with {e3,e4,x} admissible:", len(L1))
ok2 = {(x, y) for i, x in enumerate(L1) for y in L1[i + 1:] if valid([e3, e4, x, y])}
print("pairs {x,y} with {e3,e4,x,y} admissible:", len(ok2))
nbr = {x: set() for x in L1}
for x, y in ok2: nbr[x].add(y)
n5 = 0
for x, y in ok2:
    for z in nbr[x] & nbr[y]:
        if z > y and valid([e3, e4, x, y, z]): n5 += 1
print("triples {x,y,z} with {e3,e4,x,y,z} admissible (profile (2,1^5)):", n5)
