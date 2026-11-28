#!/usr/bin/env python3
"""gen_sys.py -- write a system file for validate.c from a monomial description (logs only).
usage: gen_sys.py p e m skip k "pts" block [block ...]
  pts   = comma list of coordinate indices (0-based) carrying a point <e_j>, or '-' for none
  block = "a1,a2,..,ak:h1,h2,..,hk"  (a_i = log of coefficient, 'Z' not allowed; h_i exponent of q)
          meaning U = {(a_i x^(q^h_i))_i : x in F}, F_q-basis x = w^0..w^(m-1).
Only integer arithmetic on logarithms is used (no field tables)."""
import sys
p, e, m, skip, k = map(int, sys.argv[1:6])
pts = [] if sys.argv[6] == '-' else [int(s) for s in sys.argv[6].split(',')]
q = p ** e; Q = q ** m
blocks = []
for spec in sys.argv[7:]:
    a, h = spec.split(':')
    a = [int(s) for s in a.split(',')]; h = [int(s) for s in h.split(',')]
    assert len(a) == k and len(h) == k
    blocks.append((a, h))
print(p, e, m, skip, k, len(blocks) + len(pts))
for a, h in blocks:
    print(m)
    for i in range(m):
        print(' '.join(str((a[j] + i * pow(q, h[j] % m, Q - 1)) % (Q - 1)) for j in range(k)))
for j in pts:
    print(1)
    print(' '.join('0' if i == j else '-1' for i in range(k)))
