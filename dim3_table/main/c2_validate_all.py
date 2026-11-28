"""validate ALL normal-form solutions of c2_dim3_ext.py from the definition (all lines), for the cases with many solutions"""
import sys
import c2_dim3_ext as c2
for (p, e, m, ext) in [(2, 1, 5, 2), (2, 1, 5, 3), (2, 2, 3, 2), (2, 2, 3, 3), (3, 1, 2, 2), (2, 1, 7, 3), (2, 1, 7, 2)]:
    sols, nl, C, rep = c2.main(p, e, m, ext, validate=10 ** 6)
    sys.stdout.flush()
