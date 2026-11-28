#!/usr/bin/env python3
"""analyse_sol.py logfile [logfile ...] -- classify the two-block solutions (SOL lines of pairs3/quad4).
File names must look like  <prog>_<p>_<e>_<m>[...].log .
Types (block 1 = all ones, block 2 = (a x^(q^s), b x^(q^t), x), a = w^nu):
  H (twisted hyperbola, doubly extended LRS):  t = -s,  b = a^(-q^(-s))
  P (twisted parabola, ghost at an end):       t = 2s,  b = a^(1+q^s);   or s = 2t, a = b^(1+q^t)
anything else is reported as OTHER."""
import sys, re, collections, os

for fn in sys.argv[1:]:
    parts = os.path.basename(fn).split('.')[0].split('_')
    p, e, m = int(parts[1]), int(parts[2]), int(parts[3])
    q = p ** e
    Q = q ** m
    cnt = collections.Counter()
    other = []
    summary = []
    for line in open(fn):
        if line.startswith('# step'):
            summary.append(line.strip())
        if not line.startswith('SOL'):
            continue
        d = dict((k, int(v)) for k, v in re.findall(r'(\w+)=(-?\d+)', line))
        s1, t1, s2, t2, nu, b = d['s1'], d['t1'], d['s2'], d['t2'], d['nu'], d['logb']
        typ = None
        if (s1, t1) == (s2, t2):
            s, t = s1, t1
            if (s + t) % m == 0 and (b + nu * pow(q, m - s, Q - 1)) % (Q - 1) == 0:
                typ = 'H'
            elif (t - 2 * s) % m == 0 and (b - nu * (1 + q ** s)) % (Q - 1) == 0:
                typ = 'P'
            elif (s - 2 * t) % m == 0 and (nu - b * (1 + q ** t)) % (Q - 1) == 0:
                typ = 'P'
        if typ is None:
            other.append(line.strip())
            typ = 'OTHER'
        cnt[typ] += 1
    print("(q,m)=(%d,%d) %s: " % (q, m, os.path.basename(fn)) + ', '.join("%s: %d" % kv for kv in sorted(cnt.items())))
    for srow in summary:
        print('    ' + srow)
    for o in other[:6]:
        print('    OTHER:', o)
