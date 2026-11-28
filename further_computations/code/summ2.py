#!/usr/bin/env python3
"""summ2.py outdir -- condensed table: one row per (q,m), all finished quad4 runs must agree."""
import sys, os, re, glob, collections
out = sys.argv[1]
data = collections.defaultdict(list)
for fn in sorted(glob.glob(os.path.join(out, 'quad4_*.log'))):
    parts = os.path.basename(fn)[:-4].split('_')
    p, e, m = int(parts[1]), int(parts[2]), int(parts[3]); tag = '_'.join(parts[4:]) or 'first'
    q = p ** e; Q = q ** m
    cnt = collections.Counter(); s1 = s2 = None; nsol_lines = 0
    for line in open(fn):
        if line.startswith('# step 1'): s1 = re.findall(r'\d+', line.split('pairs:', 1)[1])
        if line.startswith('# step 2'): s2 = re.findall(r'\d+', line.replace('step 2', '').replace('step 3', '').replace('dimension 4', ''))
        if not line.startswith('SOL'): continue
        nsol_lines += 1
        d = dict((k, int(v)) for k, v in re.findall(r'(\w+)=(-?\d+)', line))
        s, t, sp, tp, nu, b = d['s1'], d['t1'], d['s2'], d['t2'], d['nu'], d['logb']
        typ = 'O'
        if (s, t) == (sp, tp):
            if (s + t) % m == 0 and (b + nu * pow(q, m - s, Q - 1)) % (Q - 1) == 0: typ = 'H'
            elif (t - 2 * s) % m == 0 and (b - nu * (1 + q ** s)) % (Q - 1) == 0: typ = 'P'
            elif (s - 2 * t) % m == 0 and (nu - b * (1 + q ** t)) % (Q - 1) == 0: typ = 'P'
        cnt[typ] += 1
    if s2 is None: continue
    types = (cnt['H'], cnt['P'], cnt['O']) if nsol_lines else None
    data[(m, q)].append((tag, int(s1[0]), int(s1[1]), types, int(s2[0]), int(s2[1]), int(s2[2])))
print('| (q,m) | pair candidates | pair solutions (H + P + other) | joined (h,h′,ν,a_2,a_3) | pairwise consistent | two-block systems, k = 4 | runs (all agree) |')
print('|---|---|---|---|---|---|---|')
for (m, q), runs in sorted(data.items()):
    key = set((r[1], r[2], r[4], r[5], r[6]) for r in runs)
    tys = set(r[3] for r in runs if r[3] is not None)
    assert len(key) == 1 and len(tys) <= 1, ((q, m), key, tys)
    c, s, j, pc, sy = key.pop(); ty = tys.pop() if tys else None
    print('| (%d,%d) | %d | %d = %s | %d | %d | **%d** | %d: %s |' % (q, m, c, s, ('%d + %d + %d' % ty) if ty else '?', j, pc, sy, len(runs), ', '.join(r[0] for r in runs)))
