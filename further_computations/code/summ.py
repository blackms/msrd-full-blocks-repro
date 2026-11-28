#!/usr/bin/env python3
"""summ.py outdir -- table of all quad4 runs (two monomial blocks + 3 points, dimension 4)."""
import sys, os, re, glob, collections

out = sys.argv[1]
rows = []
for fn in sorted(glob.glob(os.path.join(out, 'quad4_*.log'))):
    base = os.path.basename(fn)[:-4]
    parts = base.split('_')
    p, e, m = int(parts[1]), int(parts[2]), int(parts[3])
    tag = '_'.join(parts[4:]) or 'first'
    q = p ** e
    Q = q ** m
    cnt = collections.Counter()
    step1 = step2 = None
    for line in open(fn):
        if line.startswith('# step 1'):
            step1 = re.findall(r'\d+', line.split('pairs:', 1)[1])
        if line.startswith('# step 2'):
            step2 = re.findall(r'\d+', line.replace('step 2', '').replace('step 3', '').replace('dimension 4', ''))
        if not line.startswith('SOL'):
            continue
        d = dict((k, int(v)) for k, v in re.findall(r'(\w+)=(-?\d+)', line))
        s1, t1, s2, t2, nu, b = d['s1'], d['t1'], d['s2'], d['t2'], d['nu'], d['logb']
        typ = 'OTHER'
        if (s1, t1) == (s2, t2):
            s, t = s1, t1
            if (s + t) % m == 0 and (b + nu * pow(q, m - s, Q - 1)) % (Q - 1) == 0:
                typ = 'H'
            elif (t - 2 * s) % m == 0 and (b - nu * (1 + q ** s)) % (Q - 1) == 0:
                typ = 'P'
            elif (s - 2 * t) % m == 0 and (nu - b * (1 + q ** t)) % (Q - 1) == 0:
                typ = 'P'
        cnt[typ] += 1
    tm = ''
    tf = fn[:-4] + '.time'
    if os.path.exists(tf):
        tm = open(tf).read().strip().split('\n')[-1]
    done = step2 is not None
    rows.append((m, q, tag, step1[0] if step1 else '?', step1[1] if step1 else '?', cnt['H'], cnt['P'], cnt['OTHER'],
                 step2[0] if done else '-', step2[1] if done else '-', step2[2] if done else 'NOT FINISHED', tm))
print('| q | m | run | pair candidates | pair solutions | H | P | other | joined | pairwise-consistent | 2-block systems, dim 4 | time |')
print('|---|---|---|---|---|---|---|---|---|---|---|---|')
for r in sorted(rows):
    m, q = r[0], r[1]
    print('| %d | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |' % ((q, m) + r[2:]))
