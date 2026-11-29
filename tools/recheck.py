#!/usr/bin/env python3
"""Re-evaluate stored outputs build_rows/<id>.out against the CURRENT manifest row (after a comparison mode was corrected); rewrites build_rows/<id>.res keeping the runtime.
usage: tools/recheck.py tools/full.tsv id [id ...]"""
import os, re, sys
__file__ = os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), 'runcheck.py')
man, ids = sys.argv[1], sys.argv[2:]; sys.argv = ['x']
exec(compile(open(__file__).read().replace('\nmain()\n', '\n'), __file__, 'exec'))
R = os.path.join(ROOT, 'build_rows')
for line in open(man):
    if not line.strip() or line.startswith('#'): continue
    i, claim, est, mode, arg, cmd = line.rstrip('\n').lstrip('~').split('\t')
    if i not in ids: continue
    old = open(os.path.join(R, i + '.res')).readline()
    dt = float(re.search(r'\s([\d.]+)s\s', old).group(1))
    ok, msg = check(mode, arg, open(os.path.join(R, i + '.out')).read())
    open(os.path.join(R, i + '.res'), 'w').write('%-4s %-14s %6.1fs  %-8s %s  [%s]\ntotal 0s\n' % ('PASS' if ok else 'FAIL', i, dt, mode, msg, claim))
    print(open(os.path.join(R, i + '.res')).readline().strip()[:150])
