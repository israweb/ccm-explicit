#!/usr/bin/env python3
"""Build the table of certificates/RERUN_REPORT.md from build_rows/*.res (written by tools/rerun_one.sh)."""
import os, re, sys
R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'build_rows')
notes = {}
nf = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rerun_notes.tsv')
if os.path.exists(nf):
    for l in open(nf):
        if l.strip() and not l.startswith('#'):
            a = l.rstrip('\n').split('\t'); notes[a[0]] = a[1] if len(a) > 1 else ''
rows = []
for f in sorted(os.listdir(R)):
    if not f.endswith('.res'): continue
    l = open(os.path.join(R, f)).readline().rstrip()
    m = re.match(r'(PASS|FAIL|WARN)\s+(\S+)\s+([\d.]+)s\s+(\S+)\s+(.*?)\s+\[(.*)\]$', l)
    if not m: continue
    tag, i, dt, mode, msg, claim = m.groups()
    rows.append((i, tag, float(dt), mode, msg, notes.get(i, '')))
print('| row | result | runtime | mode | comparison | notes |\n|---|---|---|---|---|---|')
for i, tag, dt, mode, msg, n in rows:
    res = {'PASS': 'match', 'FAIL': 'MISMATCH', 'WARN': 'MISMATCH'}[tag]
    t = '%.0f s' % dt if dt < 600 else '%.1f min' % (dt / 60) if dt < 7200 else '%.2f h' % (dt / 3600)
    print('| `%s` | %s | %s | %s | %s | %s |' % (i, res, t, mode, msg.replace('|', '/')[:140], n))
