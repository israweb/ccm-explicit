# rev_partner_V.py -- closed-form lower bound for the vertical Rouche margin V(lambda,d) of the partner,
# read off the certified box tables (repo certificates/sew/sew_passemble.log for 20<=lam^2<=1040,
# certificates/rou/rou_passemble.log for lam^2>=1040).  Each box [lo,hi] carries a margin valid on the whole box,
# so the closed form is stated in terms of the box floor: V(lambda,d) >= a*lo - b  for lambda^2 in [lo,hi].
import sys, re
import os
REPO = './'   # flat build/ directory (tools/mkwork.sh); in the repo the logs are certificates/sew/ and certificates/rou/
def boxes(fn):
    out = {}; d = None
    for line in open(REPO + fn):
        m = re.match(r'=== d = (\d+) ===', line)
        if m: d = int(m.group(1)); out.setdefault(d, []); continue
        f = line.split()
        if d is None or len(f) < 6: continue
        try: lo, hi, V = float(f[0]), float(f[1]), float(f[5])
        except ValueError: continue
        out[d].append((lo, hi, V))
    return out
A = boxes('sew_passemble.log'); B = boxes('rou_passemble.log')
for d in sorted(set(A) | set(B)):
    rows = A.get(d, []) + B.get(d, [])
    first = min((lo for lo, hi, V in rows if all(V2 > 0 for lo2, hi2, V2 in rows if lo2 >= lo)), default=None)
    for a in (2.0, 2.05):
        b = max(a*lo - V for lo, hi, V in rows if first is not None and lo >= first)
        print(f'd={d}: first box with all later V>0: lam2_lo={first};  V >= {a}*lam2_lo - {b:.2f} on all boxes with lam2_lo >= {first}'
              f'  (boxes: {len(rows)}, max lam2_hi={max(hi for lo,hi,V in rows):.4g})')
