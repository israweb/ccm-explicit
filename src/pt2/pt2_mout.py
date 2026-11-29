# pt2_mout.py -- M_out^(1) for the partner (Theorem G2.2 for Wt^e_1, X in [2.95, 3]): collects the five discs of pt1_outer.py
#  (logs pt1_outer_a.log: discs 0,1,2;  pt1_outer_b.log: discs 3,4) and checks that every disc of g2_outer_bound.DISCS is present.
import re, sys
sys.path.insert(0, '.')
rows = []
for f in ('pt1_outer_a.log', 'pt1_outer_b.log'):
    for line in open('./' + f):
        m = re.search(r"disc \|zeta-(\S+)\|<=([\d.]+) \(R=([\d.]+)\).*sup\|theta/eps\^4\| <= \[([\d.]+) \+/- ([\d.e-]+)\]", line)
        if m: rows.append((m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4)) + float(m.group(5))))
DISCS = [(0.10, 0.13, 0.18), (0.33, 0.17, 0.22), (0.58, 0.32, 0.38), (0.86, 0.36, 0.42), (0.82-0.33j, 0.22, 0.27)]
have = {(complex(z.strip('()')), r, R) for (z, r, R, _) in rows}
assert all((complex(z), r, R) in have for (z, r, R) in DISCS), 'missing disc'
for z, r, R, M in rows: print(f"disc |zeta-{z}| <= {r} (R={R}):  sup|theta/eps^4| <= {M:.6g}")
print(f"M_out^(1) <= {max(M for *_, M in rows):.6g}  (all {len(DISCS)} discs present)")
