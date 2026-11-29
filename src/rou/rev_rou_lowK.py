# rev_rou_lowK.py -- recompute the margins of the refined first box [45.6, 46.62] (sew_zrefine.py) with K = 53.71
#  from the stored outer data rou_outer_sewZr.pkl (the outer chain itself does not depend on K; no rerun needed).
import sys, math, pickle
sys.path.insert(0, '.')
import sew_zassemble as SA, rou_assemble as RA
D = './'
A = pickle.load(open(D + 'rou_outer_sewZr.pkl', 'rb'))
log = open(D + 'rev_rou_lowK.log', 'w')
log.write(f"K = {RA.KB}\n")
for b in A:
    ca, cb = b['c']; E14, E10, B = SA.consts(ca/(2*math.pi)*(1 + 1e-12))
    rows = [(r[0], r[1], r[4]) for r in b['rows']]; assert all(r[2] is not None for r in rows)
    m = RA.box_margins(ca, cb, rows, B, E14, ca/(2*math.pi)); dl = RA.delta_bound(m['eps'], cb)
    s = f"[{ca/(2*math.pi):.4f},{cb/(2*math.pi):.4f}] " + " ".join(f"{k}={m[k]:.4g}" for k in ['Z1_h','Z2_h','Z3_h','V','PiI_v','eps','W_I']) + f" ln delta<={dl[0]:.3f}"
    print(s); log.write(s + '\n')
