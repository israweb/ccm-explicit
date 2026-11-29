# sew_zrefine.py -- refinement of the first c-box for Theorem R (zeta): outer data on [lam2_0, 46.62] and its Rouche margins.
#  usage: python sew_zrefine.py lam2_0     ->  rou_outer_sewZr.{log,pkl}, sew_zrefine.log
import sys, math, os
sys.path.insert(0, '.')
import sew_zouter as SZ, rou_outer as RO, sew_zassemble as SA, rou_assemble as RA
D = './'
L0 = float(sys.argv[1])
for e in ('.pkl', '.log'):
    if os.path.exists(D + 'rou_outer_sewZr' + e): os.remove(D + 'rou_outer_sewZr' + e)
RO.run_fin('sewZr', L0, 46.62)
import pickle
A = pickle.load(open(D + 'rou_outer_sewZr.pkl', 'rb'))
log = open(D + 'sew_zrefine.log', 'w')
for b in A:
    ca, cb = b['c']; E14, E10, B = SA.consts(ca/(2*math.pi)*(1 + 1e-12))
    rows = [(r[0], r[1], r[4]) for r in b['rows']]; assert all(r[2] is not None for r in rows)
    m = RA.box_margins(ca, cb, rows, B, E14, ca/(2*math.pi)); dl = RA.delta_bound(m['eps'], cb)
    s = f"[{ca/(2*math.pi):.4f},{cb/(2*math.pi):.4f}] " + " ".join(f"{k}={m[k]:.4g}" for k in ['Z1_h','Z2_h','Z3_h','V','PiI_v','eps','W_I']) + f" ln delta<={dl[0]:.3f}"
    print(s); log.write(s + '\n')
