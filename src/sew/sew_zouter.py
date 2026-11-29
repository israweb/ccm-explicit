# sew_zouter.py -- (paper/formal_partner_sew.md, section 4)  Lemmas O_X and M_b (zeta, form (b) in Z_III) on 44.4 <= lam^2 <= 100.
#  Same code as rou_outer.run_fin; only the input table is extended below lam^2 = 100:
#    E^(1)_4: 0.0037 on [37.05, 57.47], 0.0019 on [57.47, 100]  (formal_cover 8, r12_run);  E^(1)_0: 0.00113 on [17.42, 100];
#    B(lam) (R0 = 8, formal_J0_KD 2.4): 1.345 on [44.4, 57.47), 0.582 on [57.47, 100).
#  Validity of the other inputs at c >= 2 pi 44.4 = 279: G2.2 (M_out, c >= 62.5), Theorem E (n = 4: c >= 150), R3 (lam^2 >= 23.88).
#  usage: python sew_zouter.py   ->  rou_outer_sewZ.{log,pkl}
import sys, math
sys.path.insert(0, '.')
import rou_outer as RO
from flint import arb
_old = RO.consts
def consts(lam2_lo):
    if lam2_lo >= 100: return _old(lam2_lo)
    if lam2_lo >= 57.47: return arb('0.0019'), arb('0.00113'), arb('0.582')
    if lam2_lo >= 44.4: return arb('0.0037'), arb('0.00113'), arb('1.345')
    raise ValueError(lam2_lo)
RO.consts = consts
RO.LAM_BREAK = [57.47, 100.0, 1040.0, 1.5915e11]
if __name__ == '__main__':
    RO.run_fin('sewZ', 44.4, 100.0)
