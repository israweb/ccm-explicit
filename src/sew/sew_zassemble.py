# sew_zassemble.py -- (paper/formal_partner_sew.md, section 4)  assembly of Theorem R (zeta) on 44.4 <= lam^2 < 100.
#  Same margins as rou_assemble.box_margins, with three replacements:
#   (1) Z_I is Z_I(8) (|Re z| <= 8, as Z_II(8) of D-II* starts at |Re z| = 8): C_R(8) per c-box from sew_zcr8.json (max over the
#       certified G3 cells meeting the box) instead of C_R(10);
#   (2) the pole part P_lambda for c < 628 (Lemma P below), instead of the blanket 1e-250:
#       |h(0)| <= (D_0 + D_4) |psi_0(0)| |psi_4(0)|,  D_0 <= 15.03 c^{1/2} e^{-2c},  D_4 <= 2728.2 c^{9/2} e^{-2c} (Theorem Lambda, c >= 100),
#       |psi_n(0)|^2 <= 1 + 2 sqrt(E_n/(1-eps)),  E_n <= 1.001 E^0_n;  on the contour |s|, |1-s| >= 1/2 => |P_lambda| <= |h(0)| lam^{1/2};
#   (3) input tables (E^(1)_n, B) below lam^2 = 100 as in sew_zouter.py; outer data from rou_outer_sewZ.pkl.
import sys, math, json, pickle
sys.path.insert(0, '.')
from flint import arb, ctx
import rou_assemble as RA
ctx.prec = 100
PI = arb.pi(); D = './'
CR8 = json.load(open(D + 'sew_zcr8.json'))

def pole_rel(c):
    """upper bound of |P_lambda| / (53.71 c^{11/4} e^{-c}) on the contour (Lemma P), c >= 100"""
    c = arb(c); lam = (c/(2*PI)).sqrt(); eps = 1/lam**2
    p0 = (1 + 2*(arb('1.001')*2*PI/(1 - eps)).sqrt()).sqrt(); p4 = (1 + 2*(arb('1.001')*18*PI/(1 - eps)).sqrt()).sqrt()
    h0 = (arb('15.03')*c.sqrt() + arb('2728.2')*c**arb(4.5))*(-2*c).exp()*p0*p4
    return h0*lam.sqrt()/(RA.KB*c**(arb(11)/4)*(-c).exp())

def lnR_up(c):
    c_ = arb(c); pr = pole_rel(c)
    return RA.KB.log() + arb(11)/4*c_.log() - c_ + (1 + pr).log()

def CRbox(lam2):
    # called by box_margins with lam2 = lower end of the c-box; use the max over cells with lam2b > lam2 and lam2a < lam2*1.06
    S = [o['CR8'] for o in CR8 if o['lam2b'] > lam2 and o['lam2a'] < lam2*1.06]
    return arb(max(S))

def consts(lam2_lo):
    if lam2_lo >= 57.47: return arb('0.0019'), arb('0.00113'), arb('0.582')
    return arb('0.0037'), arb('0.00113'), arb('1.345')

RA.lnR_up = lnR_up; RA.CR10 = CRbox
if __name__ == '__main__':
    log = open(D + 'sew_zassemble.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    for c in (2*math.pi*44.4, 2*math.pi*57.47, 2*math.pi*100):
        P(f"Lemma P: c = {c:.2f}: |P_lambda|/(53.71 c^(11/4) e^-c) <= {float(pole_rel(c).upper()):.3e}")
    A = pickle.load(open(D + 'rou_outer_sewZ.pkl', 'rb'))
    allm = []
    for b in A:
        ca, cb = b['c']; E14, E10, B = consts(ca/(2*math.pi)*(1 + 1e-12))
        assert abs(float(B.mid()) - b['B']) < 1e-9, (ca, b['B'])
        rows = [(r[0], r[1], r[4]) for r in b['rows']]
        assert all(r[2] is not None for r in rows)
        m = RA.box_margins(ca, cb, rows, B, E14, ca/(2*math.pi))
        allm.append((ca, cb, m))
    keys = ['Z1_h', 'Z2_h', 'Z3_h', 'V', 'PiI_v', 'eps', 'W_I']
    P("lam2_lo      lam2_hi    " + "  ".join(f"{k:>10s}" for k in keys) + "   lnzeta_v   ln delta")
    for (ca, cb, m) in allm:
        dl = RA.delta_bound(m['eps'], cb)
        m['lndelta'] = dl[0]
        P(f"{ca/(2*math.pi):10.5g} {cb/(2*math.pi):10.5g} " + "  ".join(f"{m[k]:10.4g}" for k in keys)
          + f"   {m['lnzeta_v']:9.3f}   {dl[0]:.3f} (r1={dl[1]}, rho2={dl[2]:.2f})")
    P("MIN margins: " + ", ".join(f"{k}={min(m[k] for _,_,m in allm):.4g}" for k in keys))
    pickle.dump(allm, open(D + 'sew_zassemble.pkl', 'wb'))
