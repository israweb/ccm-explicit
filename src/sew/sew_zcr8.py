# sew_zcr8.py -- (paper/formal_partner_sew.md, section 4)  C_R(8) of Theorem G3 (zeta) on 13 <= lam^2 <= 1000 and the
#  Z_I(8)-condition of Theorem R:  m_W(8) - C_R(8) eps^2 - |P_dip| > 0  (|P_dip| <= 5e-15 on Im z = +-1, formal_J0_KD 3.1).
#  C_R(R0) = (K_tot/eps^2) Gamma_g(R0) + (kappa/eps^2) sup|calW_m|  (formal_G3 4.2, same formula as j0_g3.py), per certified cell
#  of j0_g3_1.01.json (Kt_e2, kap_e4 are rigorous upper bounds written as floats; we inflate them by 1e-9 relative).
import sys, json, math
sys.path.insert(0, '.')
from flint import arb, acb, ctx
ctx.prec = 200
from g3_const import Gamma_g
pi = arb.pi()
D = './'
G8 = arb(Gamma_g(8)[0].upper())
G10 = arb(Gamma_g(10)[0].upper())
print(f"Gamma_g(8) <= {float(G8.upper()):.6f}   (check: Gamma_g(10) <= {float(G10.upper()):.4f}, j0_g3.log: 51.1577)")
a0q = arb(3)/(512*pi**2); a4q = arb(213)/(512*pi**2)
def Wdata(R0, eps):
    Rz2 = arb(R0)**2 + 1; w1 = Rz2/16 + arb(45)/64; q2 = arb(27)/2048 + 3*Rz2/1024
    Wsup = 2/arb(3).sqrt()*(1 + eps*w1/pi + eps**2*q2/pi**2)
    mW = 2/arb(3).sqrt()*(1 - eps*w1/pi - eps**2*q2/pi**2)/((1 + eps**2*a0q)*(1 + eps**2*a4q)).sqrt()
    return Wsup, mW
rows = json.load(open(D + 'j0_g3_1.01.json'))
out = []
for r in rows:
    eps = arb(r['eps'])*(1 + arb('1e-12'))
    Kt = arb(r['Kt_e2'])*(1 + arb('1e-9')); ka = arb(r['kap_e4'])*(1 + arb('1e-9'))
    Wsup, mW = Wdata(8, eps)
    CR8 = Kt*G8 + ka*eps**2*Wsup
    marg = mW - CR8*eps**2 - arb('5e-15')
    out.append(dict(lam2a=r['lam2a'], lam2b=r['b']/(2*math.pi), CR8=float(CR8.upper()), mW8=float(mW.lower()),
                    WI=float(marg.lower()), CR10=r['CR10']))
bands = [13, 20, 30, 37.05, 44.4, 50, 57.47, 70, 80, 100, 210, 500, 1000.01]
print("band | max C_R(8) | max C_R(10) | min W_I(8) = m_W - C_R(8) eps^2 - 5e-15")
for lo, hi in zip(bands[:-1], bands[1:]):
    S = [o for o in out if lo - 1e-9 <= o['lam2a'] < hi]
    if not S: continue
    print(f"[{lo},{hi}) | {max(o['CR8'] for o in S):.1f} | {max(o['CR10'] for o in S):.1f} | {min(o['WI'] for o in S):.5f}")
bad = [o['lam2b'] for o in out if not o['WI'] > 0]
thr = max(bad) if bad else 13.0
print(f"Z_I(8) condition W_I > 0 holds for all cells with lam2 >= {thr:.3f}")
for L in (44.4, 50, 57.47):
    S = [o for o in out if o['lam2a'] >= L - 1e-9]
    print(f"  lam2 >= {L}: min W_I(8) = {min(o['WI'] for o in S):.5f}")
json.dump(out, open(D + 'sew_zcr8.json', 'w'))
