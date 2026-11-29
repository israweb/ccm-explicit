# g3_final.py -- assembly of Theorem G3.4 (formal_G3.md section 4): explicit constant C_fin(R0) in
#   | ln W(z) - pred(z) + 45 eps/(64 pi) | <= C_fin eps^2 + 1.01 |h(0)|/(r m_W),   eps <= 1e-3, z in Z_I(R0), |z -+ i/2| >= r.
import sys; sys.path.insert(0, '.')
from flint import arb
from g3_const import constants, Gamma_g, pi
import g3_dft
eps0 = arb('1e-3'); lam = (1/eps0).sqrt()
Krho, T, kappa, G = constants(eps0, 4*pi, lam, verbose=False)
SUPG2 = {2: arb('2.20321'), 5: arb('8.50907'), 10: arb('98.4797')}      # g3_dft.log (upper bounds)
a0 = arb(3)/(512*pi**2); a4 = arb(213)/(512*pi**2)
for R0 in (2, 5, 10):
    Gg = Gamma_g(R0)[0]
    Rz2 = arb(R0)**2 + 1; w1 = Rz2/16 + arb(45)/64; q2 = arb(27)/2048 + 3*Rz2/1024
    Wsup = 2/arb(3).sqrt()*(1 + eps0*w1/pi + eps0**2*q2/pi**2)
    mW = 2/arb(3).sqrt()*(1 - eps0*w1/pi - eps0**2*q2/pi**2)/((1 + eps0**2*a0)*(1 + eps0**2*a4)).sqrt()
    CR = (Krho + T)/eps0**2*Gg + kappa/eps0**2*Wsup
    delta = CR*eps0**2 + arb('1e-300')          # + |h(0)|/r, |h(0)| <= 4 tau_2 |psi0(0) psi4(0)| < 1e-1000 at lam^2 >= 1000
    fac = 1/(1 - delta/mW)
    Cfin = CR/mW*fac + SUPG2[R0]/(4*pi**2)
    print(f"R0={R0:>2}: Gamma_g<={Gg.upper().str(6)}  C_R<={CR.upper().str(6)}  m_W>={mW.lower().str(7)}  sup|Wm|<={Wsup.upper().str(7)}"
          f"  nu^2-part: sup|G2|/(4pi^2)<={(SUPG2[R0]/(4*pi**2)).upper().str(4)}  =>  C_fin <= {Cfin.upper().str(6)}")
    # first-order corollary: |W - 2/sqrt3 - P_dip| <= C1 eps
    C1 = 2/arb(3).sqrt()*w1/pi + (CR + Wsup*(eps0*q2/pi**2*1 + eps0*(a0 + a4)))*eps0
    print(f"        corollary: |W - 2/sqrt3 - P_dip| <= {C1.upper().str(5)} eps   (leading part (2/sqrt3) sup|w1|/pi = {(2/arb(3).sqrt()*w1/pi).upper().str(5)})")
