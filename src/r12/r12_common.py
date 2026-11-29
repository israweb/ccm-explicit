# r12_common.py -- shared evaluators for R1/R2 (explicit constants of Theorem D-II).
#  Middle zone (variables p = s/c, eta = 1/s):  ln mu_mid(p,eta) = ln[ s/(s-1) * Y7(s+2)/Y7(s-2) ]
#      = -ln(1-eta) + ln(Pt_+/Pt_-) + sum_a p^a [E+_a(eta) - E-_a(eta)]      (exact, see g2_common.Theta7.rho)
#  Outer zone (variables zeta, eps = 2/s, X):  mu_out = s/(s-1) * Y3(s+2)/Y3(s-2) = zeta^2 exp(R_+ - R_-)/(1 - eps/2)
#      (R_+- from g2_outer.OuterTheta.R;  the zeta^2 e^{R+-R-}/h term of theta is exactly this ratio).
import sys
sys.path.insert(0, '.')
from g2_common import Theta7, peval
from flint import acb, arb, ctx

class MidMu(Theta7):
    def expo(self, p, eta):
        Pt = peval(self.Pt, eta); Ptp = peval(self.Ptp, eta); Ptm = peval(self.Ptm, eta)
        cp = [acb(0)]; cm = [acb(0)]
        for t in self.T:
            a = t['a']
            ep = peval(t['Dp'], eta); em = peval(t['Dm'], eta)
            if self.dP > 0:
                ea1 = eta**(a+1); Rt = peval(t['Rt'], eta)/Pt**a
                ep += ea1*(peval(t['Rtp'], eta)/Ptp**a - Rt)
                em += ea1*(peval(t['Rtm'], eta)/Ptm**a - Rt)
            cp.append(ep); cm.append(em)
        return Ptp, Ptm, peval(cp, p), peval(cm, p)
    def lnmu(self, p, eta):
        Ptp, Ptm, lp, lm = self.expo(p, eta)
        return -(1 - eta).log() + (Ptp/Ptm).log() + lp - lm
    def r(self, p, eta):            # remainder  ln mu - [X0 eta - p],  X0 = 2n+1
        return self.lnmu(p, eta) - (2*self.n + 1)*eta + p

def outer_lnmu_minus(OT, z, eps, X):
    # ln mu_out - 2 ln zeta = R_+ - R_- - ln(1 - eps/2)   (holomorphic, = O(eps))
    return OT.R(z, eps, X, 1) - OT.R(z, eps, X, -1) - (1 - eps/2).log()
