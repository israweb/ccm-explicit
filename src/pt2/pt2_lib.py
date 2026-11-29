# pt2_lib.py -- partner mode n=1 (odd psi_1, odd character): objects for the closed-form cover (formal_partner2.md).
#  GAUGE.  Wt^e_1(s) = Wt_1(s) g(s),  g(s) = Gamma((s+1)/2)/(sqrt(pi) Gamma(s/2)),  g(s+2)/g(s) = (s+1)/s.
#   The odd recurrence (P.1) times g(s) is EXACTLY the even recurrence (1.2) for Wt^e_1 with X = X_1.  Hence for every
#   approximant Y_o of Wt_1 and Y_e := Y_o g:  ratios, defects theta and the dichotomy quantities u_k coincide:
#     mu := s/(s-1) Y_e(s+2)/Y_e(s-2) = (s+1)/(s-2) Y_o(s+2)/Y_o(s-2),
#     theta_e = [rho_+ - (1-eta) rho_- + p(1-eta) - eta X]/((1-eta) rho_-) (even gauge) = theta_odd (pt1_Mstar.Theta7Odd).
#  Middle approximant: odd Y_7 = exp(sum nu^a L_a) (pt1_mid.pkl, L_a polynomials).  Outer: Y^(3)(X) / g  (even outer theory).
#  Junction: D = ln Y^(3) - ln g - ln Y_7 = [ln Y^(3) - ln ghat - ln Y_7] - G,   G := ln g - ln ghat,
#     ln ghat = 1/2 ln(s/2) + (s/2) ln(1+eta) - ((s+1)/2) ln(1+2 eta) + 1/2 - 1/2 ln pi + sum_{k=1}^{3} b_k (z1^{1-2k} - z2^{1-2k}),
#     z1 = (s+1)/2, z2 = s/2 + 1, b_k = B_2k/(2k(2k-1))   (Stirling for ln Gamma(z1) - ln Gamma(z2) + ln(s/2)),
#     |G(s)| <= eG(|s|) := 2 * 2^4 |B_8|/(8*7) * ((|s|-2)/2)^-7   for Re s >= -1/2, |s| > 2
#     (Olver, Asymptotics and Special Functions, ch. 8 (4.05): |R_N(z)| <= |B_2N| sec^{2N}(ph z/2)/(2N(2N-1)|z|^{2N-1}),
#      here Re z1, Re z2 >= 1/4 so sec^{2N} <= 2^N;  checked against acb lgamma in pt2_const.py part G).
import sys, math, pickle
sys.path.insert(0, '.')
from fractions import Fraction as F
from flint import arb, acb, ctx, arb_poly
from g2_common import padd, psc, pshift, peval
FM1 = pickle.load(open('./pt1_mid.pkl', 'rb')); K1 = len(FM1['N']) - 1
assert [F(x) for x in FM1['P']] == [F(1)]
def fa(x): x = F(x); return arb(x.numerator)/x.denominator

class MidMuOdd:
    """odd middle approximant in (p, eta) = (s/c, 1/s); same interface as r12_common.MidMu (n = 1, X0 = 3)"""
    def __init__(self):
        self.n = 1; self.T = []
        for a in range(1, K1 + 1):
            La = [F(x) for x in FM1['N'][a]]; D = {}
            for sg in (1, -1):
                d = padd(pshift(La, 2*sg), psc(La, -1)); assert len(d) - 1 <= a
                D[sg] = [arb(0)]*(a + 1)
                for b, x in enumerate(d): D[sg][a - b] += fa(x)
            self.T.append((D[1], D[-1]))
        self.kap = [fa(x) for x in FM1['kap']]
    def expo(self, p, eta):
        cp = [acb(0)] + [peval(t[0], eta) for t in self.T]; cm = [acb(0)] + [peval(t[1], eta) for t in self.T]
        return peval(cp, p), peval(cm, p)
    def rho(self, p, eta):
        lp, lm = self.expo(p, eta); return lp.exp(), lm.exp()
    def X7(self, p, eta):
        nu = p*eta; r = acb(3); nua = acb(1)
        for a in range(1, len(self.kap)): nua = nua*nu; r -= self.kap[a]*nua
        return r
    def theta(self, p, eta):
        rp, rm = self.rho(p, eta)
        return ((1 + eta)*rp + p*(1 - eta) - eta*self.X7(p, eta) - (1 - 2*eta)*rm)/((1 - 2*eta)*rm)
    def G(self, p, eta):
        rp, rm = self.rho(p, eta); return 1/((1 - 2*eta)*rm)
    def lnmu(self, p, eta):
        lp, lm = self.expo(p, eta)
        return ((1 + eta)/(1 - 2*eta)).log() + lp - lm
    def r(self, p, eta):                       # profile remainder  ln mu - [3 eta - p]
        return self.lnmu(p, eta) - 3*eta + p

BK = [None, F(1, 6), F(-1, 30), F(1, 42)]          # B_2, B_4, B_6
def dlnghat(eta):
    """d/ds ln ghat as a function of eta = 1/s (holomorphic for |eta| < 1/2)"""
    e = eta
    v = e/2 + (1 + e).log()/2 - e/(2*(1 + e)) - (1 + 2*e).log()/2 + e*(1 + e)/(1 + 2*e)
    i1 = 2*e/(1 + e); i2 = 2*e/(1 + 2*e)
    for k in (1, 2, 3):
        bk = fa(BK[k])/(2*k*(2*k - 1))
        v += bk*arb(1 - 2*k)/2*(i1**(2*k) - i2**(2*k))
    return v
def lnghat(s):
    e = 1/s; z1 = (s + 1)/2; z2 = s/2 + 1
    v = (s/2).log()/2 + s/2*(1 + e).log() - (s + 1)/2*(1 + 2*e).log() + arb(1)/2 - arb.pi().log()/2
    for k in (1, 2, 3):
        v += fa(BK[k])/(2*k*(2*k - 1))*(z1**(1 - 2*k) - z2**(1 - 2*k))
    return v
def lng(s): return ((s + 1)/2).lgamma() - (s/2).lgamma() - arb.pi().log()/2
def eG(r):
    """rigorous bound of |G(s)| = |ln g - ln ghat| for |s| >= r >= 40, Re s >= -1/2  (arb r)"""
    r = arb(r); return 2*16*arb(1)/30/56*((r - 2)/2)**-7

class JunctionOdd:
    """F_1(p, eta) = d/ds [ ln Y^(3)(s; X_7(nu)) - ln ghat(s) - ln Y_7^odd(s) ]  (Lemma J0 for the partner)"""
    def __init__(self):
        from g2_junction import Ap
        self.Ap = Ap; self.terms = []
        for a in range(1, K1 + 1):
            La = [F(x) for x in FM1['N'][a]]; assert len(La) - 1 <= a + 1
            Dc = [F(0)]*(a + 2)
            for b, x in enumerate(La):
                if b >= 1: Dc[a - b + 1] += b*x            # nu^a b x s^(b-1) = p^a eta^(a-b+1)
            self.terms.append([fa(x) for x in Dc])
        self.kap = [fa(x) for x in FM1['kap']]
    def X7(self, nu):
        r = acb(3); nua = acb(1)
        for a in range(1, len(self.kap)): nua = nua*nu; r -= self.kap[a]*nua
        return r
    def F(self, p, eta):
        nu = p*eta; X = self.X7(nu); w = p/2; Ap = self.Ap
        uu = w + (1 + w*w).sqrt()
        out = -uu.log()/2 + nu/2*Ap(1, uu, X) + nu**2/2*Ap(2, uu, X) + nu**3/2*Ap(3, uu, X)
        inn = peval([acb(0)] + [peval(Dc, eta) for Dc in self.terms], p)
        return out - dlnghat(eta) - inn

def dX_bound1(c_lo):
    # Theorem E^(1) (formal_partner.md 4.5): |chi_1/c - X_7^(1)| <= K/c^8
    if c_lo >= 300: return 5650/c_lo**8, True
    if c_lo >= 100: return 9083/c_lo**8, True
    if c_lo >= 70: return 1.91e4/c_lo**8, True
    if c_lo >= 60: return 2.30e4/c_lo**8, True
    return 2.30e4/c_lo**8, False
