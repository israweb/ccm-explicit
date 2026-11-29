# pt1_Mstar.py -- RIGOROUS (arb) defect constant M*_1 and step-4 constant G_1 for the ODD middle-zone approximant (n=1).
# Odd recurrence / (c s Y(s)):  (1+eta) rho_+ + p(1-eta) - eta X_7(p eta) - (1-2 eta) rho_- = 0,  p = nu s, eta = 1/s,
#   rho_pm = Y7(s+-2)/Y7(s) = exp( sum_a p^a Dpm_a(eta) ),  L_a polynomial (P_1 = 1)  => theta entire in p, holomorphic |eta|<1/2.
#   theta := E/((1-2eta) rho_-),   G := sup |1/((1-2 eta) rho_-)|.   Same method as g2_Mstar.py (max principle + 2-D DFT).
import sys, time, pickle
from fractions import Fraction as F
sys.path.insert(0, '.')
from g2_Mstar import crude_sup, fourier_bound, STATS
from g2_common import padd, psc, pshift, peval
from flint import acb, arb, ctx
ctx.prec = 160; pi = arb.pi()
FM = pickle.load(open('./pt1_mid.pkl', 'rb')); K = len(FM['N'])-1
class Theta7Odd:
    def __init__(self):
        self.T = []
        for a in range(1, K+1):
            La = [F(x) for x in FM['N'][a]]; D = {}
            for sg in (1, -1):
                d = padd(pshift(La, 2*sg), psc(La, -1)); assert len(d)-1 <= a
                D[sg] = [arb(0)]*(a+1)
                for b, x in enumerate(d): D[sg][a-b] += arb(x.numerator)/x.denominator
            self.T.append((D[1], D[-1]))
        self.kap = [arb(F(x).numerator)/F(x).denominator for x in FM['kap']]
    def rho(self, p, eta):
        cp = [acb(0)] + [peval(t[0], eta) for t in self.T]; cm = [acb(0)] + [peval(t[1], eta) for t in self.T]
        return peval(cp, p).exp(), peval(cm, p).exp()
    def X7(self, p, eta):
        nu = p*eta; r = acb(3); nua = acb(1)
        for a in range(1, len(self.kap)): nua = nua*nu; r -= self.kap[a]*nua
        return r
    def theta(self, p, eta):
        rp, rm = self.rho(p, eta)
        return ((1+eta)*rp + p*(1-eta) - eta*self.X7(p, eta) - (1-2*eta)*rm)/((1-2*eta)*rm)
    def G(self, p, eta):
        rp, rm = self.rho(p, eta); return 1/((1-2*eta)*rm)
if __name__ == '__main__':
    Rp, Re = arb(3)/4, arb(1)/5
    Nc = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    N1 = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    N2 = int(sys.argv[3]) if len(sys.argv) > 3 else 96
    T7 = Theta7Odd()
    # sanity: theta = O(p^8) numerically
    for pp in (1e-2, 2e-2):
        v = T7.theta(acb(pp, pp/3), acb(0.1, 0.05)); print(f"check O(p^8): |theta(p={pp})| = {abs(v).str(5)}")
    t0 = time.time(); B = crude_sup(T7.theta, Rp, Re, Nc, 2*Nc)
    print(f"n=1(odd): crude sup |theta_7| on torus |p|=3/4,|eta|=1/5: B <= {B.upper().str(5)}  [cells {STATS['cells']}, {time.time()-t0:.0f}s]", flush=True)
    for rp in (arb(1)/2, arb(1)/4):
        re = arb(1)/6
        S, T, low, gm, lead, lip = fourier_bound(T7.theta, rp, re, Rp, Re, B, N1, N2, 8)
        Mst = (S + 2*T)/rp**8
        print(f"   rho_p={float(rp.mid())}, rho_eta=1/6: sum|c_jk|(j>=8)={S.upper().str(6)}, T<={T.upper().str(3)}, aliasing max_(j<8)|c|={low.str(3)}  => M*_1 <= {Mst.upper().str(6)}  [grid max |theta|/rho_p^8 = {(gm/rp**8).str(5)}]", flush=True)
    for cap in (1.6, 1.45):
        STATS['cells'] = 0
        try:
            G = crude_sup(T7.G, arb(1)/2, arb(1)/6, 64, 64, cap=cap)
            print(f"n=1: sup_(|p|<=1/2,|eta|<=1/6) |1/((1-2eta)rho_-)| <= {G.upper().str(5)} (cap {cap}, cells {STATS['cells']})", flush=True)
        except ValueError as e: print(f"cap={cap}: {e}")
    gm = max(abs(T7.G(acb(0.5)*acb(0, 2*pi*i/128).exp(), acb(arb(1)/6)*acb(0, 2*pi*j/128).exp())).upper() for i in range(128) for j in range(128))
    print(f"   grid max (128x128) = {gm.str(5)}", flush=True)
