# g2_outer.py -- the defect theta of the outer WKB approximant Y^(3) (Theorem D.7) as a holomorphic function of (zeta, eps, X):
#   zeta = 1/u = sqrt(1+w^2) - w  (w = s/(2c)),  eps = nu/w = 2/s,  X = chi/c (exact).
#   theta = [zeta^2 e^{R+ - R-} + (1-zeta^2)(1 - eps/2) e^{-R-} - eps X zeta/2 e^{-R-} - (1 - eps/2)] / (1 - eps/2)
#   R_s (s = +-1) = -e_s l_s/eps + (q_s - q)/(eps w) + dA1_s + eps[B2(zeta_s)/e_s - B2(zeta)] + eps w lam2 dLt2_s
#                   + eps^2 [B3(zeta_s)/e_s^2 - B3(zeta)] + eps^2 w^2 lam3 dLt3_s,     e_s = 1 + s eps.
import pickle, sys
from flint import acb, arb, ctx, acb_poly
sys.path.insert(0, '.')
from g2_common import peval
SY = pickle.load(open('./g2_outer_sym.pkl', 'rb'))
def Q(x): return arb(x.p)/x.q
class OuterTheta:
    def __init__(self):
        self.B = {}
        for j in (2, 3):
            d = SY[j]
            self.B[j] = ([[Q(c) for c in cs] for cs in d['num']], [Q(c) for c in d['den']], [Q(c) for c in d['lam']])
    def Bval(self, j, z, X):
        num, den, _ = self.B[j]
        ncoef = [peval(cs, X) for cs in num]
        return peval(ncoef, z)/peval(den, z)
    def lam(self, j, X): return peval(self.B[j][2], X)
    @staticmethod
    def T(j, z): return -sum((2*z**(2*i+1)/(2*i+1) for i in range(j-1)), acb(0))
    def R(self, z, eps, X, sg):
        e = 1 + sg*eps
        omz2 = 1 - z*z
        sq = ((omz2*e)**2 + 4*z*z).sqrt()
        den = omz2*e + sq
        zs = 2*z/den
        l = (den/2).log()                                    # ln(u_s/u)
        w = omz2/(2*z)
        dq = (den - 2)*(den - 2*z*z)/(2*eps*den*omz2)        # (q_s - q)/(eps w)
        lA = e.log() + ((1+z)/(1+zs)).log()                  # ln((u_s-1)/(u-1))
        lB = ((1+zs)/(1+z)).log() + l                        # ln((u_s+1)/(u+1))
        lC = ((1+zs*zs)/(1+z*z)).log() + 2*l                 # ln((u_s^2+1)/(u^2+1))
        dA1 = l + (X-1)/4*lA - (X+1)/4*lB - lC/2
        dL = lA - lB
        r = -e*l/eps + dq + dA1
        r += eps*(self.Bval(2, zs, X)/e - self.Bval(2, z, X)) + eps*w*self.lam(2, X)*(dL - (self.T(2, zs) - self.T(2, z)))
        r += eps**2*(self.Bval(3, zs, X)/e**2 - self.Bval(3, z, X)) + (eps*w)**2*self.lam(3, X)*(dL - (self.T(3, zs) - self.T(3, z)))
        return r
    def theta(self, z, eps, X):
        Rp = self.R(z, eps, X, 1); Rm = self.R(z, eps, X, -1)
        h = 1 - eps/2
        em = (-Rm).exp()
        return (z*z*(Rp - Rm).exp() + (1 - z*z)*h*em - eps*X*z/2*em - h)/h
    def g(self, z, eps, X):         # 2c/((s-1) rho_-) * (1/(2w))...:  w-normalised  |Y(s)/Y(s-2)| * (2c/(s-1)) * w  = zeta e^{-R-}/(1-eps/2)... (used for Lambda)
        Rm = self.R(z, eps, X, -1)
        return z*(-Rm).exp()/(1 - eps/2)
if __name__ == '__main__':
    import mpmath as mp
    mp.mp.dps = 40; ctx.prec = 200
    import sympy as sp
    u_ = sp.Symbol('u'); X_ = sp.Symbol('X')
    A2 = sp.lambdify((u_, X_), sp.sympify(SY[2]['Aj']), 'mpmath'); A3 = sp.lambdify((u_, X_), sp.sympify(SY[3]['Aj']), 'mpmath')
    def lnY(s, c, X):
        w = s/(2*c); q = mp.sqrt(1+w*w); u = w + q
        Phi = -w*mp.log(u) + q - 1
        A1 = mp.log(u)/4 + (X-1)/4*mp.log(w) - X/4*mp.log(1+q) - mp.log(1+w*w)/4
        return c*Phi + A1 + A2(u, X)/c + A3(u, X)/c**2
    OT = OuterTheta()
    print("check theta(zeta,eps,X) against direct evaluation of Res/(c(s-1)Y(s-2)) for Y^(3):")
    for (c, X, s) in ((50, 8.9, mp.mpc(3, 40)), (80, 0.99, mp.mpc(-0.5, 70)), (200, 8.95, mp.mpc(150, 20)), (100, 9, mp.mpc(1000, 50)), (100, 8.9, mp.mpc(12, 3))):
        Y = lambda t: mp.exp(lnY(t, c, X))
        th = (c*s*Y(s+2) + (s*(s-1) - c*X)*Y(s) - c*(s-1)*Y(s-2))/(c*(s-1)*Y(s-2))
        w = s/(2*c); zeta = mp.sqrt(1+w*w) - w; eps = 2/s
        tz = OT.theta(acb(zeta.real, zeta.imag), acb(eps.real, eps.imag), acb(X))
        print(f"  c={c} X={X} s={s}: direct {mp.nstr(th, 10)}   (zeta,eps)-form {complex(float(tz.real.mid()), float(tz.imag.mid()))}   |theta| s^4/16 = {mp.nstr(abs(th)*abs(s)**4/16, 5)}")
    print("order of vanishing in eps at fixed zeta (|theta|/|eps|^4):")
    for z in (0.3+0.1j, 0.8-0.3j, 0.05):
        print("  zeta=", z, [float((abs(OT.theta(acb(z), acb(t)*acb(0, 0.7).exp(), acb(9)))/t**4).mid()) for t in (1e-2, 1e-3, 1e-4)])
