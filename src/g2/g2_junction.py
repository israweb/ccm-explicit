# g2_junction.py -- junction of the middle (Y_7) and outer (Y^(3)) approximants, rigorous majorant.
#  F_n(p, eta) := d/ds [ ln Y^(3)_n(s) - ln Y_7^(n)(s) ],  s = 1/eta, p = s/c (nu = p eta, w = p/2), with X := X_7^(n)(nu) inside Y^(3).
#  ln Y^(3) = c Phi(w) + A_1(w;X) + nu A_2 + nu^2 A_3  =>  d/ds = -1/2 ln u + nu/2 A_1'(u) + nu^2/2 A_2'(u) + nu^3/2 A_3'(u),  u = w + sqrt(1+w^2)
#  d/ds ln Y_7 = eta revP'/Pt + sum_a [ p^a DPi_a(eta) + p^a eta^(a+2) revR'_a / Pt^(a+1) ]
#  F_n is holomorphic on |p| <= 1, |eta| <= 1/5; DFT on the torus (1/2, 1/10) gives a rigorous majorant
#      |F_n(p,eta)| <= sum_ab |c_ab| (|p|/rho_p)^a (|eta|/rho_eta)^b + 2T      (|p| <= rho_p, |eta| <= rho_eta).
import sys, pickle, time, math
sys.path.insert(0, '.')
from g2_common import *
from g2_Mstar import crude_sup, STATS, dft2
from flint import acb, arb, ctx, acb_poly
import sympy as sp
ctx.prec = 200
pi = arb.pi()
SY = pickle.load(open('./g2_outer_sym.pkl', 'rb'))
u_, X_ = sp.symbols('u X')
APOLY = {}
for j in (1, 2, 3):
    num, den = sp.fraction(sp.cancel(sp.sympify(SY['Ap'][j])))
    pn = sp.Poly(sp.expand(num), u_); pd = sp.Poly(sp.expand(den), u_)
    ncoef = [[F(int(c.p), int(c.q)) for c in reversed(sp.Poly(pn.coeff_monomial(u_**k), X_).all_coeffs())] if pn.coeff_monomial(u_**k) != 0 else [F(0)] for k in range(pn.degree()+1)]
    dcoef = [F(int(c.p), int(c.q)) for c in [sp.Rational(pd.coeff_monomial(u_**k)) for k in range(pd.degree()+1)]]
    APOLY[j] = ([to_arb(cs) for cs in ncoef], to_arb(dcoef))
def Ap(j, uu, X):
    num, den = APOLY[j]
    return peval([peval(cs, X) for cs in num], uu)/peval(den, uu)
def pderiv(a): return trim([a[i]*i for i in range(1, len(a))]) if len(a) > 1 else [F(0)]
class Junction:
    def __init__(self, n):
        d = build(n); self.n = n
        P = [F(x) for x in FM[n]['P']]; dP = len(P)-1; self.dP = dP
        self.Pt = to_arb(rev(P, dP)); self.revPd = to_arb(rev(pderiv(P), max(dP-1, 0))) if dP > 0 else [arb(0)]
        self.terms = []
        for a in range(1, K+1):
            Na = [F(x) for x in FM[n]['N'][a]]; Pa = ppow(P, a)
            Qp, R = pdivmod(Na, Pa)
            dQ = pderiv(Qp)                     # nu^a Q'(s): sum_b b q_b nu^a s^(b-1) = sum p^a eta^(a-b+1)
            assert len(Qp)-1 <= a+1
            Dc = [F(0)]*(a+2)
            for b, x in enumerate(Qp):
                if b >= 1: Dc[a-b+1] += b*x
            if dP > 0 and any(R):
                num = padd(pmul(pderiv(R), P), psc(pmul(R, pderiv(P)), -a))   # (R/P^a)' = num / P^(a+1), deg num <= 2a
                assert len(num)-1 <= 2*a
                rv = to_arb(rev(num, 2*a))
            else: rv = [arb(0)]
            self.terms.append((a, to_arb(Dc), rv))
        self.kap = to_arb([F(x) for x in FM[n]['kap']])
    def X7(self, nu):
        r = acb(2*self.n+1); nua = acb(1)
        for a in range(1, len(self.kap)):
            nua = nua*nu; r -= self.kap[a]*nua
        return r
    def F(self, p, eta):
        nu = p*eta; X = self.X7(nu); w = p/2
        uu = w + (1 + w*w).sqrt()
        out = -uu.log()/2 + nu/2*Ap(1, uu, X) + nu**2/2*Ap(2, uu, X) + nu**3/2*Ap(3, uu, X)
        Pt = peval(self.Pt, eta)
        inn = eta*peval(self.revPd, eta)/Pt if self.dP > 0 else acb(0)
        cp = [acb(0)]
        for (a, Dc, rv) in self.terms:
            v = peval(Dc, eta)
            if self.dP > 0: v += eta**(a+2)*peval(rv, eta)/Pt**(a+1)
            cp.append(v)
        inn += peval(cp, p)
        return out - inn
if __name__ == '__main__':
    import mpmath as mp
    # sanity check against direct numerical differentiation of ln Y^(3) - ln Y_7 at a point
    J4 = Junction(4)
    c = 400.0; s = mp.mpc(60, 25); nu = 1/c
    exec(open('./mid_num.py').read().split("FM = pickle.load")[1].split("def XK")[0].replace("open('./mid_formal.pkl', 'rb'))", "", 1)) if False else None
    print("check skipped in __main__ (see g2_num.py for numerical cross-check)")
    Rp, Re = arb(1), arb(1)/5
    rp, re = arb(1)/2, arb(1)/10
    N1, N2 = 64, 64
    for n in (4, 0):
        Jn = Junction(n); t0 = time.time()
        B = crude_sup(Jn.F, Rp, Re, 32, 64, cap=1e4)
        print(f"n={n}: crude sup |F| on torus (1, 1/5): B <= {B.upper().str(4)}   [{time.time()-t0:.0f}s]", flush=True)
        vals = [[Jn.F(acb(rp)*acb(0, 2*pi*l/N1).exp(), acb(re)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
        C = dft2(vals, N1, N2)
        q1 = rp/Rp; q2 = re/Re
        T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
        print(f"   tail T <= {T.upper().str(3)}")
        coef = {(a, b): abs(C[a][b]).upper() for a in range(N1) for b in range(N2)}
        thr = arb(10)**-25
        supp = sorted([(a, b) for (a, b), v in coef.items() if v > thr])
        zero = [(a, b) for a in range(10) for b in range(6) if coef[(a, b)] <= thr]
        print(f"   support (|c_ab| > 1e-25, a<10, b<6): {[x for x in supp if x[0] < 10 and x[1] < 6]}")
        print(f"   leading rescaled coefficients |c_ab| rho_p^-a rho_eta^-b:")
        for (a, b) in [x for x in supp if x[0] < 10 and x[1] < 6][:14]:
            print(f"      (a={a}, b={b}): {(coef[(a, b)]/(rp**a*re**b)).str(5)}")
        pickle.dump({'coef': {k: float(v.mid()) for k, v in coef.items()}, 'T': float(T.upper().mid()), 'rp': 0.5, 're': 0.1}, open(f'./g2_junction_{n}.pkl', 'wb'))
        # majorant at junction points for given c:  p_J = |s_N|/c, eta_J = 1/|s_N|, |s_N| in [2 sqrt(8 c ln c), 2 sqrt(8 c ln c) + 10 sqrt c + 3]
        for lam2 in (13, 20, 30, 100, 1000, 10**4):
            cc = 2*math.pi*lam2; sN0 = 2*math.sqrt(8*cc*math.log(cc)); sN1 = math.hypot(sN0 + 2, 10*math.sqrt(cc))
            pJ = sN1/cc; eJ = 1/sN0
            if pJ > 0.5: print(f"   lam2={lam2}: p_J = {pJ:.3f} > 1/2 -> junction outside the certified polydisc"); continue
            maj = sum(v*(pJ/0.5)**a*(eJ/0.1)**b for (a, b), v in ((k, float(x.mid())) for k, x in coef.items())) + 2*float(T.upper().mid())
            print(f"   lam2={lam2}: |s_N| in [{sN0:.0f},{sN1:.0f}], p_J={pJ:.3f}, eta_J={eJ:.2e}: sup|F| <= {maj:.3e};  x 2 (=|Delta_s D|) = {2*maj:.2e};  x 10 sqrt(c) (variation of D across junction points) = {10*math.sqrt(cc)*maj:.2e}  (nu = {1/cc:.2e})")
