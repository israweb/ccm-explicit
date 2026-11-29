# j0_lam.py -- explicit remainder Lambda_n of steps 2-3 of Theorem D-II (formal_W_mid.md section 5) and the constant kappa of the
# Corollary for W, as rigorous (arb) DFT majorants of holomorphic functions of (pt, et) := (nu z, 1/z)   [nu = pt*et, s = 1/2 + i z].
#
#   e^G := (H(s) + H(1-s)) / (s(s-1)),  H(s) = Y0(1) Y4(s) - Y4(1) Y0(s),  Y_n = Y_7^(n) = P_n exp(sum_a nu^a N_a/P_n^a)   (exact N_a, P_n)
#   pred_0(z) := pi lambda^2 S(x) + S_1(x),  x = z/(2c) = pt/2,  pi lambda^2 = c/2 = 1/(2 nu)
#   f(pt, et) := e^G * exp( -(c/2) S_{<=8}(x) - S_1(x) ) / 8 - 1        (S_{<=8}: Taylor polynomial of S through x^8)
# Claim (proved in the paper, checked here exactly): f is holomorphic on |pt| < 2, |et| < sqrt 2 (the x^{2k+2} c-diagonal of ln Y_0 equals
# (c/2) S_{<=8}(x) exactly; all other monomials nu^a z^j have j <= a), and f(0, et) = 0.  Hence
#   G(z) - pred_0(z) = ln 8 + Log(1 + f) - (c/2) S_{>8}(x)                                               (*)
# Further holomorphic functions (all vanish at pt = 0):
#   l_n := ln Y_n(1-s) - ln Y_n(s) (n = 0, 4),   F4 := delta(1) - delta(s),  delta := ln(Y_4/P_4) - ln Y_0.
# Each is bounded by  |h| <= sum_{a>=1,b} (|c_ab| + T) x^a y^b + T,  x = |pt|/rho_p, y = |et|/rho_eta  (DFT on the torus (rho_p, rho_eta),
# crude bound B on (R_p, R_eta), aliasing T).  At a point of Z_II:  |pt| = nu |z|, |et| = 1/|z|, R0 <= |z| <= sqrt(100 c + 1).
import sys, pickle, time, math, json
sys.path.insert(0, '.')
from fractions import Fraction as Fr
from flint import acb, arb, ctx
import numpy as np
from g2_common import peval, to_arb
from g2_Mstar import crude_sup, dft2, STATS
ctx.prec = 160
pi = arb.pi()
FM = pickle.load(open('./mid_formal.pkl', 'rb'))
# ---------------- exact check of the structural claims ----------------
def exact_checks():
    import sympy as sp
    s, z, nu = sp.symbols('s z nu')
    out = []
    for n in (0, 4):
        Pn = sum(sp.Rational(x.numerator, x.denominator)*s**i for i, x in enumerate(FM[n]['P']))
        for a in range(1, len(FM[n]['N'])):
            Na = sum(sp.Rational(x.numerator, x.denominator)*s**i for i, x in enumerate(FM[n]['N'][a]))
            La = sp.cancel(Na/Pn**a)
            q, r = sp.div(sp.Poly(sp.numer(La), s), sp.Poly(sp.denom(La), s))
            # polynomial part in z: degree <= a+1, z^{a+1} coefficient vs (c/2) S_{<=8}
            Q = sp.Poly(sp.expand(q.as_expr().subs(s, sp.Rational(1, 2) + sp.I*z)), z)
            deg = Q.degree(); top = Q.coeff_monomial(z**(a+1)) if deg >= a+1 else 0
            k = a//2
            want = 0 if a % 2 == 0 else sp.binomial(2*k, k)/(4**k*(2*k+1)*(2*k+2))/4**(k+1)
            # proper rational part: degree(r) < degree(P^a)  -> O(1/z) at infinity
            ok = (deg <= a+1) and sp.simplify(top - want) == 0 and (r.degree() < sp.Poly(sp.denom(La), s).degree() if r != 0 else True)
            sym = sp.simplify(La.subs(s, 1 - s) - La) == 0          # L_a(1-s) = L_a(s) exactly
            out.append((n, a, deg, str(top), str(want), sym, ok and sym))
        assert sp.expand(Pn.subs(s, 1 - s) - Pn) == 0
    return out
# ---------------- arb evaluation ----------------
class Mode:
    def __init__(self, n):
        self.n = n
        self.P = to_arb([Fr(x) for x in FM[n]['P']])
        self.N = {a: to_arb([Fr(x) for x in FM[n]['N'][a]]) for a in range(1, len(FM[n]['N']))}
    def rest(self, s, nu):
        Ps = peval(self.P, s); r = acb(0); nua = acb(1)
        for a in sorted(self.N):
            nua = nua*nu; r += nua*peval(self.N[a], s)/Ps**a
        return r
    def Pv(self, s): return peval(self.P, s)
M0, M4 = Mode(0), Mode(4)
SK = [arb(math.comb(2*k, k))/(arb(4)**k*(2*k+1)*(2*k+2)) for k in range(0, 40)]    # S(x) = 2 sum SK[k] x^{2k+2}
def S_le8(x): return 2*sum(SK[k]*x**(2*k+2) for k in range(4))
def S1(x):
    r = (1 - x*x).sqrt()
    return -arb(9)/4*((1 + r)/2).log() - ((1 - x*x).log())/4
def parts(pt, et):
    z = 1/et; nu = pt*et; s = acb(arb(1)/2) + acb(0, 1)*z; s1 = 1 - s; one = acb(1)
    R0s, R0s1, R4s, R4s1 = M0.rest(s, nu), M0.rest(s1, nu), M4.rest(s, nu), M4.rest(s1, nu)
    R01, R41 = M0.rest(one, nu), M4.rest(one, nu)
    return z, nu, s, s1, R0s, R0s1, R4s, R4s1, R01, R41
def f_fun(pt, et):
    z, nu, s, s1, R0s, R0s1, R4s, R4s1, R01, R41 = parts(pt, et)
    Y01, Y41 = R01.exp(), 3*R41.exp()
    H = lambda Y0, Y4: Y01*Y4 - Y41*Y0
    Hs = H(R0s.exp(), M4.Pv(s)*R4s.exp()); Hs1 = H(R0s1.exp(), M4.Pv(s1)*R4s1.exp())
    eG = (Hs + Hs1)/(s*(s - 1))
    x = pt/2
    return eG*(-S_le8(x)/(2*nu) - S1(x)).exp()/8 - 1
def l4_fun(pt, et):
    z, nu, s, s1, R0s, R0s1, R4s, R4s1, R01, R41 = parts(pt, et); return R4s1 - R4s
def l0_fun(pt, et):
    z, nu, s, s1, R0s, R0s1, R4s, R4s1, R01, R41 = parts(pt, et); return R0s1 - R0s
def F4_fun(pt, et):
    z, nu, s, s1, R0s, R0s1, R4s, R4s1, R01, R41 = parts(pt, et); return (R41 - R01) - (R4s - R0s)
FUN = dict(f=f_fun, l4=l4_fun, l0=l0_fun, F4=F4_fun)
def majorant(name, rp, re, Rp, Re, N1, N2, cap=1e6):
    fun = FUN[name]; t0 = time.time(); STATS['cells'] = 0
    B = crude_sup(fun, arb(Rp), arb(Re), 32, 32, cap=cap)
    vals = [[fun(acb(rp)*acb(0, 2*pi*l/N1).exp(), acb(re)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
    C = dft2(vals, N1, N2)
    q1 = arb(rp)/arb(Rp); q2 = arb(re)/arb(Re)
    T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1 - q1)*(1 - q2))
    coef = [[float(abs(C[a][b]).upper())*(1 + 1e-12) for b in range(N2)] for a in range(N1)]
    col0 = max(coef[0]); hiB = max(coef[a][b] for a in range(N1) for b in range(N2 - 8, N2))
    print(f"{name}: B(|pt|={Rp},|et|={Re}) <= {B.upper().str(4)} ({STATS['cells']} cells), T <= {T.upper().str(3)}; "
          f"max|c_0b| = {col0:.2e} (exact 0; aliasing <= T), max|c_ab| for b >= N2-8: {hiB:.2e}  [{time.time()-t0:.0f}s]", flush=True)
    return dict(coef=coef, T=float(T.upper())*(1 + 1e-12), rp=rp, re=re, B=float(B.upper()), Rp=Rp, Re=Re)
def evalmaj(M, c, R0, ncell=400):
    """rigorous upper bound (float, positive-term sums with relative safety 1e-9) of sup |h| over R0 <= |z| <= sqrt(100c+1).
    Coefficient-wise |a_ab| rho_p^a rho_eta^b <= min(|c_ab| + T, B q1^a q2^b) (DFT aliasing / Cauchy on the outer torus),
    plus the beyond-grid tail <= T (x, y <= 1)."""
    C = np.array(M['coef']); N1, N2 = C.shape; T = M['T']; rp, re = M['rp'], M['re']
    q1, q2 = rp/M['Rp'], re/M['Re']
    A = np.arange(N1); Bb = np.arange(N2)
    Cc = np.minimum(C + T, M['B']*np.outer(q1**A, q2**Bb)*(1 + 1e-12)); Cc[0, :] = 0.0     # a = 0 column is exactly zero
    nu = 1.0/c; rmax = math.sqrt(100*c + 1)
    rs = np.geomspace(R0, rmax, ncell + 1); best = 0.0
    for r1, r2 in zip(rs[:-1], rs[1:]):
        x = nu*r2/rp; y = 1.0/(r1*re)*(1 - 1e-15)
        assert x <= 1 and y <= 1 + 1e-12, (x, y)
        v = (x**A) @ Cc @ (min(y, 1.0)**Bb) + T
        best = max(best, v)
    return best*(1 + 1e-9)
def Sgt8(c, R0):    # sup over the zone of (c/2)|S_{>8}(x)| <= c sum_{k>=4} SK[k] |x|^{2k+2},  |x| <= sqrt(100c+1)/(2c)
    xm = math.sqrt(100*c + 1)/(2*c); t = 0.0
    for k in range(4, 39): t += float(SK[k].upper())*xm**(2*k + 2)
    t += xm**80/(1 - xm**2)                    # SK[k] < 1 for the remaining tail
    return c*t*(1 + 1e-9)
if __name__ == '__main__':
    print("exact structure checks (n, a, deg_z of polynomial part, [z^{a+1}], (c/2)S_{<=8} coefficient, L_a(1-s)=L_a(s), ok):")
    allok = True
    for row in exact_checks():
        print("  ", row); allok &= row[-1]
    print("ALL STRUCTURE CHECKS OK" if allok else "STRUCTURE CHECK FAILED", flush=True)
    rp, re, Rp, Re = 0.9, 1/6, 1.1, 0.22
    N1, N2 = int(sys.argv[1]) if len(sys.argv) > 1 else 128, int(sys.argv[2]) if len(sys.argv) > 2 else 64
    if len(sys.argv) > 3 and sys.argv[3] == 'eval':
        MAJ = pickle.load(open('./j0_lam_maj.pkl', 'rb'))
        for m in MAJ.values(): m.setdefault('Rp', Rp); m.setdefault('Re', Re)
    else:
        MAJ = {}
        for name in ('f', 'F4'):
            MAJ[name] = majorant(name, rp, re, Rp, Re, N1, N2, cap=1e5)
        pickle.dump(MAJ, open('./j0_lam_maj.pkl', 'wb'))
    # leading coefficients of f (rescaled to ordinary Taylor coefficients) for the record
    Cf = MAJ['f']['coef']
    lead = sorted([((a, b), Cf[a][b]/(rp**a*re**b)) for a in range(12) for b in range(8) if Cf[a][b] > 1e-12], key=lambda t: (t[0][0] + t[0][1], t[0]))[:16]
    print("f: leading |a_ab| (a<12, b<8, > 1e-12 rescaled):", ", ".join(f"{k}:{v:.5g}" for k, v in lead))
    for name in ('F4',):
        Cc = MAJ[name]['coef']
        lead = sorted([((a, b), Cc[a][b]/(rp**a*re**b)) for a in range(10) for b in range(8) if Cc[a][b] > 1e-12], key=lambda t: (t[0][0] + t[0][1], t[0]))[:10]
        print(f"{name}: leading |a_ab|:", ", ".join(f"{k}:{v:.5g}" for k, v in lead))
    res = []
    for c in [150, 200, 279, 400, 628.3, 1000, 3000, 6283.2, 1e4, 1e5, 1e6, 1e8, 1e10, 1e12, 1e15]:
        for R0 in (8, 6):
            if R0 == 6 and c < 628: continue
            row = dict(c=c, lam2=c/(2*math.pi), R0=R0)
            for name in MAJ: row[name] = evalmaj(MAJ[name], c, R0)
            row['S8'] = Sgt8(c, R0)
            row['epsL'] = -math.log(1 - row['f']) + row['S8']          # sup |G - pred_0 - ln 8|
            row['cnu_f'] = row['f']*c
            res.append(row)
            print(f"c={c:<9.4g} lam2={c/(2*math.pi):<10.4g} R0={R0}: sup|f|<={row['f']:.4e} (c*|f|={row['cnu_f']:.3f})  (c/2)|S_>8|<={row['S8']:.2e}  "
                  f"=> eps_Lambda<={row['epsL']:.4e};  sup|F4|<={row['F4']:.3e}", flush=True)
    json.dump(res, open('./j0_lam.json', 'w'))
