# r12_outer.py -- stable rigorous per-step bound for the outer profile mu_out = s/(s-1) * Y3(s+2)/Y3(s-2)  (exact X).
#  ln mu_out = ln(s/(s-1)) + c[Phi(w+nu) - Phi(w-nu)] + [A1(w+nu) - A1(w-nu)] + nu[A2(w+nu) - A2(w-nu)] + nu^2[A3(..) - A3(..)]
#  (symmetric differences; Taylor with remainder over the segment W = w + [-nu, nu]):
#    c[Phi(w+nu) - Phi(w-nu)] = -2 arsinh(w) + R0,   |R0| <= (nu^2/3) sup_W |w/q^3|           (Phi''' = w/q^3)
#    A1(w+nu) - A1(w-nu)      = 2 nu A1'(w) + R1,    |R1| <= (nu^3/3) sup_W |A1'''|
#    |nu (A2(w+nu) - A2(w-nu))| <= 2 nu^2 sup_W |A2'|,   |nu^2 (A3(..) - A3(..))| <= 2 nu^3 sup_W |A3'|
#  with  A2' = Q2(u,X) / (24 w^2 (u^2+1)^5),  A3' = -P3(u,X) / (24 w^3 (u^2+1)^8)   ((u^2-1) = 2wu; sympy, g2_outer_sym.pkl).
import sys, pickle
sys.path.insert(0, '.')
from flint import acb, arb
from g2_common import peval
import sympy as sp
SY = pickle.load(open('./g2_outer_sym.pkl', 'rb'))
_u, _X = sp.symbols('u X')
def _coef(poly_expr):
    P = sp.Poly(sp.expand(poly_expr), _u)
    out = []
    for k in range(P.degree() + 1):
        ck = sp.Poly(P.coeff_monomial(_u**k), _X)
        out.append([arb(int(sp.Rational(c).p))/int(sp.Rational(c).q) for c in reversed(ck.all_coeffs())])
    return out
def _num(j, strip):
    e = sp.sympify(SY['Ap'][j]); n, d = sp.fraction(sp.cancel(sp.together(e)))
    lc = sp.Poly(d, _u).LC()
    return sp.expand(sp.cancel(n/_u**strip)), lc
_n2, _l2 = _num(2, 2); _n3, _l3 = _num(3, 3)
assert _l2 == 6 and _l3 == 3, (_l2, _l3)
_t = sp.Symbol('t')
Q2 = _coef(sp.expand(_n2.subs(_u, 1 + _u))); P3 = _coef(sp.expand(_n3.subs(_u, 1 + _u)))   # shifted: polynomials in t = u - 1
def _pe(cf, u, X): return peval([peval(c, X) for c in cf], u)

def sq1p(w):
    # tight enclosure of q = sqrt(1 + w^2) on a ball w (python-flint's acb.sqrt over-inflates wide balls):
    # q(w) in q(w_mid) + sup|w/q| * r_w,  |q|^2 = |1 + w^2| >= lower bound over the ball
    r = (arb(w.real.rad())**2 + arb(w.imag.rad())**2).sqrt()
    if r == 0: return (1 + w*w).sqrt()
    wm = acb(w.real.mid(), w.imag.mid()); qm = (1 + wm*wm).sqrt()
    ql = abs(1 + w*w).lower()
    if not ql > 0: return (1 + w*w).sqrt()
    rad = float((abs(w).upper()/ql.sqrt()*r + arb(qm.real.rad()) + arb(qm.imag.rad())).upper())
    return acb(arb(qm.real.mid(), rad), arb(qm.imag.mid(), rad))

def A2p(w, X):
    q = sq1p(w); u = w + q; v = 2*q*u; t = w + w*w/(q + 1)     # t = u - 1 (stable)
    return _pe(Q2, t, X)/(24*w*w*v**5)       # (u^2-1)^2 = 4 w^2 u^2, den 6 (u^2-1)^2 (u^2+1)^5, num u^2 Q2
def A3p(w, X):
    q = sq1p(w); u = w + q; v = 2*q*u; t = w + w*w/(q + 1)
    return _pe(P3, t, X)/(24*w*w*w*v**8)     # (u^2-1)^3 = 8 w^3 u^3, den 3 (..)^3 (u^2+1)^8, num u^3 P3
def A1p(w, X):
    q = sq1p(w)
    return 1/(4*q) + X/(4*w*q) - 1/(4*w) - w/(2*(1 + w*w))
def A1ppp(w, X):
    q = sq1p(w); W2 = w*w
    return (-16*W2**3 + 12*W2*W2*q*q + 3*W2*W2*q*(w + X) - W2*w*q**3 + W2*X*q**3 + 2*X*q**5 - 2*q**6)/(4*W2*w*q**6)

def A1pp(w, X):
    q = sq1p(w)
    return w*w/(2*(w*w + 1)**2) - w/(4*q**3) - X/(4*q**3) - 1/(2*(w*w + 1)**2) - X/(4*w*w*q) + 1/(4*w*w)

def _main(s, c, X):
    w = s/(2*c); nu = 1/c
    return -(1 - 1/s).log() - 2*(w + (1 + w*w).sqrt()).log() + 2*nu*A1p(w, X)

def lnmu_upper(s, c, X):
    """rigorous upper bound for Re ln mu_out over the box s (acb ball), c (arb ball), X (acb ball).
       main part: value at the centre + mean-value bound (sup of the partial derivatives over the box x radii);
       remainder terms: sup over the segment ball W = w + [-nu, nu]."""
    sc = acb(s.real.mid(), s.imag.mid()); cc = arb(c.mid()); Xc = acb(X.real.mid(), X.imag.mid())
    rs = (arb(s.real.rad())**2 + arb(s.imag.rad())**2).sqrt(); rc = arb(c.rad()); rX = arb(abs(X - Xc).upper())
    val = _main(sc, cc, Xc).real
    w = acb(s.real/(2*c), s.imag/(2*c)); nu = 1/c; q = sq1p(w)
    ds = -1/(s*(s - 1)) - nu/q + nu*nu*A1pp(w, X)                       # d/ds
    dc = 2*w/(c*q) - 2*nu*nu*A1p(w, X) - 2*nu*nu*w*A1pp(w, X)           # d/dc
    dX = nu/(2*w*q)                                                      # d/dX
    val = val + abs(ds)*rs + abs(dc)*rc + abs(dX)*rX
    if not val.is_finite(): return arb('inf')
    # segment ball W = w + [-nu, nu], subdivided along Re into pieces of radius <= |w|/100
    lo = float(w.real.lower()) - float(nu.upper()); hi = float(w.real.upper()) + float(nu.upper())
    ilo = float(w.imag.lower()); ihi = float(w.imag.upper())
    sc_ = max(float(abs(w).lower()), 1e-3)/100
    npieces = max(1, int((hi - lo)/(2*sc_)) + 1); mi = max(1, int((ihi - ilo)/(2*sc_)) + 1)
    rem = arb(0); h = (hi - lo)/npieces; hi_ = (ihi - ilo)/mi
    for k in range(npieces*mi):
        k1, k2 = divmod(k, mi)
        Wk = acb(arb(lo + (k1 + 0.5)*h, h/2*1.0000001), arb(ilo + (k2 + 0.5)*hi_, hi_/2*1.0000001))
        qs = sq1p(Wk)
        r = nu*nu/3*abs(Wk/qs**3) + nu**3/3*abs(A1ppp(Wk, X)) + 2*nu*nu*abs(A2p(Wk, X)) + 2*nu**3*abs(A3p(Wk, X))
        if not r.is_finite(): return arb('inf')
        r = arb(r.upper())
        if r > rem: rem = r
    return arb((val + rem).upper())

def lnmu_upper_box(s, c, X, depth=0):
    # split the s-box in Im (and Re) until each piece is narrow relative to |s|; rigorous max over the pieces
    ri = float(s.imag.rad()); rr = float(s.real.rad()); sa = float(abs(s).lower())
    if depth < 8 and (ri > max(0.5, sa/80) or rr > max(1.0, sa/40)):
        if ri >= rr/2:
            parts = [acb(s.real, arb(float(s.imag.mid()) + sg*ri/2, ri/2*1.0000001)) for sg in (-1, 1)]
        else:
            parts = [acb(arb(float(s.real.mid()) + sg*rr/2, rr/2*1.0000001), s.imag) for sg in (-1, 1)]
        return max(lnmu_upper_box(p, c, X, depth + 1) for p in parts)
    v = lnmu_upper(s, c, X)
    if not v.is_finite() or (depth < 8 and v > 50):
        if depth >= 8: return arb('inf')
        parts = [acb(s.real, arb(float(s.imag.mid()) + sg*ri/2, ri/2*1.0000001)) for sg in (-1, 1)] if ri > 1e-9 else \
                [acb(arb(float(s.real.mid()) + sg*rr/2, rr/2*1.0000001), s.imag) for sg in (-1, 1)]
        return max(lnmu_upper_box(p, c, X, depth + 1) for p in parts)
    return v

if __name__ == '__main__':
    from flint import ctx
    from r12_common import outer_lnmu_minus
    from g2_outer import OuterTheta
    import time
    ctx.prec = 64
    OT = OuterTheta()
    # check A2', A3' against the stored symbolic A_j'
    u_ = sp.Symbol('u'); X_ = sp.Symbol('X')
    import mpmath as mp
    for (wv, Xv) in ((0.3+0.1j, 8.9), (2.0-0.3j, 0.97)):
        uu = wv + mp.sqrt(1+wv*wv)
        for j, f in ((2, A2p), (3, A3p)):
            ref = complex(sp.sympify(SY['Ap'][j]).subs({u_: uu, X_: Xv}).evalf(20))
            print(f"A{j}' check w={wv}: ref {ref:.10g}  ours {f(acb(wv), acb(Xv))}")
    for (cv, sv, rc) in ((81.68, 45+10j, 0.01), (2700, 400+300j, 0.01), (2700, 60+1000j, 0.01), (300, 150+5j, 0.01), (2700, 250+3j, 0.01), (100, 40+0j, 0.01)):
        Xb = acb(arb(8.9, 0.005)); cb = arb(cv, cv*rc); sb = acb(arb(sv.real, 1.0), arb(sv.imag, 0.02))
        t = time.time(); v = lnmu_upper(sb, cb, Xb); dt = time.time() - t
        ss = acb(sv); w = ss/(2*cv); z = (1 + w*w).sqrt() - w
        ref = (2*z.log() + outer_lnmu_minus(OT, z, 2/ss, acb(8.9))).real
        print(cv, sv, 'upper', v, 'exact-point value', ref, f'{dt*1e3:.2f} ms')
