"""hlam_sign.py -- certificate for h_lambda(lambda) > 0 for all lambda^2 >= 23.88 (c >= 150).
By Lemma 4.2 (Watson), Prop. C.12 (form (a) at s = 1) and I_n = 2 Wt_n(1):
   rho(c) := I_4 psi_0(lambda) / (I_0 psi_4(lambda)) = exp(Gamma_4 - Gamma_0 + delta_4 - delta_0) * Y_7^(4)(1) / Y_7^(0)(1),
with Gamma_n = ln Y^(3)(40; X_n) - ln Y_7^(n)(40) and |delta_n| <= E_n^(1).  h_lambda(lambda) > 0  iff  rho < 1.
We certify  ln rho0(c) := Gamma_4 - Gamma_0 + ln Y_7^(4)(1) - ln Y_7^(0)(1)  <=  -0.03 - margin  for all c >= 150,
using nu-cells [nu_a, nu_b] covering (0, 1/150]; ln rho0 = 2 ln nu + G(nu) with G a ball expression (the log-singularity
ln(u-1), u = w + sqrt(1+w^2), w = 20 nu, is extracted exactly; its coefficient is 2 + nu^2 Q(nu)).
X_n is enclosed as X_7^(n)(nu) +- K_E nu^8 (Theorem 2.8: K_E = 9.08e6 for n = 4, c >= 150; 667 for n = 0, c >= 40).
usage: python3 hlam_sign.py <dir with mid_formal.pkl, g2_outer_sym.pkl>"""
import sys, pickle
import sympy as sp
from flint import arb, ctx
ctx.prec = 256
D = sys.argv[1] if len(sys.argv) > 1 else '.'
FM = pickle.load(open(D + '/mid_formal.pkl', 'rb'))
SY = pickle.load(open(D + '/g2_outer_sym.pkl', 'rb'))
u_, X_ = sp.symbols('u X')
def fa(fr): return arb(fr.numerator)/fr.denominator
def poly(coefs, x):                       # increasing order
    r = arb(0)
    for co in reversed(coefs): r = r*x + fa(co)
    return r
def lnY7(n, s, nu):
    P = FM[n]['P']; Ps = poly(P, s); tot = Ps.log(); nua = arb(1)
    for a in range(1, len(FM[n]['N'])):
        nua = nua*nu; tot += nua*poly(FM[n]['N'][a], s)/Ps**a
    return tot
# rational parts of A_2, A_3 with the (u-1) factors removed:  nu A_2^rat = (nu/t) R2,  nu^2 A_3^rat = (nu/t)^2 R3,  t = u - 1
A2 = sp.sympify(SY[2]['Aj']); A3 = sp.sympify(SY[3]['Aj'])
lg_m, lg_p = sp.log(u_ - 1), sp.log(u_ + 1)
c2 = sp.simplify(A2.coeff(lg_m)); c3 = sp.simplify(A3.coeff(lg_m))
assert sp.simplify(A2.coeff(lg_p) + c2) == 0 and sp.simplify(A3.coeff(lg_p) + c3) == 0
R2s = sp.cancel(sp.together(A2.subs({lg_m: 0, lg_p: 0}))*(u_ - 1))
R3s = sp.cancel(sp.together(A3.subs({lg_m: 0, lg_p: 0}))*(u_ - 1)**2)
assert sp.denom(R2s).subs(u_, 1) != 0 and sp.denom(R3s).subs(u_, 1) != 0
def to_arb(expr):
    num, den = sp.fraction(sp.together(expr))
    pn = sp.Poly(sp.expand(num), u_, X_); pd = sp.Poly(sp.expand(den), u_, X_)
    def ev(p, u, X):
        r = arb(0)
        for (i, j), co in p.terms(): r += arb(int(sp.numer(co)))/int(sp.denom(co))*u**i*X**j
        return r
    return lambda u, X: ev(pn, u, X)/ev(pd, u, X)
R2 = to_arb(R2s); R3 = to_arb(R3s); C2f = to_arb(c2); C3f = to_arb(c3)
KE = {4: arb('9.08e6'), 0: arb(667)}
kap = {n: [fa(k) for k in FM[n]['kap']] for n in (0, 4)}
def kprime(n, nu):            # (k_n - kappa_1)/nu,  k_n = ((2n+1) - X_n)/nu
    r = arb(0)
    for a in range(2, len(kap[n])): r += kap[n][a]*nu**(a - 2)
    return r + arb(0, 1)*KE[n]*nu**6
def G(nua, nub):
    """upper bound of ln rho0 - 2 ln nu for nu in [nua, nub] (nua may be 0)"""
    nu = arb((nua + nub)/2, (nub - nua)/2*(1 + 1e-12))
    w = 20*nu; q = (1 + w*w).sqrt(); u = w + q; nt = (u + 1)/(40*u)          # nt = nu/t, t = u - 1
    kp4, kp0 = kprime(4, nu), kprime(0, nu)
    k4, k0 = kap[4][1] + nu*kp4, kap[0][1] + nu*kp0
    X4, X0 = 9 - nu*k4, 1 - nu*k0
    # coefficient of ln t:  C = (X4-X0)/4 + nu c2(X4)-c2(X0) + nu^2 (c3(X4)-c3(X0)) = 2 + nu^2 Q
    Q = -(kp4 - kp0)/4 - (8*(k4 + k0) + 10*(k4 - k0))/32 + nu*(k4 - k0)*(k4 + k0)/32 + (C3f(u, X4) - C3f(u, X0))
    # check: nu*(c2(X4)-c2(X0)) = nu (X4^2-X0^2)/32
    # 2 ln t = 2 ln nu - 2 ln nt ;  nu^2 ln t = nu^2 ln nu - nu^2 ln nt
    a_, b_ = arb(nua), arb(nub)
    def n2lnn(v): return arb(0) if v == 0 else v*v*v.log()
    lo = min(n2lnn(a_), n2lnn(b_)); n2l = arb(0).union(lo)                 # nu^2 ln nu in [min, 0] (nu <= e^-1/2)
    sing = -2*nt.log() + Q*(n2l - nu*nu*nt.log())
    reg = (X4 - X0)/4*(((u + 1)/(2*u)).log() - (1 + q).log()) \
        - (nu*(C2f(u, X4) - C2f(u, X0)) + nu*nu*(C3f(u, X4) - C3f(u, X0)))*(u + 1).log() \
        + nt*(R2(u, X4) - R2(u, X0)) + nt*nt*(R3(u, X4) - R3(u, X0))
    d7 = lambda s: lnY7(4, arb(s), nu) - lnY7(0, arb(s), nu)
    return sing + reg - d7(40) + d7(1)
if __name__ == '__main__':
    assert sp.simplify(c2 - (X_**2 + 5)/32) == 0
    nu_max = arb(1)/150
    # cells in nu: geometric from nu_max down to 1e-40, then [0, 1e-40]
    edges = [nu_max]; r = arb('0.97')
    while edges[-1] > arb('1e-40'): edges.append(edges[-1]*r)
    worst = None; cnt = 0
    for i in range(len(edges) - 1):
        nb, na = edges[i], edges[i + 1]
        val = 2*nb.log() + G(float(na.lower()), float(nb.upper()))
        cnt += 1
        if worst is None or val.upper() > worst[0]: worst = (float(val.upper()), float(1/nb.upper()))
    nb = edges[-1]; val = 2*nb.log() + G(0.0, float(nb.upper())); cnt += 1
    print(f"cells: {cnt}; last cell [0,{float(nb.upper()):.3g}]: ln rho0 <= {float(val.upper()):.4f}")
    print(f"max over cells of upper bound of ln rho0 = {worst[0]:.6f} (cell with c >= {worst[1]:.2f})")
    # sample values with c fixed (point balls) for information
    for c in (150, 1000, 1e4, 1e6, 1e12):
        nv = 1/c; v = 2*arb(nv).log() + G(nv, nv)
        print(f"  c = {c:.3g}: ln rho0 = {v.str(8)},  ln rho0 + 2 ln c = {(v + 2*arb(c).log()).str(8)}  (limit ln(3/64) = {float((arb(3)/64).log()):.6f})")
    E1 = arb('0.0270') + arb('0.00157')
    ok = worst[0] + float(E1.upper()) < 0 and val.upper() + E1.upper() < 0
    print(f"E^(1)_4 + E^(1)_0 <= {float(E1.upper())};  rho < 1 for all c >= 150: {ok}")
