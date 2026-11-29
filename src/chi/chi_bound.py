# Rigorous two-sided bound for chi_n(c), n=0,4, via quasimode (RS order K) + Kato-Temple + IMS gap.
# All exact rationals in sympy; final numeric bounds in arb (python-flint), rounded outward.
import sympy as sp, sys, math
from flint import arb, ctx
ctx.prec = 200
from chi_rs import t, nu, Hop, Bop, mom, rs
KAPPA = {4: ['43/4','207/16','2715/64','197577/1024','4339005/4096','216721017/32768','5961939375/131072'],
         0: ['3/4','3/16','15/64','453/1024','4425/4096','104613/32768','1442595/131072']}
def coeffs_t(expr):   # dict m -> poly in nu, for t^(2m)
    P = sp.Poly(sp.expand(expr), t); d = {}
    for (k,), a in P.terms():
        assert k%2==0; d[k//2] = sp.expand(a)
    return d
def fullline(dc): return sp.expand(sum(a*mom(m) for m,a in dc.items()))
def R2a(r):
    r = sp.Rational(r); return arb(r.p)/arb(r.q)
def absbound(poly, nu0):   # sup_{0<=nu<=nu0} |poly(nu)| <= sum |coef| nu0^i  (arb)
    P = sp.Poly(sp.expand(poly), nu); s = arb(0)
    for (i,), a in P.terms(): s += abs(arb(sp.Rational(a).p)/arb(sp.Rational(a).q))*R2a(nu0)**i
    return s
def lowbound(poly, nu0):   # inf over [0,nu0] >= p(0) - sum_{i>=1} |coef| nu0^i
    P = sp.Poly(sp.expand(poly), nu); s = arb(0)
    for (i,), a in P.terms():
        v = arb(sp.Rational(a).p)/arb(sp.Rational(a).q)
        s += v if i==0 else -abs(v)*R2a(nu0)**i
    return s
def That(m, c):   # (1/sqrt pi) * 2 int_{sqrt c}^inf t^{2m} e^{-t^2} dt  <= c^{m-1/2} e^{-c} / (sqrt(pi)(1-(2m-1)/(2c)))
    c = arb(c); return c**(arb(m)-arb(1)/2)*(-c).exp()/(arb.pi().sqrt()*(1-(arb(2*m)-1)/(2*c)))
def run(n, K, c0, ell):
    phi, u, X = rs(n, K)
    U = sp.expand(sum(nu**a*u[a] for a in range(K+1)))
    LU = sp.expand(Hop(U) + nu*Bop(U))
    dN, dA, dQ = coeffs_t(U*U), coeffs_t(U*LU), coeffs_t(LU*LU)
    N, A, Q = fullline(dN), fullline(dA), fullline(dQ)
    # Rayleigh quotient series and comparison with kappa table
    ser = sp.series(A/N, nu, 0, 2*K+2).removeO()
    kap = [sp.Rational(k) for k in KAPPA[n]]
    Xtr = (2*n+1) - sum(kap[a-1]*nu**a for a in range(1, 2*K+2))
    print(f"n={n} K={n and K or K}: RQ series coefficients match kappa table up to nu^{2*K+1}:",
          sp.expand(ser - Xtr) == 0)
    Peta = sp.expand(A - N*Xtr); Eps = sp.expand(Q*N - A*A)
    lowP = min(sp.Poly(Peta, nu).monoms())[0]; lowE = min(sp.Poly(Eps, nu).monoms())[0]
    print(f"  ord_nu(A-N*X_tr) = {lowP},  ord_nu(QN-A^2) = {lowE}  (expect {2*K+2})")
    nu0 = sp.Rational(1, c0); nu0a = arb(1)/arb(c0)
    Nlow = lowbound(N, nu0)
    Ceta = absbound(sp.expand(Peta/nu**(2*K+2)), nu0)/Nlow          # |eta_inf - X_tr| <= Ceta nu^{2K+2}
    Ceps = absbound(sp.expand(Eps/nu**(2*K+2)), nu0)/(Nlow*Nlow)    # eps_inf^2 <= Ceps nu^{2K+2}
    # tails (monotone decreasing in c for c>=c0 since c0 > max m + 2K+2): bound sup_{c>=c0} tail*c^{2K+2}
    mmax = max(max(dQ), max(dA), max(dN)); assert c0 > mmax + 2*K + 4
    tN = sum(absbound(a, nu0)*That(m, c0) for m,a in dN.items())
    tA = sum(absbound(a, nu0)*That(m, c0) for m,a in dA.items())
    tQ = sum(absbound(a, nu0)*That(m, c0) for m,a in dQ.items())
    Aab, Qab, Nab = absbound(A, nu0), absbound(Q, nu0), absbound(N, nu0)
    Nl = Nlow - tN
    tail_eta = (tA + (Aab/Nlow)*tN)/Nl
    tail_E = (tQ*Nab + Qab*tN + tQ*tN + 2*Aab*tA + tA*tA)/(Nl*Nl)
    sc = arb(c0)**(2*K+2)
    Ceta_t = Ceta*(Nlow/Nl) + tail_eta*sc          # crude: (Nlow/Nl)>=1 covers denominator change
    Ceps_t = Ceps*(Nlow/Nl)**2 + tail_E*sc
    # gap (IMS):  X_{n+2} >= beta = q(1-nu(sqrt q + ell c^{1/4})^2) - pi^2/(4 ell^2 sqrt c), q = 2n+5  (increasing in c)
    q = 2*n+5; c0a = arb(c0)
    beta = q*(1 - (arb(q).sqrt() + ell*c0a**(arb(1)/4))**2/c0a) - arb.pi()**2/(4*ell**2*c0a.sqrt())
    assert arb(q).sqrt() + ell*c0a**(arb(1)/4) < c0a.sqrt()
    # eta <= 2n+1: X_tr <= 2n+1 - kappa1 nu, and error (Ceta_t nu^{2K+2}) <= kappa1 nu at nu<=nu0
    assert Ceta_t*nu0a**(2*K+1) < arb(sp.Rational(KAPPA[n][0]).p)/arb(sp.Rational(KAPPA[n][0]).q)
    gap_up = beta - (2*n+1)
    if n == 4:  # alpha: X_2 <= 5/(1-tau^2); eta >= 9 - (sum kappa nu0^a) - Ceta_t nu0^{2K+2}
        tau2 = 2*(That(0, c0) + 4*That(2, c0))   # |phi2|^2=(4t^2-2)^2/8 <= 4t^4+1; |a phi0+b phi2|^2 <= 2a^2phi0^2+2b^2phi2^2
        alpha = 5/(1-tau2)
        etalow = 9 - sum(arb(sp.Rational(k).p)/arb(sp.Rational(k).q)*nu0a**(i+1) for i,k in enumerate(KAPPA[n])) - Ceta_t*nu0a**(2*K+2)
        gap_dn = etalow - alpha
    else:
        gap_dn = None
    assert gap_up > 0
    CKT = Ceps_t/gap_up if gap_dn is None else Ceps_t/min(gap_up.lower(), gap_dn.lower())
    # Kato-Temple applicability: eps^2 < (eta-alpha)(beta-eta)
    if gap_dn is not None: assert Ceps_t*nu0a**(2*K+2) < gap_up*gap_dn
    # total: |X_n - X_7| <= (Ceta_t + CKT) nu^{2K+2} + sum_{a=2K+2}^{7} kappa_a nu^a
    extra = sum(arb(sp.Rational(KAPPA[n][a-1]).p)/arb(sp.Rational(KAPPA[n][a-1]).q)*nu0a**(a-2*K-2) for a in range(2*K+2, 8))
    Ctot = Ceta_t + CKT + extra
    f = lambda a: float(a.upper()) if hasattr(a,'upper') else float(a)
    print(f"  c0={c0}, ell={ell}: Ceta={f(Ceta):.4g} Ceps={f(Ceps):.4g} tail_eta*c0^p={f(tail_eta*sc):.2e} tail_E*c0^p={f(tail_E*sc):.2e}")
    print(f"  gap_up=beta-(2n+1) >= {float(gap_up.lower()):.4f}" + ("" if gap_dn is None else f", gap_dn >= {float(gap_dn.lower()):.4f}, tau2={float(tau2.upper()):.2e}"))
    print(f"  ==> for c>=c0: |chi_n/c - X7(nu)| <= {f(Ctot):.5g} * c^-{2*K+2}   [Ceta={f(Ceta_t):.4g}, eps2/gap={f(CKT):.4g}, X7 tail={f(extra):.4g}]")
    return Ctot
if __name__ == "__main__":
    for (n,K,c0,ell) in [(0,1,40,0.68),(0,3,40,0.68),(4,1,150,0.5),(4,3,150,0.5),(4,1,300,0.52),(4,3,300,0.52),(4,1,1000,0.54),(4,3,1000,0.54)]:
        run(n,K,c0,ell)
