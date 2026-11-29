# pg3_quasi.py -- exact (sympy) quasimode data for the partner (odd mode n=1), formal_partner_G3.md sec. 2-3.
#   A_eps = A_0 + eps B, B u = (x^2 u')';  Psi = phi_1 + eps phi^1 (+ eps^2 phi^2 for the by-product);
#   (A_eps - E0 - eps E1) Psi = eps^2 r,  r = (B - E1) phi^1  exactly.
#   Main term: Wm(z,eps) = 1/(2 N1) [Q(s) + Q(1-s)],  M^inf(Psi)(s) = gamma_1(s) Q(s),  gamma_1 = pi^{-(s+1)/2} Gamma((s+1)/2).
import sympy as sp, pickle
x, s, e, z, nu = sp.symbols('x s epsilon z nu'); pi = sp.pi
NB = [1, 3, 5, 7, 9, 11, 13]
def phi(n):
    f = sp.hermite(n, sp.sqrt(2*pi)*x)*sp.exp(-pi*x**2)
    f = sp.expand(f/sp.sqrt(sp.integrate(sp.expand(f**2), (x, -sp.oo, sp.oo))))
    if sp.diff(f, x).subs(x, 0) < 0: f = -f          # phi_n'(0) > 0 for n = 1
    return f
ph = {n: phi(n) for n in NB}; E0 = {n: 2*pi*(2*n+1) for n in NB}
Bop = lambda f: sp.diff(x**2*sp.diff(f, x), x)
A0 = lambda f: -sp.diff(f, x, 2) + 4*pi**2*x**2*f
ip = lambda f, g: sp.simplify(sp.integrate(sp.expand(f*g), (x, -sp.oo, sp.oo)))
n = 1
Bphi = Bop(ph[n]); E1 = ip(Bphi, ph[n])
cB = {m: ip(Bphi, ph[m]) for m in NB}
print("<B phi_1, phi_m> :", {m: cB[m] for m in NB})
p1 = sp.expand(sp.simplify(sum(-cB[m]/(E0[m]-E0[n])*ph[m] for m in NB if m != n)))
r2 = sp.expand(Bop(p1) - E1*p1)
Psi = ph[n] + e*p1
chk = sp.simplify(sp.expand(A0(Psi) + e*Bop(Psi) - (E0[n] + e*E1)*Psi - e**2*r2))
rho2 = sp.sqrt(ip(r2, r2)); n1 = ip(p1, p1)
print(f"E1 = {E1};  residual identity check = {chk};  <phi^1,phi_1> = {ip(p1, ph[n])}")
print(f"rho = ||(B-E1)phi^1|| = {sp.nsimplify(rho2)} = {sp.N(rho2, 12)};   ||phi^1||^2 = {n1} = {sp.N(n1, 12)}")
print(f"phi^1 * exp(pi x^2) = {sp.factor(sp.simplify(p1*sp.exp(pi*x**2)))}")
print(f"phi_1 = {ph[1]}")
def Qof(f):     # f = poly_odd(x) e^{-pi x^2}  ->  Q(s) with M^inf(f) = gamma_1(s) Q(s)
    P = sp.Poly(sp.expand(sp.simplify(f*sp.exp(pi*x**2))), x); Q = 0
    for (k1,), co in P.terms():
        assert k1 % 2 == 1; k = (k1-1)//2
        Q += co*sp.Rational(1, 2)*pi**(-k)*sp.prod([((s+1)/2 + i) for i in range(k)])
    return sp.expand(Q)
N1 = sp.sqrt(1 + e**2*n1)
Q = Qof(Psi)
Wnum = sp.expand(((Q + Q.subs(s, 1-s))/2).subs(s, sp.Rational(1, 2) + sp.I*z))    # = N1 * Wm
Wnum = sp.expand(sp.simplify(Wnum))
W0 = sp.simplify(Wnum.coeff(e, 0)); w1 = sp.simplify(sp.expand(Wnum.coeff(e, 1)/W0))
print("N1*Wm(z,eps) = W0*(1 + eps*w1(z)),  W0 =", W0, "=", sp.N(W0), ",  w1 =", sp.collect(sp.expand(w1*pi), z), "/pi")
assert sp.simplify(Wnum - W0*(1 + e*w1)) == 0
# ln Wm - pred at first order
x_ = z*nu/2
Sser = 2*sum(sp.binomial(2*k, k)/(4**k*(2*k+1)*(2*k+2))*x_**(2*k+2) for k in range(4))
S1d = -sp.Rational(3, 4)*sp.log((1 + sp.sqrt(1 - x_**2))/2) - sp.Rational(1, 4)*sp.log(1 - x_**2)
Gexpr = sp.log(1 + 2*pi*nu*w1) - sp.log(sp.sqrt(1 + (2*pi*nu)**2*n1)) - Sser/(2*nu) - S1d
Gs = sp.expand(sp.series(Gexpr, nu, 0, 3).removeO())
print("G(z,nu) = ln Wm - ln W0 - S/(2nu) - S1^(d)  =", sp.collect(Gs, nu), " + O(nu^3)")
print("  i.e. in eps: coefficient of eps =", sp.simplify(Gs.coeff(nu, 1)/(2*pi)), "  (expect -3/(32 pi))")
# ---------- by-product: second-order quasimode (exact eps^2 main term) ----------
E2 = ip(Bop(p1), ph[n])
cm = {m: ip(Bop(p1) - E1*p1, ph[m]) for m in NB}
p2 = sp.expand(sp.simplify(sum(-cm[m]/(E0[m]-E0[n])*ph[m] for m in NB if m != n)))
chk2 = sp.simplify(sp.expand(A0(p2) - E0[n]*p2 + Bop(p1) - E1*p1 - E2*ph[n]))
print(f"second order: E2 = {E2} = {sp.N(E2)};  RS identity check = {chk2};  NB-truncation ok if phi^2 uses <= phi_9:",
      sorted(m for m in NB if cm[m] != 0))
Psi2 = ph[n] + e*p1 + e**2*p2
nrm2 = sp.expand(ip(sp.expand(Psi2**2), 1))
Q2 = Qof(Psi2)
Wn2 = sp.expand(sp.simplify(((Q2 + Q2.subs(s, 1-s))/2).subs(s, sp.Rational(1, 2) + sp.I*z)))
Wm2 = Wn2/sp.sqrt(nrm2)
G2expr = sp.log(Wm2.subs(e, 2*pi*nu)/W0) - Sser/(2*nu) - S1d
G2s = sp.expand(sp.series(G2expr, nu, 0, 3).removeO())
c2 = sp.simplify(G2s.coeff(nu, 2)/(4*pi**2))
print("with Psi^(2):  ln W - pred = -3 eps/(32 pi) + eps^2 * (", sp.collect(sp.expand(c2), z), ") + O(eps^3)")
print("   eps^2 coefficient at z=0:", sp.nsimplify(sp.simplify(c2.subs(z, 0)*pi**2)), "/pi^2 =", sp.N(c2.subs(z, 0)))
print("   z^2 eps^2 coefficient:", sp.simplify(sp.expand(c2).coeff(z, 2)))
pickle.dump(dict(E1=str(E1), rho=str(rho2), n1=str(n1), p1=str(p1), W0=str(W0), w1=str(w1), phi1=str(ph[1]),
                 E2=str(E2), c2=str(c2), Wn2=str(Wn2), nrm2=str(nrm2)), open('./pg3_quasi.pkl', 'wb'))
