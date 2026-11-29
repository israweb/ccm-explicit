# g3_quasi.py -- exact (sympy) data for the second-order quasimode used in formal_G3.md.
#   A_eps = A_0 + eps*B,  B u = (x^2 u')',  Psi_n = phi_n + eps*phi1_n (Rayleigh-Schroedinger, first order),
#   (A_eps - E0 - eps*E1) Psi_n = eps^2 (B - E1) phi1_n  exactly on (-lam,lam).
#   Main term: W_main(z,eps) = 1/2 [Wh(s) + Wh(1-s)],  Wh(s) = [P(s) + a0 (s-1)]/(s(s-1))  (polynomial in s),
#   where M^inf(h^m)(s) = (1/2) pi^{-s/2} Gamma(s/2) P(s),  h^m = (J0 Psi4 - J4 Psi0)/(N0 N4),  a0 = h^m(0).
import sympy as sp, pickle
x, s, e, z = sp.symbols('x s epsilon z'); pi = sp.pi
N = [0, 2, 4, 6, 8]
def phi(n):
    f = sp.hermite(n, sp.sqrt(2*pi)*x)*sp.exp(-pi*x**2)
    return sp.expand(f/sp.sqrt(sp.integrate(sp.expand(f**2), (x, -sp.oo, sp.oo))))
ph = {n: phi(n) for n in N}; E0 = {n: 2*pi*(2*n+1) for n in N}
Bop = lambda f: sp.diff(x**2*sp.diff(f, x), x)
ip = lambda f, g: sp.simplify(sp.integrate(sp.expand(f*g), (x, -sp.oo, sp.oo)))
out = {}
for n in (0, 4):
    Bphi = Bop(ph[n]); E1 = ip(Bphi, ph[n])
    p1 = sum(-ip(Bphi, ph[m])/(E0[m]-E0[n])*ph[m] for m in N if m != n)
    p1 = sp.expand(sp.simplify(p1))
    r2 = sp.expand(Bop(p1) - E1*p1)
    # exact residual check: (A0 + eps B - E0 - eps E1)(phi + eps p1) - eps^2 r2 == 0
    A0 = lambda f: -sp.diff(f, x, 2) + 4*pi**2*x**2*f
    Psi = ph[n] + e*p1
    chk = sp.simplify(sp.expand(A0(Psi) + e*Bop(Psi) - (E0[n] + e*E1)*Psi - e**2*r2))
    rho2 = sp.sqrt(ip(r2, r2)); n1 = ip(p1, p1); orth = ip(p1, ph[n])
    J0 = sp.simplify(sp.integrate(ph[n], (x, -sp.oo, sp.oo))); J1 = sp.simplify(sp.integrate(p1, (x, -sp.oo, sp.oo)))
    out[n] = dict(E1=E1, p1=p1, rho2=rho2, n1=n1, J0=J0, J1=J1, Psi=Psi)
    print(f"n={n}: E1 = {E1} = {sp.N(E1,10)},  residual check = {chk},  <phi1,phi> = {orth}")
    print(f"      rho2 = ||(B-E1)phi1|| = {sp.nsimplify(rho2)} = {sp.N(rho2,12)},  ||phi1||^2 = {n1} = {sp.N(n1,12)}")
    print(f"      J^inf = int Psi = {J0} + eps*({J1}) = {sp.N(J0,10)} + eps*{sp.N(J1,10)}")
    print(f"      phi1(0) = {sp.N(p1.subs(x,0),10)},  sup-free Gaussian factor check: p1*exp(pi x^2) = {sp.factor(sp.simplify(p1*sp.exp(pi*x**2)))}")
# main term
N0 = sp.sqrt(1 + e**2*out[0]['n1']); N4 = sp.sqrt(1 + e**2*out[4]['n1'])
J = {n: out[n]['J0'] + e*out[n]['J1'] for n in (0, 4)}
hm_num = sp.expand(J[0]*out[4]['Psi'] - J[4]*out[0]['Psi'])          # = N0 N4 * h^m
Pp = sp.Poly(sp.expand(sp.simplify(hm_num*sp.exp(pi*x**2))), x); P = 0
for (k2,), co in Pp.terms():
    k = k2//2; P += co*pi**(-k)*sp.prod([(s/2+i) for i in range(k)])
P = sp.expand(P); a0 = sp.expand(hm_num.subs(x, 0))
print("P(1) =", sp.simplify(P.subs(s, 1)), " (must be 0);  a0 = h^m(0)*N0N4 =", sp.factor(a0), "=", sp.N(sp.factor(a0)))
q, r = sp.div(sp.Poly(sp.expand(P + a0*(s-1)), s), sp.Poly(s*(s-1), s))
print("division remainder:", sp.simplify(r.as_expr()))
Wh = sp.expand(q.as_expr())                                           # = N0 N4 * Wh(s)
Wz = sp.expand((Wh + Wh.subs(s, 1-s))/2); Wz = sp.expand(Wz.subs(s, sp.Rational(1,2)+sp.I*z))
Wz = sp.expand(sp.simplify(Wz))
print("N0N4*W_main(z,eps) =", sp.collect(Wz, e))
c0 = sp.simplify(Wz.coeff(e, 0)); c1 = sp.simplify(Wz.coeff(e, 1)); c2 = sp.simplify(Wz.coeff(e, 2))
print("order 0:", c0, "   order 1 / (2/sqrt3):", sp.expand(sp.simplify(c1/c0*pi)), "/pi   (expect z^2/16 - 45/64)")
print("order 2 coefficient of N0N4*W_main:", sp.expand(c2), "=", sp.N(sp.expand(c2), 8))
pickle.dump(dict(out={n: {k: str(v) for k, v in out[n].items()} for n in out}, Wz=str(Wz), a0=str(a0)),
            open('./g3_quasi.pkl', 'wb'))
