# thm_limit.py -- symbolic facts about the Hermite limit (Lemma 1.1 and constants of Lemma 2.4).
import sympy as sp
x, s = sp.symbols('x s'); pi = sp.pi
def phi(n): return 2**sp.Rational(1,4)/sp.sqrt(2**n*sp.factorial(n))*sp.hermite(n, sp.sqrt(2*pi)*x)*sp.exp(-pi*x**2)
p0, p4 = phi(0), phi(4)
for n, p in ((0, p0), (4, p4)):
    nrm = sp.simplify(sp.integrate(p**2, (x, -sp.oo, sp.oo)))
    A0 = sp.simplify(-sp.diff(p, x, 2) + 4*pi**2*x**2*p - 2*pi*(2*n+1)*p)
    four = sp.simplify(sp.integrate(p*sp.cos(2*pi*x*sp.Symbol('y', real=True)), (x, -sp.oo, sp.oo)) - p.subs(x, sp.Symbol('y', real=True)))
    r = sp.diff(x**2*sp.diff(p, x), x)
    rn = sp.sqrt(sp.integrate(sp.expand(r**2), (x, -sp.oo, sp.oo)))
    print(f"n={n}: ||phi||^2={nrm}, A0 phi - E0 phi = {A0}, F(phi)-phi = {four}, ||(x^2 phi')'|| = {sp.nsimplify(rn)} = {sp.N(rn, 12)}")
I0 = sp.integrate(p0, (x, -sp.oo, sp.oo)); I4 = sp.simplify(sp.integrate(p4, (x, -sp.oo, sp.oo)))
print("I0^inf =", I0, "=", sp.N(I0), "   I4^inf =", I4, "=", sp.N(I4), "  phi0(0), phi4(0) =", sp.N(p0.subs(x, 0)), sp.N(p4.subs(x, 0)))
hinf = sp.simplify(I0*p4 - I4*p0)
print("h_inf(x) =", sp.factor(sp.simplify(hinf*sp.exp(pi*x**2))), "* e^{-pi x^2}")
print("h_inf(0) =", sp.simplify(hinf.subs(x, 0)), "   int h_inf =", sp.simplify(sp.integrate(hinf, (x, -sp.oo, sp.oo))))
# Mellin: int_0^oo x^{2k} e^{-pi x^2} x^{s-1} dx = (1/2) pi^{-(s+2k)/2} Gamma((s+2k)/2)
P = sp.Poly(sp.expand(sp.simplify(hinf*sp.exp(pi*x**2))), x); M = 0
for (k2,), co in P.terms():
    M += co*sp.Rational(1, 2)*pi**(-(s+k2)/2)*sp.gamma((s+k2)/2)
g = s*(s-1)/2*pi**(-s/2)*sp.gamma(s/2)
ratio = sp.simplify(sp.gammasimp(M/g))
print("M_inf(s)/g(s) =", ratio, " = ", sp.N(ratio), "   2/sqrt3 =", sp.N(2/sp.sqrt(3)))
