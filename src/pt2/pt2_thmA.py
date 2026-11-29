# pt2_thmA.py -- symbolic/explicit constants for the odd sector of Theorem A (formal_partner2.md, section 5):
#  Hermite limit, rho_1 = eps ||(x^2 phi_1')'||, gap Delta_1, delta_1, critical-line constant K_D^(1), and a numerical check
#  of |W~_1 - 2^{1/4} sqrt(pi)| against the bound (pt1_mode).
import sympy as sp
x, s = sp.symbols('x s', positive=True)
pi = sp.pi
phi = lambda n: 2**sp.Rational(1, 4)/sp.sqrt(2**n*sp.factorial(n))*sp.hermite(n, sp.sqrt(2*pi)*x)*sp.exp(-pi*x**2)
for n in (0, 1, 4):
    f = phi(n)
    nrm = sp.simplify(sp.integrate(f**2, (x, -sp.oo, sp.oo)))
    r2 = sp.simplify(sp.integrate(sp.diff(x**2*sp.diff(f, x), x)**2, (x, -sp.oo, sp.oo)))
    E = sp.simplify(sp.integrate(sp.diff(f, x)**2 + 4*pi**2*x**2*f**2, (x, -sp.oo, sp.oo)))
    print(f"n={n}: ||phi||^2 = {nrm}, E^0 = {E} = {float(E):.6f}, ||(x^2 phi')'|| = {sp.sqrt(r2)} = {float(sp.sqrt(r2)):.6f}")
f1 = phi(1)
M = sp.simplify(sp.integrate(f1*x**(s - 1), (x, 0, sp.oo), conds='none'))
Wt = sp.simplify(pi**((s + 1)/2)*M/sp.gamma((s + 1)/2))
print("phi_1 =", sp.simplify(f1), ";  M_inf(s) =", M, ";  W~_inf =", Wt, "=", float(Wt))
# gap and delta_1 (Lemmas A.3-A.5 odd), eps <= 1e-3
import math
E1, E3 = 6*math.pi, 14*math.pi
C1 = 4*E3 + math.pi**2/4
rho1 = math.sqrt(float(sp.integrate(sp.diff(x**2*sp.diff(f1, x), x)**2, (x, -sp.oo, sp.oo))))
for e in (1e-3, 1e-4):
    se = math.sqrt(e); D1 = 8*math.pi - C1*se
    cond = 4*math.pi**2/se > 2*E3 + math.pi**2/4*se
    print(f"eps={e:.4g}: C'_1 = {C1:.2f}, Delta_1 >= 8pi - C'_1 eps^1/2 = {D1:.3f} (cond Lemma A.3 for k=1: {cond});  "
          f"delta_1 <= rho_1 eps/Delta_1 (+ ...) = {rho1/D1:.4f} eps;  ||u||_H <= {rho1*math.sqrt(E1 + D1 + 1)/D1:.4f} eps")
C0 = 2 + 2/math.sqrt(3) + 1/(math.sqrt(2)*math.pi)
e = 1e-3; D1 = 8*math.pi - C1*math.sqrt(e)
KD = C0*(rho1*math.sqrt(E1 + D1 + 1)/D1 + rho1**2*e/D1**2*math.sqrt(E1 + 1))
print(f"rho_1/eps = {rho1:.6f};  C_0 = {C0:.4f};  K_D^(1) <= {KD:.4f} (eps <= 1e-3, up to O(e^-c));  with Delta_1 = 8pi (limit): {C0*rho1*math.sqrt(E1+8*math.pi+1)/(8*math.pi):.4f}")

# numerical check on the line: (W - 2^{1/4} sqrt pi) vs the predicted first term 2^{1/4} sqrt(pi) (z^2 - 3/2)/(8c) and the bound K_D eps/|gamma_1(s)|
import sys; sys.path.insert(0, '.')
from pt1_mode import Odd
from flint import acb, arb
W0 = 2**0.25*math.sqrt(math.pi)
for lam2 in (13, 30):
    O = Odd(lam2); c = 2*math.pi*lam2
    for z in (0.0, 3.0, 2.0 - 0.7j):
        sv = acb(0.5) + acb(0, 1)*acb(z); Wv = (O.Wt(sv) + O.Wt(1 - sv))/2
        dev = complex(Wv) - W0
        g1 = abs(complex((acb(arb.pi())**(-(sv + 1)/2))*((sv + 1)/2).gamma()))
        print(f"lam2={lam2} z={z}: W - 2^(1/4)sqrt(pi) = {dev:.6e};  / [2^(1/4)sqrt(pi)(z^2-3/2)/(8c)] = {dev/(W0*(z*z - 1.5)/(8*c)):.4f};  "
              f"K_D eps/|gamma_1| = {KD/lam2/g1:.3e}" + ("  (line)" if isinstance(z, float) else ""))
