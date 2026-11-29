# pt1_wkb.py -- (1) recurrence for the odd mode, numerically; (2) formal WKB for the ODD normalised recurrence
#   c(s+1) Y(s+2) + (s(s-1)-chi) Y(s) - c(s-2) Y(s-2) = 0   (Y = Wt, odd normalisation pi^{(s+1)/2}/Gamma((s+1)/2))
# divided by 2c^2 Y:  (w+e/2) e^{D+} + 2w^2 - e w - e X/2 - (w - e) e^{D-} = 0,  w = s/(2c), e = 1/c.
import sys, sympy as sp, cmath, math
sys.path.insert(0, '.')
w, e, X = sp.symbols('w epsilon X')
q = sp.sqrt(1+w**2); rp = q - w; Phi1 = sp.log(rp)
P2, P3 = sp.diff(Phi1, w), sp.diff(Phi1, w, 2)
A1s, A2s, B1s = sp.symbols('A1 A2 B1')
def D(sg): return sg*Phi1 + e*P2/2 + sg*e**2*P3/6 + sg*e*A1s + e**2*A2s/2 + sg*e**2*B1s
E = (w+e/2)*sp.exp(D(1)) + 2*w**2 - e*w - e*X/2 - (w - e)*sp.exp(D(-1))
ser = sp.diff(E,e).subs(e,0)*e + sp.diff(E,e,2).subs(e,0)/2*e**2 + E.subs(e,0)
print("order 0 residual:", sp.simplify(E.subs(e,0)))
A1 = sp.simplify(sp.solve(sp.diff(E,e).subs(e,0), A1s)[0])
A1even = 1/(4*q) + X/(4*w*q) - 1/(4*w) - w/(2*(1+w**2))
print("A1'(odd) - [A1'(even) - 1/(2w)] =", sp.simplify(A1 - (A1even - 1/(2*w))))
B1 = sp.simplify(sp.solve((sp.diff(E,e,2).subs(e,0)/2).subs({A1s: A1, A2s: sp.diff(A1, w)}), B1s)[0])
t = sp.symbols('t', positive=True)
B3 = sp.simplify(B1.subs(X, 3))
print("X=3: A2' at w->0:", sp.series(B3, w, 0, 2))
print("X=3: A2' at w->oo:", sp.series(sp.simplify(B3.subs(w, 1/t)), t, 0, 4))
# closed form A1 (odd) and value on the line w = i x
A1cl = sp.asinh(w)/4 + (X-3)/4*sp.log(w) - X/4*sp.log(1+q) - sp.log(1+w**2)/4
print("d/dw A1cl - A1'(odd) =", sp.simplify(sp.diff(A1cl, w) - A1))
x = sp.symbols('x', positive=True)
Phi = -w*sp.asinh(w) + q - 1
lineval = sp.simplify((Phi.diff(w)/4 + A1cl).subs(X, 3).subs(w, sp.I*x))
S1d = -sp.Rational(3, 4)*sp.log((1+sp.sqrt(1-x**2))/2) - sp.log(1-x**2)/4
print("[Phi'/4 + A1]_{w=ix, X=3} - S1^(d)(x) =", sp.simplify(sp.expand_log(lineval - S1d, force=True)), " (numeric at x=0.37:", sp.N((lineval-S1d).subs(x, 0.37)), ")")
# (1) numerics: recurrence (1.1) in normalised form for the odd mode, and odd normalised recurrence
from pt1_mode import Odd
from flint import acb, arb
for lam2 in (3, 5):
    o = Odd(lam2); c = o.cA; chi = o.chi
    for s in (acb(3.5, 2), acb(4, -7), acb(0.5, 11)):
        r1 = (s*(s-1)-chi)*o.m(s) - (s-1)*(s-2)*o.m(s-2) + c*c*o.m(s+2)
        r2 = c*(s+1)*o.Wt(s+2) + (s*(s-1)-chi)*o.Wt(s) - c*(s-2)*o.Wt(s-2)
        print(f"lam2={lam2} s={complex(float(s.real.mid()),float(s.imag.mid()))}: rel.res (1.1)={float(abs(r1).mid()/abs(c*c*o.m(s+2)).mid()):.2e}  odd-normalised={float(abs(r2).mid()/abs(c*(s+1)*o.Wt(s+2)).mid()):.2e}")
