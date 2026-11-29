# mid_match.py -- junction identities between the outer WKB (Prop. D.5) and the inner approximant Y_K.
# Outer: ln Y = c Phi(w) + A_1(w) + nu A_2(w) + ..., w = s/(2c) = nu*s/2.  Monomial nu^a s^b of the double expansion:
#   b = a+1 : only c*Phi      -> compare with [nu^a s^{a+1}] L_a
#   b = a   : only A_1(X=2n+1) -> compare with [nu^a s^a] L_a
#   b = a-1 : nu*A_2 + kappa_1-part of A_1 -> compare with [nu^a s^{a-1}] L_a ;  also log terms nu*ln w must cancel
import sympy as sp, pickle
from fractions import Fraction as F
w, nu, X = sp.symbols('w nu X')
FM = pickle.load(open('./mid_formal.pkl', 'rb')); K = len(FM[4]['N'])-1
Phi = -w*sp.asinh(w) + sp.sqrt(1+w**2) - 1
q = sp.sqrt(1+w**2)
A1 = sp.asinh(w)/4 + (X-1)/4*sp.log(w) - X/4*sp.log(1+q) - sp.log(1+w**2)/4
# (2.1) to order nu^2, by hand:  D_+ = Phi' + nu u1 + nu^2 (u2 + A2'),  D_- = -Phi' + nu v1 + nu^2 (v2 - A2'),  r = e^{Phi'} = q - w
k1 = sp.Symbol('k1')
d1, d2, d3 = [sp.diff(Phi, w, j) for j in (1, 2, 3)]
A1p = sp.diff(A1, w); A1pp = sp.diff(A1, w, 2)
r = q - w
u1 = d2/2 + A1p; u2 = d3/6 + A1pp/2
v1 = d2/2 - A1p; v2 = -d3/6 + A1pp/2
# check order nu^1 vanishes (defines A_1):  w r u1 - w - X/2 - w v1/r + 1/(2r) = 0
e1 = w*r*u1 - w - X/2 - w*v1/r + 1/(2*r)
print("order nu^1 residual (A_1 equation) at w=3/7, X=9:", sp.N(e1.subs({w: sp.Rational(3, 7), X: 9}), 30))
beta = w*r*(u2 + u1**2/2) + k1/2 - w/r*(v2 + v1**2/2) + v1/(2*r)
sol = -beta/(2*w*q)            # A_2'  (coefficient of A_2' in order nu^2 is w(r+1/r) = 2wq)
for n in (4, 0):
    Xv = 2*n+1; kap1 = FM[n]['kap'][1]; kap1 = sp.Rational(kap1.numerator, kap1.denominator)
    polys = FM[n]['polys']
    co = lambda a, b: (sp.Rational(polys[a-1][b].numerator, polys[a-1][b].denominator) if 0 <= b < len(polys[a-1]) else 0)
    # (i) Phi
    tPhi = sp.series(Phi, w, 0, 2*K+3).removeO()
    ok1 = all(sp.Rational(tPhi.coeff(w, a+1))/2**(a+1) == co(a, a+1) for a in range(1, K+1))  # c*Phi(nu s/2): nu^a s^{a+1} coeff = phi_{a+1}/2^{a+1}
    # (ii) A_1 regular part at X = 2n+1
    A1r = A1.subs(X, Xv) - (Xv-1)*sp.log(w)/4
    tA1 = sp.series(A1r, w, 0, K+2).removeO()
    ok2 = [(sp.Rational(tA1.coeff(w, a))/2**a, co(a, a)) for a in range(1, K+1)]
    print(f"n={n}: (i) [nu^a s^(a+1)]L_a = Taylor(c*Phi), a<=7: {ok1}")
    print(f"      (ii) [nu^a s^a]L_a vs A_1 Taylor (a=1..7): {all(x == y for x, y in ok2)}  {ok2[:3]}")
    # (iii) A_2' Laurent at w=0 with X = 2n+1, k1 = kappa_1
    A2p = sol.subs({X: Xv, k1: kap1})
    L2 = sp.series(A2p, w, 0, 2).removeO()
    cm2, cm1 = L2.coeff(w, -2), L2.coeff(w, -1)
    print(f"      (iii) with X = (2n+1) - kappa_1 nu inside (2.1): A_2' = {cm2}/w^2 + {cm1}/w + O(1);  no nu*ln w term (log cancellation of D.5(iv)): {cm1 == 0}")
    # inner a=0 term: ln P_n = ln(lead s^{n/2}) - [n=4] 1/s + ... ;  outer: nu*A_2 -> nu*(-cm2/w) = -2 cm2 / s
    print(f"      s^-1 term: outer {-2*cm2}, inner {(-1 if n == 4 else 0)}")
    # (iv) diagonal b=a-1: inner [nu^a s^(a-1)] vs outer: nu*A_2 regular Taylor + (-kappa_1 nu/4)*(-ln(1+q)) - ... (X-shift of A_1, regular part)
    A2reg = sp.integrate(sp.series(A2p - cm2/w**2 - cm1/w, w, 0, K+1).removeO(), w)
    dA1 = sp.diff(A1, X).subs(X, Xv) - sp.log(w)/4         # regular part of dA1/dX
    tot = sp.series(A2reg, w, 0, K+1).removeO()   # (X-shift kappa_1 nu is already inside A_2 via beta)  # outer coefficient of nu * w^m  -> nu^{m+1} s^m / 2^m
    ok4 = [(sp.Rational(tot.coeff(w, m))/2**m, co(m+1, m)) for m in range(1, K)]
    print(f"      (iv) [nu^(m+1) s^m] (b=a-1 diagonal, m=1..{K-1}): {all(x == y for x, y in ok4)}  {ok4[:3]}")
