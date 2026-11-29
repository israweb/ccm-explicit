# pt1_chi.py -- input (E) for the ODD mode n=1: two-sided bound |chi_1/c - X_7^{(1)}(1/c)| <= C c^-8 (Kato-Temple + IMS gap),
# reusing chi_bound.run with odd quasimodes (chi_rs.solve_H patched to odd polynomials) and the kappa table of pt1_mid.py.
# Also: certified Sturm enclosures of chi_1(c) on the odd Legendre Jacobi matrix (cross-check).
import sys, pickle, sympy as sp
sys.path.insert(0, '.')
import chi_rs, chi_bound
from chi_rs import t, Hop, ip
def solve_H_par(rhs, phi, n):
    d = sp.Poly(rhs, t).degree(); par = n % 2
    cs = sp.symbols('a0:%d' % (d+1)); p = sum(cs[k]*t**k for k in range(par, d+1, 2))
    eqs = sp.Poly(sp.expand(Hop(p)-(2*n+1)*p-rhs), t).all_coeffs() + [ip(p, phi)]
    sol = sp.solve(eqs, [cs[k] for k in range(par, d+1, 2)], dict=True)
    assert len(sol) == 1; return sp.expand(p.subs(sol[0]))
chi_rs.solve_H = solve_H_par
FM = pickle.load(open('./pt1_mid.pkl', 'rb'))
chi_bound.KAPPA[1] = [str(k) for k in FM['kap'][1:8]]
print("kappa^(1) from the recurrence (pt1_mid):", chi_bound.KAPPA[1])
phi, u, X = chi_rs.rs(1, 3); print("RS eigenvalue coefficients (continuous operator), -X_a:", [str(-x) for x in X[1:]])
res = {}
for (K, c0, ell) in [(1, 40, 0.68), (3, 40, 0.68), (3, 100, 0.68), (3, 300, 0.7)]:
    try: res[(K, c0)] = chi_bound.run(1, K, c0, ell)
    except AssertionError as e: print("assert failed", K, c0, ell, e)
# certified Sturm enclosures, odd sector
from flint import arb, ctx
ctx.prec = 400
def X7(c):
    nu = 1/arb(c); return 3 - sum(arb(sp.Rational(k).p)/arb(sp.Rational(k).q)*nu**(a+1) for a, k in enumerate(chi_bound.KAPPA[1]))
def make(c):
    c = arb(c); Ml = int(float(c.mid())/2) + 120; K2 = Ml + 60
    D = [arb(2*i+1)*(2*i+2) + c*c*(2*arb(2*i+1)*(2*i+2)-1)/((4*i+5)*(4*i+1)) for i in range(K2+1)]
    O = [c*c*(arb(2*i+2))*(2*i+3)/((4*i+5)*((arb(4*i)+3)*(arb(4*i)+7)).sqrt()) for i in range(K2+1)]
    def sturm(mu):
        neg = 0; p = D[0]-mu
        for i in range(K2):
            if p < 0: neg += 1
            elif not (p > 0): return None
            p = D[i+1]-mu - O[i]*O[i]/p
        k = arb(2*(K2+1)+1)
        if not (p > O[K2]) or not (k*(k+1) - c*c/((2*k-1)**2-4) > mu): raise RuntimeError("tail")
        return neg
    return sturm
print("certified Sturm enclosures (odd sector):   c  |  c^8 (chi_1/c - X7)  [lo, hi]")
for c in (40, 60, 81.68, 125.66, 188.5, 300, 1000):
    st = make(c); x7 = X7(c)*c; lo, hi = x7-1, x7+1
    assert st(lo) == 0 and st(hi) == 1
    for _ in range(110):
        m = (lo+hi)/2; s = st(m)
        if s is None: break
        if s <= 0: lo = m
        else: hi = m
    a = (lo/c - X7(c))*arb(c)**8; b = (hi/c - X7(c))*arb(c)**8
    print(f"  {c:8.2f} | [{float(a.lower()):+.6e}, {float(b.upper()):+.6e}]", flush=True)
