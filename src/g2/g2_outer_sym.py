# g2_outer_sym.py -- symbolic data for the outer WKB approximant Y^(3) = exp(c Phi + A_1 + nu A_2 + nu^2 A_3) in the variable zeta = 1/u.
#  A_j = Rat_j(u) + lam_j * ln((u-1)/(u+1))  (j = 2, 3), normalised A_j(oo) = 0.
#  B_j(zeta) := w^{j-1} Rat_j(u),  u = 1/zeta,  w = (1-zeta^2)/(2 zeta):  rational in zeta, coefficients polynomial in X.
import sympy as sp, pickle
exec(open('./g2_amp.py').read().split("res = {}")[0].replace("J = int(sys.argv[1]) if len(sys.argv) > 1 else 4", "J = 3"))
res = {}
for j in range(1, 4):
    E = build_E(j, j)
    sol = sp.factor(sp.cancel(sp.solve(sp.together(E.coeff(nu, j)), Aps[j])[0]))
    Ad[(j, 1)] = sol
    for k in range(2, J+2-j+1): Ad[(j, k)] = Dw(Ad[(j, k-1)])
    res[j] = sol
z = sp.Symbol('zeta')
out = {}
L = sp.log(u-1) - sp.log(u+1)
for j in (2, 3):
    integrand = sp.apart(sp.cancel(res[j]*(u**2+1)/(2*u**2)), u)
    Aj = sp.integrate(integrand, u)
    Aj = Aj.replace(sp.log, lambda a: sp.log(sp.factor(sp.simplify(a))))
    Aj = sp.expand(Aj - sp.limit(Aj, u, sp.oo))
    lam = sp.simplify(Aj.coeff(sp.log(u-1)))
    lam2 = sp.simplify(Aj.coeff(sp.log(u+1)))
    assert sp.simplify(lam + lam2) == 0, (lam, lam2)
    Rat = sp.cancel(sp.together(Aj - lam*L))
    assert not Rat.has(sp.log), Rat
    # check: d/dw of A_j equals A_j'
    chk = sp.simplify(Dw(Rat + lam*L) - res[j])
    print(f"j={j}: lambda_j = {sp.factor(lam)};  check A_j' : {chk};  Rat_j(oo) = {sp.limit(Rat, u, sp.oo)}")
    # Rat' = Rat + lam*T_j(zeta), T_j = Taylor part of ln((1-zeta)/(1+zeta)) up to zeta^(2j-3):  A_j = Rat' + lam*Ltilde_j, Ltilde_j = O(zeta^(2j-1))
    Tj = -sum(2*z**(2*i+1)/(2*i+1) for i in range(j-1))
    Bj = sp.cancel((w**(j-1)*Rat).subs(u, 1/z) + (w**(j-1)).subs(u, 1/z)*lam*Tj)
    num, den = sp.fraction(Bj)
    num = sp.Poly(sp.expand(num), z); den = sp.Poly(sp.expand(den), z)
    print(f"   B_j(zeta): deg num {num.degree()}, den = {sp.factor(den.as_expr())}")
    print(f"   B_j(0) = {sp.factor(sp.limit(Bj, z, 0))}, B_j(1) (w=0) = {sp.factor(sp.limit(Bj, z, 1))}")
    # numerator coefficients as polynomials in X (ascending in zeta), denominator rational
    ncoef = [[sp.Rational(c) for c in reversed(sp.Poly(num.coeff_monomial(z**k), X).all_coeffs())] if num.coeff_monomial(z**k) != 0 else [sp.Rational(0)] for k in range(num.degree()+1)]
    dcoef = [sp.Rational(den.coeff_monomial(z**k)) for k in range(den.degree()+1)]
    out[j] = dict(lam=[sp.Rational(c) for c in reversed(sp.Poly(lam, X).all_coeffs())], num=ncoef, den=dcoef, Rat=str(Rat), Aj=str(Aj))
    # Laurent data of A_j at w -> 0 (junction): singular part and constant C_j
    ww = sp.Symbol('w', positive=True)
    Aw = (Rat + lam*L).subs(u, ww + sp.sqrt(1+ww**2))
    ser = sp.series(Aw, ww, 0, 2).removeO()
    print(f"   A_j at w->0: {sp.collect(sp.expand(ser), [sp.log(ww)])}")
    out[j]['w0'] = str(ser)
out['Ap'] = {j: str(res[j]) for j in (1, 2, 3)}
pickle.dump(out, open('./g2_outer_sym.pkl', 'wb'))
