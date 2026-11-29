# g2_amp.py -- explicit WKB amplitudes A_1..A_J of (2.1) in the uniformising variable u = w + sqrt(1+w^2) = e^{asinh w}
#   w = (u-1/u)/2, q = (u+1/u)/2, r_+ = e^{Phi'} = 1/u, d/dw = 2u^2/(u^2+1) d/du.  X = chi/c is a free parameter (exact X).
# Output: A_j'(u) rational; A_j(u) = rational + logs; orders at u = oo (w -> oo) and Laurent data at u = 1 (w -> 0).
import sympy as sp, pickle, sys
u, X, nu = sp.symbols('u X nu')
J = int(sys.argv[1]) if len(sys.argv) > 1 else 3   # stored log: J=3 (J=4 needs > 7 GB with sympy.series)
w = (u - 1/u)/2; q = (u + 1/u)/2
Dw = lambda f: sp.cancel(2*u**2/(u**2+1)*sp.diff(f, u))
# derivatives of Phi: Phi' = -ln u (kept symbolic: enters only via r = 1/u), Phi^(k), k>=2 rational
Phid = {2: sp.cancel(-1/q)}
for k in range(3, J+3): Phid[k] = Dw(Phid[k-1])
Ad = {}          # Ad[(j,k)] = A_j^{(k)}, k>=1
Aps = [sp.Symbol(f'Ap{j}') for j in range(J+1)]
def build_E(jmax, unknown_j):
    # D_pm up to nu^jmax, with A_unknown' symbolic
    def Dpm(sg):
        tot = 0
        for k in range(2, jmax+2):        # (Phi(w+sg nu)-Phi(w))/nu - sg*Phi' = sum_{k>=2} sg^k nu^{k-1} Phi^(k)/k!
            tot += sg**k*nu**(k-1)*Phid[k]/sp.factorial(k)
        for j in range(1, jmax+1):        # nu^{j-1}(A_j(w+sg nu)-A_j(w)) = sum_k sg^k nu^{j-1+k} A_j^(k)/k!
            for k in range(1, jmax+2-j):
                if j < unknown_j: d = Ad[(j, k)]
                elif j == unknown_j and k == 1: d = Aps[j]
                else: continue
                tot += sg**k*nu**(j-1+k)*d/sp.factorial(k)
        return tot
    Ep = sp.series(sp.exp(Dpm(1)), nu, 0, jmax+1).removeO()
    Em = sp.series(sp.exp(Dpm(-1)), nu, 0, jmax+1).removeO()
    E = w*(1/u)*Ep + 2*w**2 - nu*w - nu*X/2 - (w - nu/2)*u*Em
    return sp.expand(E)
res = {}
for j in range(1, J+1):
    E = build_E(j, j)
    Ej = sp.together(E.coeff(nu, j))
    sol = sp.solve(Ej, Aps[j])[0]
    sol = sp.factor(sp.cancel(sol))
    Ad[(j, 1)] = sol
    for k in range(2, J+2-j+1): Ad[(j, k)] = Dw(Ad[(j, k-1)])
    # integrate: A_j = int A_j' dw = int A_j'(u) dw/du du
    if j <= 3:
        integrand = sp.apart(sp.cancel(sol*(u**2+1)/(2*u**2)), u)
        Aj = sp.integrate(integrand, u)
        if j >= 2: Aj = sp.simplify(Aj - sp.limit(Aj, u, sp.oo))
    else: Aj = None
    res[j] = dict(Ap=sol, A=Aj)
    # order at infinity of A_j' in 1/u, and of A_j
    t = sp.Symbol('t')
    nn, dd = sp.fraction(sp.cancel(sol))
    ordp = sp.Poly(dd, u).degree() - sp.Poly(nn, u).degree()
    lead = sp.factor(sp.Poly(nn, u).LC()/sp.Poly(dd, u).LC())
    print(f"j={j}: A_j'(u) = {sol if j<=3 else '(long)'}")
    print(f"      order of A_j' at u=oo (in 1/u): {ordp}   [G2 claim: >= {j if j>=2 else 1}]   leading coeff: {lead}")
    if j <= 3: print(f"      A_j(u) = {Aj}")
    # Laurent of A_j' at w=0 (u = 1+...): in variable w via u = w+sqrt(1+w^2)
    ww = sp.Symbol('w')
    lw = sp.series(sol.subs(u, ww + sp.sqrt(1+ww**2)), ww, 0, 1).removeO()
    print(f"      A_j' at w->0: {sp.collect(sp.expand(lw), ww)}")
    sys.stdout.flush()
pickle.dump({j: (str(res[j]['Ap']), str(res[j]['A'])) for j in res}, open('./g2_amp.pkl', 'wb'))
