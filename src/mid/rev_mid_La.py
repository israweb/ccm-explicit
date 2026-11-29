# rev_mid_La.py -- print the first log-coefficients L_a = N_a/P_n^a of the middle-zone approximant Y_7^{(n)}
# (definition: Lemma M.1 of formal_W_mid.md; implementation: repo src/mid/mid_formal.py). Exact sympy arithmetic.
import sympy as sp
s, nu = sp.symbols('s nu')
def formal(n, K):
    P = sp.Integer(1) if n == 0 else 4*s**2-4*s+3
    d0 = n//2
    L0 = lambda Q: sp.expand(s*Q.subs(s, s+2) - (2*n+1)*Q - (s-1)*Q.subs(s, s-2))
    Q = [P]; kap = [0]
    for a in range(1, K+1):
        cs = sp.symbols('q0:%d' % (d0+2*a+1)); k = sp.Symbol('k')
        q = sum(cs[d]*s**d for d in range(d0+2*a+1) if d != d0)
        rhs = -(s*(s-1)*Q[a-1] + sum(kap[i]*Q[a-i] for i in range(1, a)))
        eqs = sp.Poly(sp.expand(L0(q) + k*P - rhs), s).all_coeffs()
        sol = sp.solve(eqs, list(c for i, c in enumerate(cs) if i != d0) + [k], dict=True)[0]
        Q.append(sp.expand(q.subs(sol))); kap.append(sol[k])
    Y = sum(nu**a*Q[a] for a in range(K+1))
    ser = sp.series(sp.log(Y/P), nu, 0, K+1).removeO()
    return P, kap, [sp.factor(sp.together(ser.coeff(nu, a))) for a in range(1, K+1)]
for n in (4, 0):
    P, kap, L = formal(n, 3)
    print('n=%d  P_n=%s  kappa=%s' % (n, P, kap[1:]))
    for a, La in enumerate(L, 1):
        print('  L_%d =' % a, sp.latex(La))
