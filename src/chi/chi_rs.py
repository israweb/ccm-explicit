# Rayleigh-Schroedinger quasimode for prolate operator in t = sqrt(c) y:
#   L/c = H + nu*B,  H = -d^2+t^2,  B u = (t^2 u')',  nu = 1/c,  on |t| <= sqrt(c).
# Functions: p(t) e^{-t^2/2}. Exact rational arithmetic (sympy).
import sympy as sp, pickle, sys
t, nu = sp.symbols('t nu')
def Hop(p): return sp.expand(-sp.diff(p,t,2) + 2*t*sp.diff(p,t) + p)
def Bop(p):
    q = t**2*sp.diff(p,t) - t**3*p
    return sp.expand(sp.diff(q,t) - t*q)
def mom(m):  # int_R t^(2m) e^{-t^2} / sqrt(pi)
    return sp.Rational(sp.factorial2(2*m-1), 2**m) if m>0 else sp.Integer(1)
def ip(p,q):  # <p e, q e>_R / sqrt(pi)
    P = sp.Poly(sp.expand(p*q), t); s = 0
    for (k,), a in P.terms():
        if k%2==0: s += a*mom(k//2)
    return sp.nsimplify(s)
def herm(n):
    return sp.expand(sp.hermite(n, t))
def solve_H(rhs, phi, n):   # (H-(2n+1)) p = rhs, <p,phi>=0, p even poly
    d = sp.Poly(rhs, t).degree()
    cs = sp.symbols('a0:%d'%(d+1)); p = sum(cs[k]*t**k for k in range(0,d+1,2))
    eqs = sp.Poly(sp.expand(Hop(p)-(2*n+1)*p-rhs), t).all_coeffs() + [ip(p,phi)]
    sol = sp.solve(eqs, [cs[k] for k in range(0,d+1,2)], dict=True)
    assert len(sol)==1; return sp.expand(p.subs(sol[0]))
def rs(n, K):
    phi = herm(n); u = [phi]; X = [sp.Integer(2*n+1)]; nphi = ip(phi,phi)
    for a in range(1, 2*K+2):
        if a <= K+1:
            Xa = ip(Bop(u[a-1]), phi)/nphi
        X.append(Xa) if a<=K+1 else None
        if a <= K:
            rhs = -Bop(u[a-1]) + sum(X[j]*u[a-j] for j in range(1,a+1))
            u.append(solve_H(rhs, phi, n))
    return phi, u, X
if __name__ == "__main__":
    for n in (0,4):
        phi,u,X = rs(n, 3)
        print(n, [-x for x in X[1:]])
