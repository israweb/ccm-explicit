# Perturbation series for the weight W to order 4 (Rayleigh-Schroedinger recursion in the Hermite basis, exact arithmetic).
#   H = H0 + eps V, eps = 1/lam2;  W = (2/sqrt3) [1 + w1 eps + w2 eps^2 + w3 eps^3 + w4 eps^4 + ...],  w_j polynomials in u = s(1-s)
import sympy as sp, time, sys
t0 = time.time(); ORD = int(sys.argv[1]) if len(sys.argv) > 1 else 4
x, s, e, uu = sp.symbols('x s epsilon u'); pi = sp.pi
NB = 4 + 4*ORD + 4                      # highest Hermite index needed
N = list(range(0, NB+1, 2)); idx = {n: i for i, n in enumerate(N)}
def phi(n):
    f = sp.hermite(n, sp.sqrt(2*pi)*x)*sp.exp(-pi*x**2)
    return sp.expand(f/sp.sqrt(sp.integrate(sp.expand(f**2), (x, -sp.oo, sp.oo))))
ph = {n: phi(n) for n in N}; E0 = {n: 2*pi*(2*n+1) for n in N}
Vm = sp.zeros(len(N), len(N))
for n in N:
    Vf = sp.diff(x**2*sp.diff(ph[n], x), x)
    for m in N:
        if abs(m-n) <= 4: Vm[idx[m], idx[n]] = sp.nsimplify(sp.simplify(sp.integrate(sp.expand(ph[m]*Vf), (x, -sp.oo, sp.oo))))
print("V matrix:", round(time.time()-t0), "s", flush=True)
def series(n0):
    i0 = idx[n0]; psi = [sp.zeros(len(N), 1) for _ in range(ORD+1)]; psi[0][i0] = 1; En = [E0[n0]] + [0]*ORD
    for k in range(1, ORD+1):
        rhs = -Vm*psi[k-1] + sum((En[j]*psi[k-j] for j in range(1, k)), sp.zeros(len(N), 1))
        En[k] = sp.simplify((Vm*psi[k-1])[i0])
        rhs = rhs + En[k]*psi[0]
        for m in N:
            if m == n0: continue
            psi[k][idx[m]] = sp.simplify(rhs[idx[m]]/(E0[m]-E0[n0]))
    vec = sum((e**k*psi[k] for k in range(ORD+1)), sp.zeros(len(N), 1))
    nrm2 = sp.expand(sum(v**2 for v in vec))
    inv = sp.series(1/sp.sqrt(nrm2), e, 0, ORD+1).removeO()
    return [sp.expand(sp.series(sp.expand(v*inv), e, 0, ORD+1).removeO()) for v in vec]
c0 = series(0); c4 = series(4); print("series:", round(time.time()-t0), "s", flush=True)
Iint = {n: sp.simplify(sp.integrate(ph[n], (x, -sp.oo, sp.oo))) for n in N}
def mell(n):                             # Mellin of phi_n divided by (1/2) pi^{-s/2} Gamma(s/2): polynomial in s
    P = sp.Poly(sp.expand(sp.simplify(ph[n]*sp.exp(pi*x**2))), x); Q = 0
    for (k2,), coef in P.terms():
        k = k2//2; Q += coef*pi**(-k)*sp.prod([(s/2+i) for i in range(k)])
    return sp.expand(Q)
Mq = {n: mell(n) for n in N}
I0 = sum(c0[idx[n]]*Iint[n] for n in N); I4 = sum(c4[idx[n]]*Iint[n] for n in N)
Qh = sp.expand(sum((I0*c4[idx[n]] - I4*c0[idx[n]])*Mq[n] for n in N))
Qh = sp.expand(sp.series(Qh, e, 0, ORD+1).removeO())
q, r = sp.div(sp.Poly(Qh, s), sp.Poly(s*(s-1), s))
print("remainder:", sp.simplify(r.as_expr()), flush=True)
Wp = sp.Poly(sp.expand(q.as_expr()), e); W0 = sp.simplify(Wp.coeff_monomial(1)); print("W0 =", W0)
z = sp.symbols('z'); half = sp.Rational(1, 2); ws = []
for j in range(1, ORD+1):
    wj = sp.simplify(Wp.coeff_monomial(e**j)/W0); wz = sp.expand(sp.simplify(wj.subs(s, half+sp.I*z)))
    ws.append(wz); print(f"w{j}(z) =", sp.collect(sp.expand(wz*pi**j), z), f"/ pi^{j}", flush=True)
lnW = sp.series(sp.log(1 + sum(ws[j-1]*e**j for j in range(1, ORD+1))), e, 0, ORD+1).removeO()
for j in range(1, ORD+1):
    print(f"ln W, order {j}:", sp.factor(sp.expand(lnW.coeff(e, j)*pi**j)), f"/ pi^{j}")
for lam2 in (13, 30, 100):
    val = sum(float(ws[j-1].subs(z, 0))/lam2**j for j in range(1, ORD+1)); parts = [float(ws[j-1].subs(z, 0))/lam2**j for j in range(1, ORD+1)]
    print(f"lam2={lam2}: W(0)/(2/sqrt3) - 1 by orders: {['%.3e' % p for p in parts]}; sum = {val:.10f}")
print("total", round(time.time()-t0), "s")
