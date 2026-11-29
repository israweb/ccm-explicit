# pt1_mid.py -- middle zone for the ODD mode n=1 (partner): exact Hermite-based inner approximant (exact rationals).
# Odd normalised recurrence / c:  (s+1) Y(s+2) + (nu s(s-1) - X) Y(s) - (s-2) Y(s-2) = 0,  X = 3 - sum_a kappa_a nu^a.
# Q_0 = P_1 = 1 (Hermite limit is EXACTLY constant: Wt_1^inf = 2^{1/4} sqrt(pi)); normalisation [s^0]Q_a = 0 (a>=1).
# Y_K = exp(sum_{a<=K} nu^a L_a(s)), L_a polynomials (P_1 = 1 => no denominators at all).
# Checks: kappa_a (eigenvalue asymptotics chi_1/c), deg L_a <= a+1 (=> holomorphy in (p,eta)=(nu s, 1/s)), exact defect.
import sys, pickle, random
from fractions import Fraction as F
K = int(sys.argv[1]) if len(sys.argv) > 1 else 7
def trim(r):
    while len(r) > 1 and r[-1] == 0: r.pop()
    return r
def padd(a, b):
    n = max(len(a), len(b)); r = [F(0)]*n
    for i, x in enumerate(a): r[i] += x
    for i, x in enumerate(b): r[i] += x
    return trim(r)
def pmul(a, b):
    r = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] += x*y
    return trim(r)
def psc(a, k): return trim([k*x for x in a])
def pshift(a, h):
    r = [F(0)]; base = [F(1)]
    for x in a: r = padd(r, psc(base, x)); base = pmul(base, [F(h), F(1)])
    return r
def pval(a, x):
    r = F(0)
    for co in reversed(a): r = r*x + co
    return r
def L0(Q):  # (s+1)Q(s+2) - 3Q(s) - (s-2)Q(s-2)
    return padd(padd(pmul([F(1), F(1)], pshift(Q, 2)), psc(Q, -3)), psc(pmul([F(-2), F(1)], pshift(Q, -2)), -1))
P = [F(1)]; assert all(x == 0 for x in L0(P))
Q = [P]; kap = [F(0)]
for a in range(1, K+1):
    rhs = pmul([F(0), F(-1), F(1)], Q[a-1])
    for i in range(1, a): rhs = padd(rhs, psc(Q[a-i], kap[i]))
    target = psc(rhs, -1); target0 = target[:]
    D = 2*a; q = [F(0)]*(D+1); ka = None
    for dg in range(D, -1, -1):
        cur = padd(target, psc(L0(q), -1)); cd = cur[dg] if dg < len(cur) else F(0)
        if dg == 0: ka = cd; target = padd(target, psc(P, -ka))
        else: q[dg] = cd/(4*dg)
    res = padd(padd(L0(q), psc(P, ka)), psc(target0, -1)); assert all(x == 0 for x in res)
    Q.append(trim(q)); kap.append(ka)
# log coefficients (P = 1):  a N_a = a Q_a - sum_{j<a} j N_j Q_{a-j}
N = [None]
for a in range(1, K+1):
    acc = psc(Q[a], a)
    for j in range(1, a): acc = padd(acc, psc(pmul(N[j], Q[a-j]), -j))
    N.append(psc(acc, F(1, a)))
print("kappa_a (n=1):", [str(k) for k in kap[1:]])
for a in range(1, K+1):
    dg = len(N[a])-1
    print(f"  a={a}: deg L_a = {dg} (<= a+1: {dg <= a+1}); coeffs high->low: {[str(x) for x in N[a][::-1][:4]]}")
pickle.dump(dict(P=P, kap=kap, N=N, Q=Q), open('./pt1_mid.pkl', 'wb'))
def ser_mul(a, b, o):
    r = [F(0)]*(o+1)
    for i, x in enumerate(a):
        if x:
            for j in range(0, o+1-i): r[i+j] += x*b[j]
    return r
def ser_exp(dd, o):
    r = [F(1)]+[F(0)]*o; term = r[:]
    for k in range(1, o+1):
        term = [x/k for x in ser_mul(term, dd, o)]; r = [x+y for x, y in zip(r, term)]
    return r
def Rc_series(x, o):
    dp = [F(0)]+[(pval(N[a], x+2)-pval(N[a], x)) if a <= K else F(0) for a in range(1, o+1)]
    dm = [F(0)]+[(pval(N[a], x-2)-pval(N[a], x)) if a <= K else F(0) for a in range(1, o+1)]
    ep, em = ser_exp(dp, o), ser_exp(dm, o)
    r = [(x+1)*ep[j] - (x-2)*em[j] for j in range(o+1)]
    r[0] -= 3; r[1] += x*(x-1)
    for a in range(1, min(K, o)+1): r[a] += kap[a]
    return r
random.seed(1)
pts = [F(random.randint(-400, 400), random.randint(1, 37)) for _ in range(40)] + [F(v) for v in (1, 3, 5, 11, 101)]
ok = True; lead = []
for x in pts:
    r = Rc_series(x, K+1); ok &= all(v == 0 for v in r[:K+1]); lead.append(float(r[K+1]))
print(f"defect nu^j-coefficients vanish exactly for j<={K} at {len(pts)} rational s: {ok}; nu^{K+1} samples {['%.3g' % v for v in lead[:3]]}")
# leading monomials of L_a in (p, eta): L_a = sum_b l_{a,b} s^b ; nu^a s^b = p^a eta^{a-b}
print("p^a-coefficients (nu^a s^a) of L_a, a=1..K:", [str(N[a][a]) if a < len(N[a]) else '0' for a in range(1, K+1)])
print("p^a eta^{-1} coefficients (nu^a s^{a+1}):", [str(N[a][a+1]) if a+1 < len(N[a]) else '0' for a in range(1, K+1)])
