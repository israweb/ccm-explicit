# mid_formal.py -- G1 (middle zone): exact Hermite-based inner approximant (exact rationals, pure python).
# Recurrence (1.2)/c:  s Y(s+2) + (nu*s*(s-1) - X) Y(s) - (s-1) Y(s-2) = 0,   X = chi/c,  nu = 1/c.
# Formal solution Y = sum_a nu^a Q_a(s), Q_0 = P_n,  X = (2n+1) - sum_a kappa_a nu^a  (normalisation [s^{n/2}]Q_a = 0, a>=1).
# Inner approximant  Y_K = P_n * exp(sum_{a<=K} nu^a L_a(s)),  L_a = N_a / P_n^a  (N_a polynomial).
# Checks: (i) kappa_a; (ii) deg(poly part of L_a) <= a+1  [=> joint holomorphy in (p,eta)=(nu*s,1/s)];
# (iii) key coefficients; (iv) exact vanishing of the defect R_c through nu^K at rational points.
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
def pshift(a, h):  # a(s+h)
    r = [F(0)]; base = [F(1)]
    for x in a:
        r = padd(r, psc(base, x)); base = pmul(base, [F(h), F(1)])
    return r
def pval(a, x):
    r = F(0)
    for c in reversed(a): r = r*x + c
    return r
def pdivmod(a, b):
    a = a[:]; q = [F(0)]*max(1, len(a)-len(b)+1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        k = a[-1]/b[-1]; d = len(a)-len(b); q[d] = k
        a = padd(a, psc([F(0)]*d+b, -k))
    return trim(q), a
S = [F(0), F(1)]
def L0(Q, n):  # s Q(s+2) - (2n+1) Q(s) - (s-1) Q(s-2)
    return padd(padd(pmul(S, pshift(Q, 2)), psc(Q, -(2*n+1))), psc(pmul([F(-1), F(1)], pshift(Q, -2)), -1))

def formal(n, K):
    d0 = n//2
    P = [F(1)] if n == 0 else [F(3), F(-4), F(4)]
    assert all(x == 0 for x in L0(P, n))
    Q = [P]; kap = [F(0)]
    for a in range(1, K+1):
        rhs = pmul([F(0), F(-1), F(1)], Q[a-1])                        # s(s-1)Q_{a-1}
        for i in range(1, a): rhs = padd(rhs, psc(Q[a-i], kap[i]))
        target = psc(rhs, -1); target0 = target                          # L0 Q_a + kappa_a P = target
        D = d0 + 2*a; q = [F(0)]*(D+1); ka = None
        for d in range(D, -1, -1):
            cur = padd(target, psc(L0(q, n), -1))
            cd = cur[d] if d < len(cur) else F(0)
            if d == d0:
                ka = cd/P[-1]; target = padd(target, psc(P, -ka))
            else:
                q[d] = cd/(4*d-2*n)
        res = padd(padd(L0(q, n), psc(P, ka)), psc(target0, -1))
        assert all(x == 0 for x in res)                                 # exact solution of order nu^a
        Q.append(trim(q)); kap.append(ka)
    # log coefficients: a N_a = a Q_a P^{a-1} - sum_{j<a} j N_j Q_{a-j} P^{a-1-j}
    Pp = [[F(1)]]
    for a in range(1, K+2): Pp.append(pmul(Pp[-1], P))
    N = [None]
    for a in range(1, K+1):
        acc = psc(pmul(Q[a], Pp[a-1]), a)
        for j in range(1, a): acc = padd(acc, psc(pmul(pmul(N[j], Q[a-j]), Pp[a-1-j]), -j))
        N.append(psc(acc, F(1, a)))
    return P, Q, kap, N, Pp

out = {}
for n in (4, 0):
    P, Q, kap, N, Pp = formal(n, K)
    print(f"=== n={n}: P_n coeffs(low->high)={[str(x) for x in P]}; kappa_a = {[str(x) for x in kap[1:]]}")
    polys = []
    for a in range(1, K+1):
        qq, rr = pdivmod(N[a], Pp[a])
        dg = len(qq)-1; polys.append(qq)
        print(f"  a={a}: deg poly(L_a)={dg} <= a+1: {dg <= a+1};  top coeffs (high->low): {[str(x) for x in qq[::-1][:4]]}")
    co = lambda a, b: (polys[a-1][b] if b < len(polys[a-1]) else F(0))
    print(f"  [nu s^2]={co(1,2)} [nu s]={co(1,1)} [nu^2 s^3]={co(2,3)} [nu^2 s^2]={co(2,2)} [nu^2 s]={co(2,1)} [nu^3 s^4]={co(3,4)} [nu^4 s^5]={co(4,5)} [nu^5 s^6]={co(5,6)} [nu^6 s^7]={co(6,7)} [nu^7 s^8]={co(7,8)}")
    out[n] = dict(P=P, kap=kap, N=N, Pp=Pp, polys=polys)
pickle.dump({n: dict(P=d['P'], kap=d['kap'], N=d['N'], polys=d['polys']) for n, d in out.items()},
            open('./mid_formal.pkl', 'wb'))

# ---- exact defect check: truncated power series in nu with Fraction coefficients ----
def ser_mul(a, b, o):
    r = [F(0)]*(o+1)
    for i, x in enumerate(a):
        if x:
            for j in range(0, o+1-i): r[i+j] += x*b[j]
    return r
def ser_exp(d, o):  # d[0] = 0
    r = [F(1)]+[F(0)]*o; term = r[:]
    for k in range(1, o+1):
        term = [x/k for x in ser_mul(term, d, o)]; r = [x+y for x, y in zip(r, term)]
    return r
def Lval(n, a, x):
    d = out[n]; return pval(d['N'][a], x)/pval(d['Pp'][a], x)
def Rc_series(n, x, o):
    d = out[n]; P = d['P']
    dp = [F(0)]+[(Lval(n, a, x+2)-Lval(n, a, x)) if a <= K else F(0) for a in range(1, o+1)]
    dm = [F(0)]+[(Lval(n, a, x-2)-Lval(n, a, x)) if a <= K else F(0) for a in range(1, o+1)]
    ep, em = ser_exp(dp, o), ser_exp(dm, o)
    rp = pval(P, x+2)/pval(P, x); rm = pval(P, x-2)/pval(P, x)
    r = [x*rp*ep[j] - (x-1)*rm*em[j] for j in range(o+1)]
    r[0] -= (2*n+1); r[1] += x*(x-1)
    for a in range(1, min(K, o)+1): r[a] += d['kap'][a]
    return r
random.seed(1)
pts = [F(random.randint(-400, 400), random.randint(1, 37)) for _ in range(40)] + [F(v) for v in (1, 3, 5, 11, 101)]
for n in (4, 0):
    ok = True; lead = []
    for x in pts:
        if any(pval(out[n]['P'], x+h) == 0 for h in (-2, 0, 2)): continue
        r = Rc_series(n, x, K+1)
        ok &= all(v == 0 for v in r[:K+1]); lead.append(float(r[K+1]))
    print(f"n={n}: R_c nu^j-coefficients vanish exactly for all j<={K} at {len(pts)} rational s: {ok}; nu^{K+1} samples {['%.3g' % v for v in lead[:3]]}")
