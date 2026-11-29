"""Certified (arb) upper bounds for 1-lambda_n(c), n=0,1,4, via min-max with polynomial trial functions.
Normalized setting: time [-1,1], fhat(w)=int f e^{-iwt}dt, band |w|<=c.
lambda_n = n-th eigenvalue (decreasing) of time-band limiting; parity of eigenfunction = parity of n.
 1-lambda_0 <= delta(f) any f;  1-lambda_1 <= delta(f) any odd f;  1-lambda_4 <= max_{f in V} delta(f), V any 3-dim even space.
 delta(f) = (1/2pi) int_{|w|>c} |fhat|^2 / ||f||^2.
Trial polynomials = numerically computed prolates (Legendre expansion), coefficients then FIXED (exact binary midpoints)."""
import sys, math
import numpy as np
import mpmath as mp
from flint import arb, acb, ctx, arb_mat
def block(c, par, M):
    ks = [2*i+par for i in range(M)]
    d = [k*(k+1) + c*c*(2*k*(k+1)-1)/mp.mpf((2*k+3)*(2*k-1)) for k in ks]
    o = [c*c*(k+1)*(k+2)/((2*k+3)*mp.sqrt(mp.mpf((2*k+1)*(2*k+5)))) for k in ks[:-1]]
    return ks, d, o
def eigvec(c, n, dps):
    mp.mp.dps = dps; c = mp.mpf(c); par = n % 2
    M = int(0.75*float(c)) + 80
    ks, d, o = block(c, par, M)
    A = np.diag([float(x) for x in d]) + np.diag([float(x) for x in o], 1) + np.diag([float(x) for x in o], -1)
    ev = np.sort(np.linalg.eigvalsh(A)); sig = mp.mpf(ev[n//2]) + mp.mpf('1e-9')
    x = [mp.mpf(1)]*M
    for it in range(8):
        # solve (A - sig I) y = x, tridiagonal Thomas
        a = [d[i]-sig for i in range(M)]; cp = [mp.mpf(0)]*M; dp = [mp.mpf(0)]*M
        cp[0] = o[0]/a[0]; dp[0] = x[0]/a[0]
        for i in range(1, M):
            den = a[i] - o[i-1]*cp[i-1]
            cp[i] = o[i]/den if i < M-1 else 0
            dp[i] = (x[i] - o[i-1]*dp[i-1])/den
        y = [mp.mpf(0)]*M; y[-1] = dp[-1]
        for i in range(M-2, -1, -1): y[i] = dp[i] - cp[i]*y[i+1]
        nr = mp.sqrt(sum(v*v for v in y)); x = [v/nr for v in y]
        if it >= 1:
            Ax_ = [d[i]*x[i] + (o[i]*x[i+1] if i < M-1 else 0) + (o[i-1]*x[i-1] if i > 0 else 0) for i in range(M)]
            sig = sum(x[i]*Ax_[i] for i in range(M)) + mp.mpf(10)**(-dps//2)
    # Rayleigh quotient chi
    Ax = [d[i]*x[i] + (o[i]*x[i+1] if i < M-1 else 0) + (o[i-1]*x[i-1] if i > 0 else 0) for i in range(M)]
    chi = sum(x[i]*Ax[i] for i in range(M))
    res = mp.sqrt(sum((Ax[i]-chi*x[i])**2 for i in range(M)))
    assert abs(x[-1]) < mp.exp(-mp.mpf(1.3)*c)*mp.mpf(10)**-20, ("truncation", x[-1])
    return ks, x, chi, res
def to_arb_exact(v):  # exact binary rational near v
    return arb(mp.nstr(v, mp.mp.dps, min_fixed=-mp.inf, max_fixed=mp.inf) if False else str(v)).mid()
def trial_coeffs(ks, x):
    # f = sum alpha_k P_k ; alpha_k = x_k sqrt(k+1/2), rounded to exact binary (at working precision!)
    ctx.prec = int(mp.mp.prec) + 64
    return [arb(mp.nstr(x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2), mp.mp.dps)).mid() for i in range(len(ks))]
def derivs_at_1(ks, al, K):
    # a_j = f^{(j)}(1) = sum_k alpha_k (k+j)!/(2^j j! (k-j)!)
    a = []
    for j in range(K+1):
        s = arb(0)
        for k, alk in zip(ks, al):
            if k >= j:
                s += alk * arb(math.factorial(k+j)) / (arb(2)**j * math.factorial(j) * math.factorial(k-j))
        a.append(s)
    return a
def defect_matrix(c, trials, par, prec):
    """trials: list of (ks, alpha). returns (O, Gram) as arb matrices; O_ij = (1/2pi) int_{|w|>c} fhat_i conj fhat_j."""
    ctx.prec = prec
    cA = arb(c); sig = 1 if par == 0 else -1
    K = max(max(ks) for ks, _ in trials)
    A = [derivs_at_1(ks, al, K) for ks, al in trials]
    mmax = 2*K + 2
    # F_m = int_c^inf e^{-2iw} w^{-m} dw, m=1..mmax ; F_{m+1} = (e^{-2ic} c^{-m} - 2i F_m)/m
    e2 = acb(0, -2*cA).exp(); F = [None, acb(0, 2*cA).expint(1)]
    cm = arb(1)/cA
    for m in range(1, mmax):
        F.append((e2*cm - acb(0, 2)*F[m])/m); cm = cm/cA
    ipow = [acb(1), acb(0, -1), acb(-1), acb(0, 1)]   # i^{-m} for m mod 4
    nT = len(trials); O = arb_mat(nT, nT); G = arb_mat(nT, nT)
    cpow = [arb(1)]
    for m in range(1, mmax+2): cpow.append(cpow[-1]/cA)
    for i in range(nT):
        for j in range(i, nT):
            ai, aj = A[i], A[j]
            t1 = arb(0)   # int Re(B_i conj B_j) = sum_{p,q} a_p a_q Re(i^{q-p}) c^{1-m}/(m-1), m=p+q+2
            S = [arb(0)]*(mmax+1)
            for p in range(K+1):
                if ai[p] == 0: continue
                for q in range(K+1):
                    prod = ai[p]*aj[q]; m = p+q+2
                    S[m] += prod
                    if (q-p) % 2 == 0:
                        sgn = 1 if ((q-p)//2) % 2 == 0 else -1
                        t1 += sgn*prod*cpow[m-1]/(m-1)
            t2 = acb(0)
            for m in range(2, mmax+1):
                t2 += ipow[m % 4]*S[m]*F[m]
            O[i, j] = O[j, i] = (2/arb.pi())*(t1 + sig*t2.real)
            ksi, ali = trials[i]; ksj, alj = trials[j]
            dj = dict(zip(ksj, alj))
            G[i, j] = G[j, i] = sum((ali[t]*dj.get(ksi[t], arb(0))*2/(2*ksi[t]+1) for t in range(len(ksi))), arb(0))
    return O, G
