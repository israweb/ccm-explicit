# Quadrature check for the Phi^sharp_2 arithmetic side: D^sharp(t) = int (1/2)e^{-|u|} D1(t-u) du.
# Exact in each interval between consecutive ln n (D1 smooth there) via Gauss-Legendre; truncation |u| > U.
import sys, math, numpy as np
sys.argv = ['x', '238']; exec(open('tr_zero_side.py').read().split('# zeros')[0])
from numpy.polynomial.legendre import leggauss
xg, wg = leggauss(12)
def D1e(s): s = abs(s); return D1_arith(max(s, 1e-12))
def conv(t, U):
    # breakpoints: s = t-u = ln n  ->  u = t - ln n ; plus u = t (s=0 kink), u=0 (kernel kink)
    lo, hi = -U, U
    smax = t + U
    bps = sorted(set([lo, hi, 0.0, t] + [t - math.log(k) for k in range(2, int(math.exp(smax)) + 1) if lo < t - math.log(k) < hi]
                     + [t + math.log(k) for k in range(2, int(math.exp(max(U - t, 0.0))) + 1) if lo < t + math.log(k) < hi]))
    tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        if b - a < 1e-15: continue
        us = (a + b)/2 + (b - a)/2*xg
        tot += (b - a)/2*sum(wi*0.5*math.exp(-abs(u))*D1e(t - u) for u, wi in zip(us, wg))
    return tot
for t in (2, 3):
    for U in (8, 10):
        print(t, U, f"{conv(t, U):+.12f}", flush=True)
