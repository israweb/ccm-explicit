# cov_outer_consts.py -- rigorous (arb) constants for the closed-form outer-segment bound (Lemma O, formal_cover.md):
#  on Omega(beta) = { w : -0.01 <= Re w <= 1.2, |Im w| <= beta }, X in the ball of mode n:
#     K1 = sup |w^3 A1'''|,  K2 = sup |w^2 A2'|,  K3 = sup |w^3 A3'|,
#     kap0 = inf_{Re w >= 0} Re(1/q),  kap1 = sup Re(1/q),  and the check Re(q^-3) > 0 (=> Re(conj(w)/q) <= Re arsinh w).
#  usage: python cov_outer_consts.py beta    (writes cov_outer_consts_<beta>.log)
import sys
sys.path.insert(0, '.')
from flint import arb, acb, ctx
from r12_outer import Q2, P3, _pe, sq1p
ctx.prec = 80
beta = float(sys.argv[1]) if len(sys.argv) > 1 else 0.35
XB = {4: acb(arb(8.9, 0.1)), 0: acb(arb(0.975, 0.025))}

def fw(w, X):
    q = sq1p(w); u = w + q; v = 2*q*u; t = w + w*w/(q + 1); W2 = w*w
    k2 = abs(_pe(Q2, t, X)/(24*v**5))                    # |w^2 A2'|
    k3 = abs(_pe(P3, t, X)/(24*v**8))                    # |w^3 A3'|
    k1 = abs((-16*W2**3 + 12*W2*W2*q*q + 3*W2*W2*q*(w + X) - W2*w*q**3 + W2*X*q**3 + 2*X*q**5 - 2*q**6)/(4*q**6))   # |w^3 A1'''|
    iq = 1/q
    return k1, k2, k3, iq.real, (iq**3).real

def run(n):
    X = XB[n]; out = dict(K1=arb(0), K2=arb(0), K3=arb(0), kap1=arb(0)); kap0 = None; r3min = None
    stack = [(-0.01, 1.2, -beta, beta)]; cells = 0
    while stack:
        a, b, c, d = stack.pop()
        w = acb(arb((a + b)/2, (b - a)/2*1.000001), arb((c + d)/2, (d - c)/2*1.000001))
        k1, k2, k3, rq, r3 = fw(w, X)
        bad = not all(z.is_finite() for z in (k1, k2, k3, rq, r3)) or (b - a) > 0.0101 or (d - c) > 0.0101
        if bad and (b - a) > 1e-4:
            if (b - a) >= (d - c):
                m = (a + b)/2; stack += [(a, m, c, d), (m, b, c, d)]
            else:
                m = (c + d)/2; stack += [(a, b, c, m), (a, b, m, d)]
            continue
        assert all(z.is_finite() for z in (k1, k2, k3, rq, r3)), (a, b, c, d)
        cells += 1
        for key, val in (('K1', k1), ('K2', k2), ('K3', k3), ('kap1', rq)):
            if val.upper() > out[key].upper(): out[key] = arb(val.upper())
        if b > 0:
            lo = arb(rq.lower())
            if kap0 is None or lo < kap0: kap0 = lo
        lo3 = arb(r3.lower())
        if r3min is None or lo3 < r3min: r3min = lo3
    s = (f"OUTC n={n} beta={beta}: K1 <= {float(out['K1'].upper()):.6g}, K2 <= {float(out['K2'].upper()):.6g}, "
         f"K3 <= {float(out['K3'].upper()):.6g}, kap0 >= {float(kap0.lower()):.6g}, kap1 <= {float(out['kap1'].upper()):.6g}, "
         f"min Re q^-3 >= {float(r3min.lower()):.4g}  (cells {cells})")
    return s

if __name__ == '__main__':
    log = open(f'./cov_outer_consts_{beta:g}.log', 'w')
    for n in (4, 0):
        s = run(n); print(s, flush=True); log.write(s + '\n'); log.flush()
