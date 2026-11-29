import sys, time
import mpmath as mp
from flint import arb, ctx, arb_mat
from cert_defect import *
def cert(c, n, prec=None, dps=None):
    if dps is None: dps = int(1.1*c) + 80
    if prec is None: prec = int(4*c*3.33) + 400
    if n in (0, 1):
        ks, x, chi, res = eigvec(c, n, dps); trials = [(ks, trial_coeffs(ks, x))]; chis = [chi]
    else:
        trials = []; chis = []
        for m in (0, 2, 4):
            ks, x, chi, res = eigvec(c, m, dps); trials.append((ks, trial_coeffs(ks, x))); chis.append(chi)
    O, G = defect_matrix(c, trials, n % 2, prec)
    if n in (0, 1):
        bound = O[0, 0]/G[0, 0]
    else:
        # lambda_max(G^{-1}O) <= lambda_max(O)/lambda_min(G); O,G nearly diagonal:
        # Gershgorin: lambda_max(O) <= max_i sum_j |O_ij| ; lambda_min(G) >= min_i (G_ii - sum_{j!=i}|G_ij|)
        rows = [sum((abs(O[i, j]) for j in range(3)), arb(0)) for i in range(3)]
        lo = [G[i, i] - sum((abs(G[i, j]) for j in range(3) if j != i), arb(0)) for i in range(3)]
        bmax = rows[0]
        for r in rows[1:]: bmax = bmax.max(r) if hasattr(bmax, 'max') else (r if r > bmax else bmax)
        gmin = lo[0]
        for r in lo[1:]: gmin = gmin.min(r) if hasattr(gmin, 'min') else (r if r < gmin else gmin)
        bound = bmax/gmin
    return bound, O, G, chis
if __name__ == '__main__':
    for a in sys.argv[1:]:
        c, n = a.split(':'); c = int(c); n = int(n)
        t = time.time(); b, O, G, chis = cert(c, n)
        ub = b.upper() if hasattr(b, 'upper') else b
        e2c = (2*arb(c)).exp()
        fu = 4*arb.pi().sqrt()*arb(8)**n/math.factorial(n)*arb(c)**(n+arb(1)/2)
        print(f"c={c} n={n} chi={[mp.nstr(x,12) for x in chis]} delta_bound={b} e^2c*bound={(b*e2c)} /Fuchs={(b*e2c/fu)} time={time.time()-t:.1f}s", flush=True)
