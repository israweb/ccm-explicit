# Certified gap for chi_{2k}(c), c in [2*pi*13, 2*pi*1000): Sturm bisection (matrix and tail lemma as in cert2.py / chi_num.py),
# grid in c + monotonicity d chi/dc = 2c<y^2> >= 0 (Hellmann-Feynman).  Float eigvalsh only seeds brackets; all claims via arb Sturm counts.
import sys, json, math
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from flint import arb, ctx
ctx.prec = 200
IDX = [0, 2, 4, 6]            # prolate indices (even subspace positions 0..3)
def build(c):
    c = arb(c); Ml = int(float(c.mid())/2) + 120; K2 = Ml + 60
    D = [arb(2*i)*(2*i+1) + c*c*(2*arb(2*i)*(2*i+1)-1)/((4*i+3)*(4*i-1)) for i in range(K2+1)]
    O = [c*c*(arb(2*i)+1)*(2*i+2)/((4*i+3)*((arb(4*i)+1)*(arb(4*i)+5)).sqrt()) for i in range(K2+1)]
    return c, K2, D, O
def sturm(c, K2, D, O, mu):
    mu = arb(mu); neg = 0; p = D[0]-mu
    for i in range(K2):
        if p < 0: neg += 1
        elif not (p > 0): return None
        p = D[i+1]-mu - O[i]*O[i]/p
    k = arb(2*(K2+1))
    if not (p > O[K2]) or not (k*(k+1) - c*c/((2*k-1)**2-4) > mu): raise RuntimeError("tail lemma failed")
    return neg
def encl_all(cf):
    c, K2, D, O = build(cf)
    d = np.array([float(x.mid()) for x in D]); o = np.array([float(x.mid()) for x in O[:-1]])
    ev = eigvalsh_tridiagonal(d, o, select='i', select_range=(0, 3))
    res = {}
    for j, m in enumerate(IDX):
        g = float(ev[j]); w = 1e-6*max(1.0, g)
        while True:
            lo, hi = g-w, g+w
            sl, sh = sturm(c, K2, D, O, lo), sturm(c, K2, D, O, hi)
            if sl is not None and sh is not None and sl <= j and sh >= j+1: break
            w *= 10
        while hi-lo > 1e-7*max(1.0, g):
            mid = 0.5*(lo+hi); s = sturm(c, K2, D, O, mid)
            if s is None: break
            if s <= j: lo = mid
            else: hi = mid
        res[m] = (lo, hi)      # certified: lo <= chi_m(c) < hi
    return res
if __name__ == "__main__":
    r = float(sys.argv[1]) if len(sys.argv) > 1 else 1.02
    a0, b0 = 81.6, 6284.0                     # 2*pi*13 = 81.681..., 2*pi*1000 = 6283.185...
    assert a0 < 2*math.pi*13 and b0 > 2*math.pi*1000
    N = math.ceil(math.log(b0/a0)/math.log(r))
    grid = [a0*(b0/a0)**(i/N) for i in range(N+1)]
    E = []
    for i, cf in enumerate(grid):
        E.append(encl_all(cf)); print(i, N, cf, file=sys.stderr, flush=True)
    # gaps: (n=0): X2-X0 ; (n=4): min(X4-X2, X6-X4);  chi_m(c) nondecreasing in c
    out = {"grid": grid, "N": N, "cells": []}
    worst = {"g0": 1e9, "g4a": 1e9, "g4b": 1e9}
    for i in range(N):
        a, b = grid[i], grid[i+1]
        def gap(mlow, mhigh):   # certified lower bound of (chi_mhigh - chi_mlow)/c on [a,b]
            num = arb(E[i][mhigh][0]) - arb(E[i+1][mlow][1])
            return float((num/arb(b)).lower())
        g0, g4a, g4b = gap(0, 2), gap(2, 4), gap(4, 6)
        out["cells"].append([a, b, g0, g4a, g4b])
        for k, v in (("g0", g0), ("g4a", g4a), ("g4b", g4b)): worst[k] = min(worst[k], v)
    out["worst"] = worst
    out["worst_n0"] = worst["g0"]; out["worst_n4"] = min(worst["g4a"], worst["g4b"])
    json.dump(out, open("./gapc_res_%s.json" % sys.argv[1] if len(sys.argv) > 1 else "./gapc_res.json", "w"))
    print("N =", N, "worst X-gaps:", worst, " Delta/(2pi) >= 2 needed; Delta_n >= 2pi*min =", 2*math.pi*min(worst.values()))
