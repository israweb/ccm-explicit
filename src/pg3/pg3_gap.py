# pg3_gap.py -- certified gap Delta_1 = min_{m odd, m != 1} |E_m - E^0_1| = 2 pi (X_3 - 3), X_m = chi_m(c)/c,
# for c in [2 pi 13, 2 pi 1000]: arb Sturm counts on the ODD Legendre Jacobi matrix (degrees k = 2i+1, as in pt1_mode),
# tail lemma as in cert2.py (stated there for the Legendre degree k; checked here for odd k in pg3_taillemma),
# grid in c + monotonicity d chi/dc >= 0 (Hellmann-Feynman):  on [a,b], X_3 >= lo_3(a)/b.
import sys, json, math
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from flint import arb, ctx
ctx.prec = 200
def build(c):
    c = arb(c); Ml = int(float(c.mid())/2) + 120; K2 = Ml + 60
    ks = [2*i+1 for i in range(K2+1)]
    D = [arb(k)*(k+1) + c*c*(2*arb(k)*(k+1)-1)/((2*k+3)*(2*k-1)) for k in ks]
    O = [c*c*arb(k+1)*(k+2)/((2*k+3)*(arb((2*k+1)*(2*k+5))).sqrt()) for k in ks]
    return c, K2, D, O
def sturm(c, K2, D, O, mu):
    mu = arb(mu); neg = 0; p = D[0]-mu
    for i in range(K2):
        if p < 0: neg += 1
        elif not (p > 0): return None
        p = D[i+1]-mu - O[i]*O[i]/p
    k = arb(2*(K2+1)+1)                       # Legendre degree of the next index
    if not (p > O[K2]) or not (k*(k+1) - c*c/((2*k-1)**2-4) > mu): raise RuntimeError("tail lemma failed")
    return neg
def encl(cf, j):
    c, K2, D, O = build(cf)
    d = np.array([float(x.mid()) for x in D]); o = np.array([float(x.mid()) for x in O[:-1]])
    g = float(eigvalsh_tridiagonal(d, o, select='i', select_range=(j, j))[0]); w = 1e-6*max(1.0, g)
    while True:
        lo, hi = g-w, g+w
        sl, sh = sturm(c, K2, D, O, lo), sturm(c, K2, D, O, hi)
        if sl is not None and sh is not None and sl <= j and sh >= j+1: break
        w *= 10
    while hi-lo > 1e-8*max(1.0, g):
        mid = 0.5*(lo+hi); sv = sturm(c, K2, D, O, mid)
        if sv is None: break
        if sv <= j: lo = mid
        else: hi = mid
    return lo, hi
def taillemma_check():
    # a(k) := [D_k - O_{k-2,k} - O_{k,k+2} - k(k+1)]/c^2 >= -1/((2k-1)^2-4)  for the Legendre degree k (any parity)
    import mpmath as mp; mp.mp.dps = 40
    def a(k):
        k = mp.mpf(k)
        return ((2*k*(k+1)-1)/((2*k+3)*(2*k-1)) - (k-1)*k/((2*k-1)*mp.sqrt((2*k-3)*(2*k+1)))
                - (k+1)*(k+2)/((2*k+3)*mp.sqrt((2*k+1)*(2*k+5))) + 1/((2*k-1)**2-4))
    worst = min(a(k)*k**2 for k in list(range(3, 20001)) + [10**j for j in range(5, 13)])
    return worst
if __name__ == "__main__":
    print("tail lemma: min_k k^2 [a(k) + 1/((2k-1)^2-4)] over k = 3..2e4, 1e5..1e12 =", taillemma_check())
    r = float(sys.argv[1]) if len(sys.argv) > 1 else 1.02
    a0, b0 = 81.6, 6284.0
    N = math.ceil(math.log(b0/a0)/math.log(r)); grid = [a0*(b0/a0)**(i/N) for i in range(N+1)]
    lo3 = []; hi1 = []
    for i, cf in enumerate(grid):
        lo3.append(encl(cf, 1)[0]); hi1.append(encl(cf, 0)[1])
    cells = []
    for i in range(N):
        a, b = grid[i], grid[i+1]
        X3 = arb(lo3[i])/arb(b); X1 = arb(hi1[i+1])/arb(a)
        D1 = 2*math.pi*float((X3 - 3).lower())
        cells.append(dict(a=a, b=b, D1=D1, X1up=float(X1.upper()), X3lo=float(X3.lower())))
    print(f"cells: {N} (ratio {r});  min certified Delta_1 = {min(c['D1'] for c in cells):.4f}  (8 pi = {8*math.pi:.4f})")
    for lo, hi in ((13, 20), (20, 30), (30, 100), (100, 1000.1)):
        S = [c for c in cells if lo <= c['b']/(2*math.pi) and c['a']/(2*math.pi) < hi]
        print(f"  lam^2 in [{lo},{hi}): Delta_1 >= {min(c['D1'] for c in S):.4f}")
    json.dump(cells, open('./pg3_gap.json', 'w'))
