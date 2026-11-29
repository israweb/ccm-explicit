# Zero-side check of the exact explicit formula (formal_trace.md, Lemma EF) and of the tail bound (Lemma T):
#   e^{t/2} R_1(e^t) - kappa_7 e^{-t/2} - e^{t/2} h(e^{-t}) = J_zeta(t) - J_chi(t)    (all zeros)
# with sums truncated at |gamma| <= T' (T' in [c-0.45, c], c = 2 pi lambda^2), residual vs bound
#   cosh(t/2) [tail_zeta(T') + tail_chi(T',7)].   Also the filter Phi^sharp_2 (kernel k_1 = e^{-|u|}/2).
# Usage: python3 tr_zero_side.py lam2 [lam2 ...]
import sys, json, math, numpy as np, mpmath as mp
from flint import acb
sys.path.insert(0, '.'); import tr_lib as TL
mp.mp.dps = 30
chi = [0, 1, 1, -1, 1, -1, -1]
l1 = mp.dirichlet(1, chi, 1)/mp.dirichlet(1, chi); l0 = mp.dirichlet(0, chi, 1)/mp.dirichlet(0, chi)
a_const = float(l1 - mp.euler - 1); kappa = float(mp.log(2*mp.pi) - l0)
X = int(math.exp(16.3)) + 2
sp = np.ones(X + 1, bool); sp[:2] = False
for p in range(2, int(X**.5) + 1):
    if sp[p]: sp[p*p::p] = False
lam = np.zeros(X + 1)
for p in np.nonzero(sp)[0]:
    q = int(p); lp = math.log(p)
    while q <= X: lam[q] = lp; q *= int(p)
n = np.arange(X + 1); cv = np.array(chi, float)[n % 7]
w = lam*(1 - cv); cw = np.cumsum(w); cwn = np.cumsum(w/np.maximum(n, 1)); del lam, sp, cv, n
def R1(x):
    k = int(math.floor(x)); return cwn[k] - cw[k]/x - math.log(x) - a_const
def D1_arith(t):     # = J_zeta - J_chi (all zeros), t > 0
    return math.exp(t/2)*R1(math.exp(t)) - kappa*math.exp(-t/2) - math.exp(t/2)*TL.h_triv(math.exp(-t))
# zeros
gL = json.load(open('./pt_Lzeros.json'))
for f in ('tr_Lz_a.json', 'tr_Lz_b.json'):
    try: gL += [g for g in json.load(open(f)) if g > max(gL) + 1e-6]
    except Exception: pass
gL = np.array(sorted(gL))
Tmax = float(sys.argv[-1])*2*math.pi + 1
NZ = int(Tmax/(2*math.pi)*math.log(Tmax/(2*math.pi*math.e)) + 60)
gz = np.array([float(z.imag) for z in acb.zeta_zeros(1, NZ)])
print(f"kappa_7 = {kappa:.14f}, a = {a_const:.14f}; zeta zeros: {len(gz)} (to {gz[-1]:.1f}); L zeros: {len(gL)} (to {gL[-1]:.1f})")
def pickT(c, *zs):
    best = None
    for T in np.linspace(c - 0.45, c, 451):
        dd = min(np.min(np.abs(z - T)) for z in zs)
        if best is None or dd > best[1]: best = (T, dd)
    return best
def J(g, t, m=1):    # both signs, real zeros (all computed zeros are on the line)
    return 2*np.sum(np.cos(g*t)*TL.Phi(g, m))
for lam2 in map(float, sys.argv[1:]):
    c = 2*math.pi*lam2
    if gL[-1] < c or gz[-1] < c: print('not enough zeros for', lam2); continue
    T, dd = pickT(c, gz, gL)
    gzT = gz[gz <= T]; gLT = gL[gL <= T]
    Nz_chk = (len(gzT), TL.Nz_up(T) - 2*TL.Qz(T), TL.Nz_up(T)); Nc_chk = (2*len(gLT), TL.Nc_up(T, 7) - 2*TL.Qc(T, 7), TL.Nc_up(T, 7))
    print(f"\n=== lambda^2 = {lam2:g}: c = {c:.3f}, T' = {T:.3f} (gap to nearest zero {dd:.3f}); "
          f"N_zeta = {Nz_chk[0]} in [{Nz_chk[1]:.0f}, {Nz_chk[2]:.0f}], N_chi = {Nc_chk[0]} in [{Nc_chk[1]:.0f}, {Nc_chk[2]:.0f}]")
    tb = TL.tail_zeta(T) + TL.tail_chi(T, 7)
    print(f"  m=1: tail_zeta(T') = {TL.tail_zeta(T):.3e}, tail_chi(T') = {TL.tail_chi(T,7):.3e}")
    print("   t    D_trunc(zeros)   D1_arith(primes)   residual     bound cosh(t/2)*tails   ratio   resid_without_h")
    for t in [1, 2, 3, 4, 6, 8, 10, 12, 14, 16]:
        Dt = J(gzT, t) - J(gLT, t); Da = D1_arith(t); res = Da - Dt; bd = math.cosh(t/2)*tb
        noh = res + math.exp(t/2)*TL.h_triv(math.exp(-t))
        print(f"  {t:3d}  {Dt:+.10f}  {Da:+.10f}  {res:+.3e}   {bd:.3e}   {abs(res)/bd:.3f}   {noh:+.3e}")
    # filter Phi^sharp_2: D^sharp(t) = int k_1(u) D1(t-u) du, k_1 = e^{-|u|}/2, D1 even
    tb2 = TL.tail_zeta(T, 2) + TL.tail_chi(T, 7, 2)
    print(f"  m=2 (Phi^sharp_2): tails {tb2:.3e};  t  D^sharp_trunc  D^sharp_arith  residual  bound")
    us = np.linspace(-12, 12, 24001); du = us[1] - us[0]
    for t in [2, 3, 4]:
        vals = []
        for u in us:
            s = abs(t - u)
            vals.append(D1_arith(s) if s > 1e-9 else D1_arith(1e-9))
        vals = np.array(vals); k = 0.5*np.exp(-np.abs(us))
        Da = float(np.sum(k*vals)*du)   # trapezoid-like; truncation |u|>12: < e^{-12} * O(e^{(t+12)/2})?  (D1 bounded on the zero side)
        Dt = J(gzT, t, 2) - J(gLT, t, 2)
        print(f"     {t}  {Dt:+.9f}  {Da:+.9f}  {Da-Dt:+.2e}  {math.cosh(t/2)*tb2:.2e}")
