# Fine-grid sup of E for Phi^sharp_2 with lambda_2(t), and the m=1 asymptote check (formal_trace.md §6).
import sys, math, numpy as np
sys.argv = ['x']; src = open('tr_constants.py').read().split('# 3. lambda(t) and sup E')[0]
exec(src.split('# 2. displacement coefficients')[0].split('# 1. sums over zeros')[0]); exec('# 2.' + src.split('# 2. displacement coefficients')[1])
exec(open('tr_constants.py').read().split('# 3. lambda(t) and sup E')[1].split('print("\\n[lambda(t)^2')[0])
cache = {}
def dc(l2, m):
    key = (round(l2, 6), m)
    if key not in cache: cache[key] = disp_coeff(l2, m)
    return cache[key]
for m in (1, 2):
    best = (0, None); 
    for t in np.linspace(0, 60, 1201):
        l2 = lam2_of_t(t, m); T = 2*math.pi*l2 - 0.45
        Et = math.cosh(t/2)*(TL.tail_zeta(T, m) + TL.tail_chi(T, 7, m))
        if l2 <= 2e5:
            dz, nz, Az, Bz, dcc, nc, Ac, Bc = dc(l2, m); Ed = math.cosh(t*(0.5 + max(dz, dcc)))*((Az + Ac)*t + Bz + Bc)
        else: Ed = 0.0
        if Et + Ed > best[0]: best = (Et + Ed, t, l2, Et, Ed)
    print(f"m={m}: sup_(t in [0,60]) E_tail+E_disp = {best[0]:.4e} at t={best[1]:.2f}, lam2={best[2]:.4g} (tail {best[3]:.2e}, disp {best[4]:.2e})")
for t in (60, 100, 200, 400):
    y = t + math.log(7) + 4
    print(f"m=1 asymptotic majorant (y+2ln y-2+ln7... )/(4pi^2 y) at t={t}: {(t + 2*math.log(y) + math.log(7) + 2)/(4*math.pi**2*y):.4f};  1/(4pi^2) = {1/(4*math.pi**2):.4f}")
