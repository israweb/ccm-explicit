# Corollary F_expl (zeta alone): sup_t E_F(t) for lambda_F(t)^2 = max(500, (t+4) e^{t/2}).
import sys, math, numpy as np
from flint import acb
sys.path.insert(0, '.'); import tr_lib as TL
gz = np.array([float(z.imag) for z in acb.zeta_zeros(1, 8000)])
cache = {}
def AB(l2):
    if l2 in cache: return cache[l2]
    T = 2*math.pi*l2; dz = math.exp(TL.lndelta(l2, TL.DZ)); nz = TL.nmax_zeta(T, dz); sh = 2*nz*dz
    A = B = 0.0
    for a in gz[gz <= T]:
        w0 = TL.lip_weight(a, dz, 0.0, 1, sh); A += TL.lip_weight(a, dz, 1.0, 1, sh) - w0; B += w0
    if gz[-1] < T: tl = TL.tail_zeta(gz[-1]); A += 1.01*tl; B += 0.01*tl
    cache[l2] = (dz, 4*dz*nz*A, 4*dz*nz*B); return cache[l2]
best = (0,)
for t in np.linspace(0, 60, 1201):
    l2 = max(500.0, (t + 4)*math.exp(t/2)); Et = math.cosh(t/2)*TL.tail_zeta(2*math.pi*l2 - 0.45)
    if l2 <= 2e5: dz, A, B = AB(round(l2, 3)); Ed = math.cosh(t*(0.5 + dz))*(A*t + B)
    else: Ed = 0.0
    if Et + Ed > best[0]: best = (Et + Ed, t, l2, Et, Ed)
print(f"zeta alone, lambda_F(t)^2 = max(500,(t+4)e^(t/2)): sup_(t in [0,60]) E_F = {best[0]:.4e} at t = {best[1]:.2f} "
      f"(lam2 = {best[2]:.4g}, tail {best[3]:.2e}, disp {best[4]:.2e}); t>=60: majorant (t/2+ln(t+4)+1)/(4pi^2(t+4))*(1+o(1)) <= "
      f"{(30+math.log(64)+1)/(4*math.pi**2*64):.4f}")
