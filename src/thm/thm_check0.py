# thm_check0.py -- sanity: independent prolate code vs FL2 (h(0), h(lam), Mellin at z=0), Mellin-Legendre formula.
import mpmath as mp, sys
from thm_prolate import Prolate, g_fac, W_of
mp.mp.dps = 40
# Mellin of Legendre: int_0^1 t^{s-1} P_k(t) dt
for k in (0, 2, 6):
    for s in (mp.mpf('0.5'), mp.mpc(0.5, 3), mp.mpc(2.2, -1)):
        a = mp.quad(lambda t: t**(s-1)*mp.legendre(k, t), [0, 1])
        b = mp.sqrt(mp.pi)*2**(-s)*mp.gamma(s)*mp.rgamma((s-k+1)/2)*mp.rgamma((s+k)/2+1)
        print("Legendre-Mellin k=%d s=%s  diff=%.2e" % (k, mp.nstr(s, 4), abs(a-b)))
P = Prolate(13, dps=80)
print("lam2=13: E_0..E_3 =", [mp.nstr(P.E(j), 12) for j in range(4)])
print("h(0) =", mp.nstr(P.h(0), 8), " h(lam) =", mp.nstr(P.h(P.lam), 8))
print("Mh(1/2)*lam^0 =", mp.nstr(P.Mh(mp.mpf(0.5)), 15), " W(0) =", mp.nstr(W_of(P, 0), 15))
try:
    from flam2 import FL2, fl
    f = FL2(13); Z, Mh, T, p = f.parts(0.0)
    print("FL2: h(0) =", fl(f.a[0]), " h(lam) =", fl(f.h1), " Mh(z=0) =", fl(Mh.real))
except Exception as e: print("FL2 failed", e)
