# thm_jump.py -- recompute the split R_G = (h(0) term) + J + G_s at s = 1/2 for the real h_lam with the CORRECT
# weight v^{-s-1} in the jump term (rem1.py used v^{-s-2}).  J(s) = (h(lam)/pi) int_lam^oo v^{-s-1} saw(2 pi lam v) dv.
import math
import mpmath as mp
from flam2 import FL2
from thm_WR import parts_all
from flint import acb
mp.mp.dps = 40
def tomp(x): x = acb(x); return mp.mpc(mp.mpf(x.real.mid().str(50, radius=False)), mp.mpf(x.imag.mid().str(50, radius=False)))
for lam2 in (13, 20, 30):
    f = FL2(lam2); lam = mp.sqrt(lam2); hl = tomp(f.h1).real; h0 = tomp(f.a[0]).real
    for z in (0.0, 14.134725):
        s = mp.mpc(0.5, z); Z, Mh, T, p = f.parts(z); sa = acb(0.5, z)
        RG = tomp((sa.zeta() - Z)*p*Mh + T/p)
        t0 = -h0*lam**(-s)/(2*s)
        def per(m, a):
            I1 = ((m+1)**(a+1) - m**(a+1))/(a+1); I2 = ((m+1)**(a+2) - m**(a+2))/(a+2)
            return mp.pi*((m + mp.mpf(1)/2)*I1 - I2)
        out = []
        for sh in (1, 2):
            a = -s - sh
            J = (hl/mp.pi)*lam**(-a-1)*mp.nsum(lambda m: per(m, a), [lam2, mp.inf])
            Gs = RG - t0 - J
            out.append((J, Gs))
        (J1, G1), (J2, G2) = out
        ec = mp.exp(-2*mp.pi*lam2)
        print(f"lam2={lam2} z={z}: |R_G|/e^-c={mp.nstr(abs(RG)/ec,4)}  correct: |J|/e^-c={mp.nstr(abs(J1)/ec,4)} G/J={mp.nstr(G1/J1,4)} ; "
              f"rem1-weight: |J|/e^-c={mp.nstr(abs(J2)/ec,4)} G/J={mp.nstr(G2/J2,4)};  bound |h(lam)||s+1|lam^-2.5/12 /e^-c={mp.nstr(abs(hl)*abs(s+1)*lam**-2.5/12/ec,4)}")
