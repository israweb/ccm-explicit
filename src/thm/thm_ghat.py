# thm_ghat.py -- hypothesis (H2) of Proposition 5.4: the smooth part g of hhat outside the window,
#   hhat(y) = h(lam) sin(2 pi lam y)/(pi y) + g(y),  y >= lam,
# satisfies |g(y)| <= K * lam^3 |h(lam)| / y^2 with K = O(1).  Prints Q(t) = |g(lam t)| t^2 / (lam^3 |h(lam)|).
# Also checks hhat = I0 mu4 psi4^ext - I4 mu0 psi0^ext representation indirectly (hhat(y) = mu*psi(y) on |y|<=lam).
import mpmath as mp, sys, time
from thm_prolate import Prolate
for lam2 in [float(a) for a in sys.argv[1:]] or [5, 8, 13]:
    t0 = time.time(); c = 2*mp.pi*lam2; dps = int(float(2*c)/2.3) + 40
    P = Prolate(lam2, dps=dps); lam = P.lam; hl = P.h(lam)
    y0 = lam*mp.mpf('0.37'); print(f"=== lam^2={lam2}: check hhat(y)=Q h ... |hhat(0.37 lam) - [I0 mu4 psi4 - I4 mu0 psi0](0.37 lam)| =",
          mp.nstr(abs(P.hhat(y0) - (P.I(0)*P.mu(2)*P.psi(2, y0) - P.I(2)*P.mu(0)*P.psi(0, y0))), 3), f"  h(lam)={mp.nstr(hl,5)}")
    ts = [mp.mpf(1) + mp.mpf(k)/200 for k in range(0, 41)] + [mp.mpf(x) for x in (1.3, 1.5, 2, 3, 5, 10, 30, 100)]
    Qmax = 0; out = []
    for t in ts:
        y = lam*t; g = P.hhat(y) - hl*mp.sin(2*mp.pi*lam*y)/(mp.pi*y)
        Q = abs(g)*t**2/(lam**3*abs(hl)); Qmax = max(Qmax, Q)
        if t in (1, mp.mpf(1.1), mp.mpf(1.2)) or t > mp.mpf(1.25): out.append(f"t={mp.nstr(t,4)}:{mp.nstr(Q,3)}")
    print("   Q(t):", " ".join(out)); print(f"   max Q over grid = {mp.nstr(Qmax,4)};  |h(lam)|/e^-c = {mp.nstr(abs(hl)/mp.exp(-c),5)}, /(c^2.5 e^-c) = {mp.nstr(abs(hl)/(c**2.5*mp.exp(-c)),5)}   ({time.time()-t0:.0f}s)", flush=True)
