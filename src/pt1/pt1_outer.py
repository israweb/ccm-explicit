# pt1_outer.py -- outer-zone defect constant M_out for the partner mode n=1, via the EVEN-normalised function
#   Wt^e_1(s) := M_{psi_1}(s)/(pi^{-s/2} Gamma(s/2)) = Wt_1(s) * Gamma((s+1)/2)/(sqrt(pi) Gamma(s/2)),
# which satisfies EXACTLY the even recurrence (1.2) (Lemma D.1 does not use parity; checked in pt1_wkb.py) with X = X_1 = chi_1/c.
# The outer approximant Y^(3) and its defect theta(zeta, eps, X) depend on X only, so g2_outer_bound applies with X in [2.95, 3.0]
# (X_1 = 3 - 7/(4c) + ... lies there for c >= 62.5).   usage: python pt1_outer.py disc_indices (e.g. 0,1,2)
import sys, time, math, os
sys.path.insert(0, '.')
import g2_outer_bound as G
from flint import arb
G.XC['n=1e'] = (2.975, 0.025, 0.5, 16)
idx = [int(i) for i in sys.argv[1].split(',')] if len(sys.argv) > 1 else range(len(G.DISCS))
CAP = float(os.environ.get('CAP', '1e13')); key = 'n=1e'; x0, r3, R3, N3 = G.XC[key]
for (zc, r, R) in [G.DISCS[i] for i in idx]:
    t0 = time.time(); G.MAGSTAT['cells'] = 0
    B = G.crude_mag(zc, arb(R), G.REPS, x0, arb(R3), 128, 32, CAP); tB = time.time()-t0
    lB = math.log(float(B.upper().mid())*1e12)
    N1 = int(math.ceil(lB/math.log(R/r))); N2 = int(math.ceil(lB/math.log(5))); N3 = int(math.ceil(lB/math.log(R3/r3)))
    Mc, low, T, gm = G.fourier3(zc, r, G.RHOEPS, x0, r3, arb(R), G.REPS, arb(R3), B, N1, N2, N3, 4)
    print(f"{key} |X-{x0}|<={r3}: disc |zeta-{zc}|<={r} (R={R}), |eps|<=1/20: B <= {B.upper().str(4)} [{tB:.0f}s, {G.MAGSTAT['cells']} cells];  N=({N1},{N2},{N3}): sup|theta/eps^4| <= {Mc.upper().str(5)};  grid max {gm.str(4)};  max|c_(.,k<4,.)| = {low.str(3)} (tail {T.upper().str(3)})   [{time.time()-t0:.0f}s]", flush=True)
