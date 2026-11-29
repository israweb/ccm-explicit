# thm_Rgrowth.py -- growth of |R - P|/e^{-c} along Re z in the strip (|Im z| = 0, 0.5, 1), lam^2 = 13, 20.
import sys, math
from flam2 import FL2
from thm_WR import parts_all
for lam2 in (13, 20):
    f = FL2(lam2); c = 2*math.pi*lam2; ec = math.exp(-c)
    for y in (0.0, 0.5, 1.0, -1.0):
        vals = []
        for x in (0, 10, 50, 100, 150, 200, 300):
            W, R, P, Xi, F = parts_all(f, complex(x, y)); vals.append(abs(complex(R - P))/ec)
        print(f"lam2={lam2} Im z={y:+.1f}: |R-P|/e^-c at Re z=0,10,50,100,150,200,300:", " ".join(f"{v:.2e}" for v in vals), flush=True)
