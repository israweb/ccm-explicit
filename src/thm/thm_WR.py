# thm_WR.py -- Part I/II numerical checks with FL2 (exact window evaluator, Arb):
#  (a) decomposition F = W*Xi + R at complex points (consistency);
#  (b) |W(z) - 2/sqrt3| on complex compacts, vs first-order term (2/sqrt3) w1(z) eps/pi, w1 = z^2/16 - 45/64;
#  (c) |R - P| / e^{-c} on the strip |Im z| <= 1, |Re z| <= 40, where P = (h(0)/4)[lam^{-s}/s + lam^{s-1}/(1-s)]
#      is the explicit pole part (Lemma 5.3); also |R| itself near z = i/2.
import sys, math, time
from flam2 import FL2, fl
from flint import arb, acb, ctx
def g_fac(s): return s*(s-1)/2*arb.pi()**(-s/2)*(s/2).gamma()
def parts_all(f, z):
    z = acb(z); s = acb(0.5) + acb(0, 1)*z
    Z, Mh, T, p = f.parts(z); Z2, Mh2, T2, p2 = f.parts(-z)
    M1 = p*Mh; M2 = p2*Mh2                         # true Mellin M_h(s), M_h(1-s)
    W = (M1/g_fac(s) + M2/g_fac(1-s))/2
    RG1 = (s.zeta() - Z)*M1 + T/p; RG2 = ((1-s).zeta() - Z2)*M2 + T2/p2
    R = -(RG1 + RG2)/2
    h0 = f.a[0]; lam = f.lam
    P = h0/4*(lam**(-s)/s + lam**(s-1)/(1-s))
    Xi = g_fac(s)*s.zeta()
    F = (p*Z*Mh - T/p + p2*Z2*Mh2 - T2/p2)/2
    return W, R, P, Xi, F
if __name__ != "__main__": lams = []
else: lams = [int(a) for a in sys.argv[1:]] or [5, 8, 13, 20, 30]
for lam2 in lams:
    t0 = time.time(); f = FL2(lam2); c = 2*math.pi*lam2; eps = 1/lam2; ec = math.exp(-c)
    print(f"=== lam^2={lam2} c={c:.2f}  init {time.time()-t0:.0f}s   h(0)={fl(f.a[0]):.3e}  h(lam)={fl(f.h1):.3e}")
    # (a)
    worst = 0
    for z in (complex(3.1, 0.4), complex(14.13, -0.9), complex(0.2, 0.0), complex(25, 1.0)):
        W, R, P, Xi, F = parts_all(f, z)
        worst = max(worst, abs(complex(F - W*Xi - R)))
    print(f"  (a) max |F - W Xi - R| over 4 complex points = {worst:.2e}")
    # (b)
    rows = []
    for z in (0, 2, 5, 10, complex(1, 1), complex(3, -2), complex(0.01, 2.5), complex(0, 0.8)):
        W, R, P, Xi, F = parts_all(f, z); zz = complex(z)
        w1 = zz*zz/16 - 45/64; d = complex(W) - 2/math.sqrt(3); pred = 2/math.sqrt(3)*w1*eps/math.pi
        rows.append(f"z={zz}: |W-2/sqrt3|={abs(d):.3e} (W-2/sqrt3)/pred1={d/pred:.4f}")
    print("  (b) " + "\n      ".join(rows))
    # (c)
    mx = 0; mxz = None; mR = 0
    for i in range(-40, 41, 2):
        for j in (-1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0):
            z = complex(i, j)
            if abs(z - 0.5j) < 1e-9 or abs(z + 0.5j) < 1e-9: continue
            W, R, P, Xi, F = parts_all(f, z)
            v = abs(complex(R - P))/ec
            if v > mx: mx, mxz = v, z
            mR = max(mR, abs(complex(R))/ec)
    print(f"  (c) max_(strip grid) |R-P|/e^-c = {mx:.4e} at z={mxz};  c^1.75 ln c = {c**1.75*math.log(c):.3e}, c^2.5 = {c**2.5:.3e}, c^3.25={c**3.25:.3e}")
    for z in (complex(0, 0.5+1e-3), complex(0, 0.5+1e-8), complex(1e-6, 0.5)):
        W, R, P, Xi, F = parts_all(f, z)
        print(f"      near i/2: z={z}: |R|/e^-c={abs(complex(R))/ec:.3e}  |R-P|/e^-c={abs(complex(R-P))/ec:.3e}  |P|={abs(complex(P)):.2e}")
    print(f"  time {time.time()-t0:.0f}s", flush=True)
