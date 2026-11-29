# thm_hurwitz.py -- Part III check: zeros of F_lam in the rectangle [1,40] x [-1,1] (argument principle) and
# distance of the real zeros of F_lam to the zeros gamma_k of Xi; compare with the first-order prediction
# delta_k = -R(gamma_k)/(W(gamma_k) Xi'(gamma_k)).
import sys, math, cmath
from flam2 import FL2
from flint import arb, acb, ctx
import mpmath as mp
from thm_WR import parts_all, g_fac
mp.mp.dps = 50
gam = [mp.im(mp.zetazero(k)) for k in range(1, 7)]
def winding(f, x0, x1, y0, y1, n=1500):
    pts = []
    for i in range(n): pts.append(complex(x0 + (x1-x0)*i/n, y0))
    for i in range(n//8): pts.append(complex(x1, y0 + (y1-y0)*i/(n//8)))
    for i in range(n): pts.append(complex(x1 - (x1-x0)*i/n, y1))
    for i in range(n//8): pts.append(complex(x0, y1 - (y1-y0)*i/(n//8)))
    pts.append(pts[0]); tot = 0; mx = 0
    prev = complex(f.F(acb(pts[0].real, pts[0].imag)))
    for p in pts[1:]:
        cur = complex(f.F(acb(p.real, p.imag))); d = cmath.phase(cur/prev); mx = max(mx, abs(d)); tot += d; prev = cur
    return tot/(2*math.pi), mx
for lam2 in [int(a) for a in sys.argv[1:]] or [5, 8, 13]:
    f = FL2(lam2); c = 2*math.pi*lam2
    wn, mx = winding(f, 1.0, 40.0, -1.0, 1.0)
    print(f"=== lam^2={lam2}: zeros of F in [1,40]x[-1,1] by argument principle: {wn:.4f} (max arg step {mx:.2f});  zeros of Xi there: 6")
    for g in gam:
        # secant on the real line in arb
        a, b = arb(mp.nstr(g, 40)) - arb('1e-6'), arb(mp.nstr(g, 40)) + arb('1e-6')
        fa, fb = f.Fr(a), f.Fr(b)
        for it in range(60):
            m = b - fb*(b - a)/(fb - fa); a, fa = b, fb; b = m; fb = f.Fr(b)
            if abs(float((b - a).mid())) < 1e-200: break
        zl = mp.mpf(b.mid().str(60, radius=False)); dist = zl - g
        W, R, P, Xi, F = parts_all(f, acb(arb(mp.nstr(g, 60))))
        h = mp.mpf('1e-20'); dXi = (mp.mpf(1)/2)*0  # derivative of Xi via mpmath
        s = lambda t: mp.mpf(1)/2 + 1j*t
        Xi_m = lambda t: (s(t)*(s(t)-1)/2*mp.pi**(-s(t)/2)*mp.gamma(s(t)/2)*mp.zeta(s(t))).real
        dX = mp.diff(Xi_m, g)
        pred = -mp.mpf(str(complex(R).real))/(mp.mpf(str(complex(W).real))*dX)
        print(f"   gamma={mp.nstr(g,12)}: z_lam - gamma = {mp.nstr(dist,6)}   predicted -R/(W Xi') = {mp.nstr(pred,6)}   e^-c = {math.exp(-c):.2e}")
