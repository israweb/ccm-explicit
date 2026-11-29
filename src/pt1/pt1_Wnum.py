# pt1_Wnum.py -- numerical check of the W-law for the partner (odd mode n=1) against the exact mode.  usage: python pt1_Wnum.py lam2
#  T1: dX = chi_1/c - X_7(nu)   (eigenvalue asymptotics, kappa_a from pt1_mid.pkl)
#  T2: ln Wt_1(s) - ln Y_7(s) - ln(2^{1/4} sqrt(pi)) on the middle zone (s = 1/2 + i sigma, sigma <= 10 sqrt c) and at s = 1, 3
#  T3: ln(sqrt(d) W^(d)(z)) - pred,  pred = ln(2^{1/4} sqrt pi) + pi lam2 S(x) + S1d(x),  x = z/(4 pi lam2) complex
#  T4: |W| vs exp(pi lam2 Re S) (lower bound D.1 analogue), and argument principle: zeros of W in |Re z|<=0.9*2c, |Im z|<=1
import sys, math, cmath, pickle
sys.path.insert(0, '.')
from pt1_mode import Odd
from flint import acb, arb, ctx
lam2 = float(sys.argv[1]); o = Odd(lam2); c = o.c; nu = 1/c
FM = pickle.load(open('./pt1_mid.pkl', 'rb')); K = len(FM['N'])-1
def pv(a, x):
    r = 0j
    for co in reversed(a): r = r*x + float(co)
    return r
def lnY(s): return sum(nu**a*pv(FM['N'][a], s) for a in range(1, K+1))
X7 = 3 - sum(float(k)*nu**a for a, k in enumerate(FM['kap']) if a > 0)
Xt = float(o.X.mid()); ln0 = 0.25*math.log(2) + 0.5*math.log(math.pi)
def cx(v): return complex(float(v.real.mid()), float(v.imag.mid()))
def lnWt(s): return cmath.log(cx(o.Wt(acb(s.real, s.imag))))
print(f"lam2={lam2} c={c:.4f} prec={o.prec}")
print(f"T1: X_true={Xt:.15f} X_7={X7:.15f} dX={Xt-X7:.3e}  c^8 dX={(Xt-X7)*c**8:.4g}")
print("T2: sigma   ln Wt - ln Y7 - ln(2^{1/4}sqrt pi)   (should be O(nu) = %.2e, ray-independent)" % nu)
for sg in [0, 2, 5, 10, 20, 40, 10*math.sqrt(c)]:
    s = complex(0.5, sg); dlt = lnWt(s) - lnY(s) - ln0
    print(f"    {sg:8.3f}   {dlt.real:+.3e} {dlt.imag:+.3e}i")
for s in (1+0j, 3+0j):
    dlt = lnWt(s) - lnY(s) - ln0; print(f"    s={s.real}:  {dlt.real:+.3e} {dlt.imag:+.3e}i")
S = lambda x: 2*(x*cmath.asin(x) + cmath.sqrt(1-x*x) - 1)
S1d = lambda x: -0.75*cmath.log((1+cmath.sqrt(1-x*x))/2) - 0.25*cmath.log(1-x*x)
E = 4*math.pi*lam2
print("T3/T4:  x    Im z   |sqrt(d)W|      exp(pi l2 ReS)   ratio      Re(lnW-pred)  Im(lnW-pred)  lam2*|lnW-pred|")
for x in (0.0, 0.1, 0.3, 0.5, 0.7, 0.9):
    for y in (0.0, 0.5, 1.0):
        z = complex(E*x, y); xc = z/E
        Wv = cx(o.W(acb(z.real, z.imag)))
        pred = ln0 + math.pi*lam2*S(xc) + S1d(xc); dd = cmath.log(Wv) - pred
        im = (dd.imag + math.pi) % (2*math.pi) - math.pi
        print(f"   {x:.1f}  {y:.1f}  {abs(Wv):.6e}  {math.exp(math.pi*lam2*S(xc).real):.6e}  {abs(Wv)/math.exp(math.pi*lam2*S(xc).real):.6f}   {dd.real:+.5f}     {im:+.5f}      {lam2*abs(complex(dd.real, im)):.3f}", flush=True)
# argument principle on the rectangle |Re z| <= 0.9*E, |Im z| <= 1 (W even => count on full rectangle)
def wind(path):
    tot = 0.0; prev = cx(o.W(acb(path[0].real, path[0].imag)))
    mx = 0
    for z in path[1:]:
        cur = cx(o.W(acb(z.real, z.imag))); dph = cmath.phase(cur/prev); mx = max(mx, abs(dph)); tot += dph; prev = cur
    return tot/(2*math.pi), mx
A = 0.9*E; h = 0.05
pts = []
nA = int(2*A/h)
pts += [complex(-A + 2*A*k/nA, -1) for k in range(nA+1)]
pts += [complex(A, -1 + 2*k/40) for k in range(1, 41)]
pts += [complex(A - 2*A*k/nA, 1) for k in range(1, nA+1)]
pts += [complex(-A, 1 - 2*k/40) for k in range(1, 41)]
wn, mx = wind(pts)
print(f"argument principle: zeros of W in |Re z|<={A:.2f}, |Im z|<=1:  winding = {wn:.4f}  (max phase step {mx:.3f})")
