# g2_num.py -- numerical verification of the G2 / junction results against the exact modes and W (lam2 = 13, 20, 30).
#  usage: python g2_num.py lam2
#  O : outer zone, single modes:  e_n(s) = ln Wt_n(s) - ln K_n - ln Y^(3)_n(s)  (K_n = psi_n(lam) e^c 2^-1/4 (8 pi c)^-1/2, X exact)
#      and the rigorous defect bound |theta^(3)| <= 16 M_out |s|^-4 vs the actual defect on the ray
#  J : junction: D_n(s) = ln Y^(3)_n(s) - ln Y_7^(n)(s) on the overlap 40 <= |s| <= c/2; analytic F_n = dD/ds (g2_junction) vs finite differences
#  N : normalisation: ln Kcal_n := [ln Wt_n - ln Y_7](s=1)  vs  ln K_n + D_n(s_ov)
#  W : W(z) from the modes (cross-checked with the wz4.py evaluator) vs  W_out (Y^(3) composite) and vs D.2, in the outer zone
import sys, math, os, pickle
os.environ['ONLYH'] = '1'
sys.path.insert(0, '.'); sys.path.insert(0, '.')
import cert2
from flint import acb, arb, arb_poly, ctx
import mpmath as mp
import sympy as sp
lam2 = float(sys.argv[1]) if len(sys.argv) > 1 else 13
prec = int(max(1000, 45*lam2 + 500)); cert2.theorem(lam2, prec=prec, Mextra=max(90, int(2.6*lam2)+50)); ctx.prec = prec
G = cert2._G; vecs = G['vecs']; Ml = G['Ml']; lam = G['lam']; c = G['c']; cf = float(c.mid()); nu = 1/cf
half = arb(1)/2; pi = arb.pi()
Pl = [arb_poly([1]), arb_poly([0, 1])]
for n in range(1, 2*Ml-1): Pl.append((arb_poly([0, 2*n+1])*Pl[n] - Pl[n-1]*n)*(arb(1)/(n+1)))
def poly_of(xx):
    pol = arb_poly([0])
    for i in range(Ml): pol = pol + Pl[2*i]*(xx[i]*(arb(2*i)+half).sqrt())
    return pol
def chi_of(xx):
    D = lambda i: arb(2*i)*(2*i+1) + c*c*(2*arb(2*i)*(2*i+1)-1)/((4*i+3)*(4*i-1))
    O = lambda i: c*c*(arb(2*i)+1)*(2*i+2)/((4*i+3)*((arb(4*i)+1)*(arb(4*i)+5)).sqrt())
    Jx = [D(i)*xx[i] + (O(i)*xx[i+1] if i+1 < Ml else 0) + (O(i-1)*xx[i-1] if i > 0 else 0) for i in range(Ml)]
    return sum(a*b for a, b in zip(xx, Jx))/sum(a*a for a in xx)
mp.mp.dps = 40
def tompc(z): return mp.mpc(mp.mpf(z.real.mid().str(35, radius=False)), mp.mpf(z.imag.mid().str(35, radius=False)))
def lnWt(p, s):
    s = acb(mp.nstr(mp.re(s), 30), mp.nstr(mp.im(s), 30))
    t = acb(0)
    for j in range(Ml): t += p[2*j]/(acb(2*j)+s)
    M = (acb(lam).log()*(s-half)).exp()*t
    return tompc((M/((acb(pi)**(-s/2))*(s/2).gamma())).log())
FM = pickle.load(open('./mid_formal.pkl', 'rb')); K = len(FM[4]['N'])-1
def pv(a, x):
    r = mp.mpf(0)
    for co in reversed(a): r = r*x + mp.mpf(co.numerator)/co.denominator
    return r
def lnY7(n, s):
    Ps = pv(FM[n]['P'], s); tot = mp.log(Ps)
    for a in range(1, K+1): tot += mp.mpf(nu)**a*pv(FM[n]['N'][a], s)/Ps**a
    return tot
def X7(n): return (2*n+1) - sum(mp.mpf(k.numerator)/k.denominator*mp.mpf(nu)**a for a, k in enumerate(FM[n]['kap']) if a > 0)
SY = pickle.load(open('./g2_outer_sym.pkl', 'rb'))
u_, X_ = sp.symbols('u X')
A2 = sp.lambdify((u_, X_), sp.sympify(SY[2]['Aj']), 'mpmath'); A3 = sp.lambdify((u_, X_), sp.sympify(SY[3]['Aj']), 'mpmath')
def lnY3(s, X):
    w = s/(2*cf); q = mp.sqrt(1+w*w); u = w + q
    Phi = -w*mp.log(u) + q - 1
    A1 = mp.log(u)/4 + (X-1)/4*mp.log(w) - X/4*mp.log(1+q) - mp.log(1+w*w)/4
    return cf*Phi + A1 + A2(u, X)*nu + A3(u, X)*nu**2
def wrap(d): return mp.mpc(mp.re(d), (mp.im(d) + mp.pi) % (2*mp.pi) - mp.pi)
modes = {}
for xx, n in ((vecs[0], 0), (vecs[1], 4)):
    p = poly_of(xx); X = chi_of(xx)/c
    psil = p(arb(1))/lam.sqrt()
    lnK = acb(psil).log() + c - arb(2).log()/4 - (8*pi*c).log()/2     # complex log: psi_n(lam) may be negative
    modes[n] = dict(p=p, X=mp.mpf(X.mid().str(35, radius=False)), lnK=tompc(lnK))
sq = math.sqrt(cf)
print(f"lam2={lam2}  c={cf:.4f}  nu={nu:.4e}   X_0={mp.nstr(modes[0]['X'],12)}  X_4={mp.nstr(modes[4]['X'],12)}  (assumed ranges [0.95,1], [8.8,9])")
# ---------------- O ----------------
print("O: outer zone, e_n = ln Wt_n - ln K_n - ln Y3_n  (columns: c*|e_n|)")
for n in (4, 0):
    row = []
    for sg in (10*sq, cf/4, cf/2, 0.9*cf):
        for y in (0.0, 1.0):
            s = mp.mpc(0.5 - y, sg); e = wrap(lnWt(modes[n]['p'], s) - modes[n]['lnK'] - lnY3(s, modes[n]['X']))
            row.append(f"Rez={sg:7.1f},Imz={y:.0f}: {cf*float(abs(e)):.3f}")
    for sr in (2*cf, 5*cf):
        s = mp.mpc(sr); e = lnWt(modes[n]['p'], s) - modes[n]['lnK'] - lnY3(s, modes[n]['X']); row.append(f"real s={sr:.0f}: {cf*float(abs(e)):.4f}")
    print(f"  n={n}: " + ";  ".join(row))
# actual defect of Y3 on outer rays vs the rigorous bound 16 M_out/|s|^4
Mout = {4: float(os.environ.get('MOUT4', 'nan')), 0: float(os.environ.get('MOUT0', 'nan'))}
for n in (4, 0):
    X = modes[n]['X']; mx = 0
    for sg in (10*sq, cf/2):
        for k in range(0, 400, 7):
            s = mp.mpc(-0.5 + 2*k, sg)
            Y = lambda t: mp.exp(lnY3(t, X))
            th = (cf*s*Y(s+2) + (s*(s-1) - cf*X)*Y(s) - cf*(s-1)*Y(s-2))/(cf*(s-1)*Y(s-2))
            mx = max(mx, float(abs(th))*float(abs(s))**4/16)
    print(f"  n={n}: max over outer rays of |theta^(3)| |s|^4/16 = {mx:.3f}   (rigorous M_out = {Mout[n]})")
# ---------------- J ----------------
print("J: junction D_n(s) = ln Y3_n(s) - ln Y7_n(s) on the overlap 40 <= |s| <= c/2 (X = X_7 in both)")
from g2_junction import Junction
Dval = {}
for n in (4, 0):
    Xn = X7(n); pts = []
    for r in (40, (40 + cf/2)/2, cf/2):
        for ang in (0, 0.5, 1.0, 1.4):
            s = r*mp.expj(ang)
            if abs(s) < 39.9 or abs(s) > cf/2 + 0.1: continue
            pts.append((s, wrap(lnY3(s, Xn) - lnY7(n, s))))
    vals = [d for _, d in pts]; Dval[n] = vals
    m0 = vals[0]
    G0 = -(n/2)*mp.log(2*cf) - (2*n+1)/4*mp.log(2) - (mp.log(4) if n == 4 else 0)
    print(f"  n={n}: D at {len(pts)} overlap points: Re in [{mp.nstr(min(mp.re(v) for v in vals),8)}, {mp.nstr(max(mp.re(v) for v in vals),8)}], max|Im| {mp.nstr(max(abs(mp.im(v)) for v in vals),3)};  spread*c = {cf*float(max(abs(v - m0) for v in vals)):.4f};  leading Gamma_n^(0) = {mp.nstr(G0,8)}, (D - Gamma^(0))*c/ln c = {mp.nstr((mp.re(m0)-G0)*cf/mp.log(cf),5)}")
    Jn = Junction(n)
    for s in (mp.mpc(60, 20), mp.mpc(cf/3, cf/6)):
        if abs(s) > cf/2: continue
        h = mp.mpf('1e-12')
        fd = (lnY3(s+h, Xn) - lnY7(n, s+h) - lnY3(s-h, Xn) + lnY7(n, s-h))/(2*h)
        Fa = Jn.F(acb(mp.nstr(mp.re(s/cf), 30), mp.nstr(mp.im(s/cf), 30)), acb(mp.nstr(mp.re(1/s), 30), mp.nstr(mp.im(1/s), 30)))
        print(f"     F_n check at s={mp.nstr(s,5)}: finite diff {mp.nstr(fd,8)}  vs  analytic {complex(float(Fa.real.mid()), float(Fa.imag.mid()))}")
# ---------------- N ----------------
print("N: normalisation consistency  ln Kcal_n = [ln Wt_n - ln Y7_n](1)   vs   ln K_n + D_n(s_ov)")
for n in (4, 0):
    f1 = lnWt(modes[n]['p'], mp.mpc(1)) - lnY7(n, mp.mpc(1))
    pred = modes[n]['lnK'] + Dval[n][0]
    print(f"  n={n}: ln Kcal = {mp.nstr(mp.re(f1),12)};  ln K + D = {mp.nstr(mp.re(pred),12)};  diff*c = {cf*float(mp.re(f1 - pred)):+.4f} (Im diff mod 2pi {mp.nstr(mp.im(wrap(f1-pred)),3)})")
# ---------------- W ----------------
print("W: outer zone.  cols: |W|, lam2*(ln W - pred_D2), lam2*ln(W / W_out),  W_out from K_n Y3_n and I_n = 2 Wt_n(1)")
S = lambda x: 2*(x*mp.asin(x) + mp.sqrt(1-x*x) - 1)
S1 = lambda x: -mp.mpf(9)/4*mp.log((1+mp.sqrt(1-x*x))/2) - mp.log(1-x*x)/4
lW1 = {n: lnWt(modes[n]['p'], mp.mpc(1)) for n in (0, 4)}
def Wh(t): return 2*(mp.exp(lW1[0] + lnWt(modes[4]['p'], t)) - mp.exp(lW1[4] + lnWt(modes[0]['p'], t)))
def Who(t): return 2*(mp.exp(lW1[0] + modes[4]['lnK'] + lnY3(t, modes[4]['X'])) - mp.exp(lW1[4] + modes[0]['lnK'] + lnY3(t, modes[0]['X'])))
def Wf(z, h):
    s = mp.mpc(0.5, 0) + 1j*z; return (h(s) + h(1-s))/(s*(s-1))
# cross-check with the wz4.py evaluator (FL2) at one point
try:
    from flam2 import FL2
    f2 = FL2(lam2)
    def Mh(z):
        iz = acb(0, 1)*acb(z); ss = acb(0)
        for j in range(len(f2.beta)): ss += f2.B[j]/(f2.beta[j] + iz)
        return mp.mpc(ss.real.mid().str(30, radius=False), ss.imag.mid().str(30, radius=False))
    def g(s): return 0.5*s*(s-1)*mp.power(mp.pi, -s/2)*mp.gamma(s/2)
    def Wz4(z):
        z = mp.mpc(z); s = 0.5 + 1j*z; l = mp.sqrt(lam2)
        return 0.5*(mp.power(l, 1j*z)*Mh(complex(z))/g(s) + mp.power(l, -1j*z)*Mh(complex(-z))/g(1-s))
    z0 = mp.mpc(10*sq, 0.5)
    print(f"  wz4-evaluator check at z={mp.nstr(z0,5)}: W_modes/W_wz4 = {mp.nstr(Wf(z0, Wh)/Wz4(z0), 12)}")
except Exception as ex:
    print("  wz4 cross-check failed:", ex); Wz4 = None
for xr in (10*sq/(2*cf), 0.2, 0.3, 0.4, 0.5):
    for y in (0.0, 1.0):
        z = mp.mpc(2*cf*xr, y); x = z/(2*cf)
        W = Wf(z, Wh); Wo = Wf(z, Who)
        pred = mp.log(2/mp.sqrt(3)) + mp.pi*lam2*S(x) + S1(x)
        d1 = wrap(mp.log(W) - pred); d2 = wrap(mp.log(W/Wo))
        print(f"  Re z={float(mp.re(z)):8.2f} (x={xr:.3f}) Im z={y:.0f}: |W|={float(abs(W)):.5e}  {lam2*float(mp.re(d1)):+.4f}{lam2*float(mp.im(d1)):+.4f}i  {lam2*float(mp.re(d2)):+.5f}{lam2*float(mp.im(d2)):+.5f}i")
