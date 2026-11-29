# mid_num.py -- numerical verification of the middle-zone (G1) construction against the exact modes.
#  usage: python mid_num.py lam2
#  T1: delta X = chi_n/c - X_K(nu)                    (eigenvalue input (E))
#  T2: f_n(s) = ln Wt_n(s) - ln Y_K^(n)(s): must be ONE constant (ray independent) + O(nu) on the middle zone and at s=1
#  T3: defect theta_k of Y_K on rays (true chi), dichotomy profile Pi*, Levinson sums E, actual u_k
#  T4: W itself: ln W - pred(D.2),  ln W - [ln(2/sqrt3) + z^2/(8c)],  and the explicit middle formula W_mid
import sys, math, os, pickle
os.environ['ONLYH'] = '1'
sys.path.insert(0, '.')
import cert2
from flint import acb, arb, arb_poly, ctx
import mpmath as mp
from fractions import Fraction as F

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
def Wt(p, s):
    s = acb(s.real, s.imag) if isinstance(s, complex) else acb(mp.nstr(mp.re(s), 30), mp.nstr(mp.im(s), 30))
    t = acb(0)
    for j in range(Ml): t += p[2*j]/(acb(2*j)+s)
    M = (acb(lam).log()*(s-half)).exp()*t
    return tompc((M/((acb(pi)**(-s/2))*(s/2).gamma())).log())     # ln Wt

FM = pickle.load(open('./mid_formal.pkl', 'rb'))
K = len(FM[4]['N'])-1
def pv(a, x):
    r = mp.mpf(0)
    for co in reversed(a): r = r*x + mp.mpf(co.numerator)/co.denominator
    return r
def lnY(n, s):
    P = FM[n]['P']; Ps = pv(P, s); tot = mp.log(Ps)
    for a in range(1, K+1): tot += mp.mpf(nu)**a*pv(FM[n]['N'][a], s)/Ps**a
    return tot
def XK(n): return (2*n+1) - sum(mp.mpf(k.numerator)/k.denominator*mp.mpf(nu)**a for a, k in enumerate(FM[n]['kap']) if a > 0)

modes = {}
for name, xx, n in (("psi0", vecs[0], 0), ("psi4", vecs[1], 4)):
    p = poly_of(xx); X = chi_of(xx)/c
    Xt = mp.mpf(X.mid().str(35, radius=False))
    modes[n] = dict(p=p, X=Xt)
print(f"lam2={lam2}  c={cf:.4f}  K={K}")
# ---------------- T1 ----------------
for n in (0, 4):
    dX = modes[n]['X'] - XK(n)
    print(f"T1 n={n}: X_true={mp.nstr(modes[n]['X'],16)}  X_K={mp.nstr(XK(n),16)}  dX={mp.nstr(dX,4)}  c^4*dX={mp.nstr(dX*cf**4,4)}  c^(13/4)*dX={mp.nstr(dX*cf**3.25,4)}")
    modes[n]['dX'] = dX
# ---------------- T2 ----------------
sq = math.sqrt(cf); sig_list = [6, 10, 15, 25, 40, 0.5*10*sq, 10*sq]
f1 = {n: Wt(modes[n]['p'], mp.mpc(1)) - lnY(n, mp.mpc(1)) for n in (0, 4)}
print("T2: f_n(s) - f_n(1),  f_n = ln Wt_n - ln Y_K^(n)   [should be O(nu); nu*lam2 scale: col * c]")
for n in (0, 4):
    row = []
    for sg in sig_list:
        for y in (0.0, 1.0):
            s = mp.mpc(0.5 - y, sg)
            d = Wt(modes[n]['p'], s) - lnY(n, s) - f1[n]
            d = mp.mpc(mp.re(d), (mp.im(d) + mp.pi) % (2*mp.pi) - mp.pi)
            row.append(f"sig={sg:6.1f} y={y:.0f}: {mp.nstr(mp.re(d),3):>10} {mp.nstr(mp.im(d),3):>10} (c|.|={float(abs(d))*cf:.3f})")
    for sv in (5.0, 21.0, 61.0):
        s = mp.mpc(sv); d = Wt(modes[n]['p'], s) - lnY(n, s) - f1[n]; row.append(f"real s={sv}: {mp.nstr(mp.re(d),3)} (c|.|={float(abs(d))*cf:.3f})")
    print(f" n={n}:"); [print("   "+r) for r in row]
# ---------------- T3 ----------------
def theta(n, s):   # defect (3.1) of Y_K for the TRUE recurrence (chi = c X_true)
    X = modes[n]['X']
    Y = lambda t: mp.exp(lnY(n, t))
    Res = cf*s*Y(s+2) + (s*(s-1) - cf*X)*Y(s) - cf*(s-1)*Y(s-2)
    return Res/(cf*(s-1)*Y(s-2))
print("T3: rays s_k = s0+2k; |theta| vs nu^8|s|^8 and |dX|/|s|; Levinson sums")
for n in (4, 0):
    for sg in (6, 15, 40, 10*sq):
        s0 = mp.mpc(0.5 - 1.0, sg)            # Im z = 1 (worst Re s0 = -1/2)
        N = int(2*math.sqrt(cf*math.log(cf))) + 10
        ss = [s0 + 2*k for k in range(N+3)]
        th = [theta(n, ss[k+1]) for k in range(N)]
        dl = [abs(t/(1+t)) for t in th]
        ratio1 = max(float(abs(th[k])/(nu**8*abs(ss[k+1])**8 + abs(modes[n]['dX'])/abs(ss[k+1]))) for k in range(N))
        lnYs = [lnY(n, t) for t in ss]
        mu = [abs(ss[k+1]/(ss[k+1]-1)*mp.exp(lnYs[k+2]-lnYs[k])) for k in range(N)]
        om = nu; m = [mu[k]*(1+dl[k]) for k in range(N)]
        # Pi*(k,j) and E = sum_j |delta_j| sum_{k<=j} Pi*(k,j);  V_0
        E = 0; V0 = 0; maxPi = 0
        for j in range(N):
            acc = 0; pr = 1
            for k in range(j, -1, -1):
                if k < j: pr *= (1+4*om)*m[k]
                acc += pr
            E += dl[j]*acc
            P0 = 1
            for k in range(j): P0 *= (1+4*om)*m[k]
            V0 += P0*dl[j]; maxPi = max(maxPi, P0)
        # actual u_k from the exact mode
        lw = [Wt(modes[n]['p'], t) for t in ss[:6]]
        u = [abs(mp.exp(lw[k+1]-lw[k]-(lnYs[k+1]-lnYs[k]))-1) for k in range(4)]
        print(f" n={n} sigma={sg:6.1f} N={N}: max|theta|/(nu^8|s|^8+|dX|/|s|)={ratio1:.3g}  max_j Pi*(0,j)={float(maxPi):.3g} (c/sig^2)^((2n+1)/4)={(cf/sg**2)**((2*n+1)/4):.3g}  V_0={float(V0):.3g}  E={float(E):.3g} (nu={nu:.3g});  actual |u_0..3|={[float('%.2g' % float(x)) for x in u]}")
# ---------------- T4 ----------------
S  = lambda x: 2*(x*mp.asin(x) + mp.sqrt(1-x*x) - 1)
S1 = lambda x: -mp.mpf(9)/4*mp.log((1+mp.sqrt(1-x*x))/2) - mp.log(1-x*x)/4
lW1 = {n: Wt(modes[n]['p'], mp.mpc(1)) for n in (0, 4)}
def Wfun(z):
    s = mp.mpc(0.5, 0) + 1j*z
    def Wh(t):  # I0 Wt4 - I4 Wt0 with I_n = 2 Wt_n(1)
        return 2*(mp.exp(lW1[0] + Wt(modes[4]['p'], t)) - mp.exp(lW1[4] + Wt(modes[0]['p'], t)))
    return (Wh(s) + Wh(1-s))/(s*(s-1))
def Wmid_raw(z):
    s = mp.mpc(0.5, 0) + 1j*z
    def Wh(t): return mp.exp(lnY(0, mp.mpc(1)) + lnY(4, t)) - mp.exp(lnY(4, mp.mpc(1)) + lnY(0, t))
    return (Wh(s) + Wh(1-s))/(s*(s-1))
# normalisation of W_mid fixed at z = 6 (real), i.e. on the inner boundary of the middle zone
B = Wfun(mp.mpf(6))/Wmid_raw(mp.mpf(6))
print("T4: W in the middle zone.  cols: Re/Im(lnW - pred_D2)*lam2 | (lnW - ln(2/sqrt3) - z^2/(8c))*lam2 | ln(W/(B W_mid_raw))*lam2")
for sg in (6, 10, 20, 40, 0.5*10*sq, 10*sq):
    for y in (0.0, 0.5, 1.0):
        z = mp.mpc(sg, y); x = z/(2*cf)
        lw = mp.log(Wfun(z)); pred = mp.log(2/mp.sqrt(3)) + mp.pi*lam2*S(x) + S1(x)
        d1 = lw - pred; d2 = lw - mp.log(2/mp.sqrt(3)) - z*z/(8*cf); d3 = mp.log(Wfun(z)/(B*Wmid_raw(z)))
        f = lambda d: f"{float(mp.re(d))*lam2:+.3f}{float(mp.im(d))*lam2:+.3f}i"
        print(f"  Re z={float(sg):7.2f} Im z={y:.1f}: |W|={float(abs(mp.exp(lw))):.5e}  {f(d1)}  {f(d2)}  {f(d3)}")
print(f"  B*W_mid normalisation: B={mp.nstr(B,8)};  8*B*e^(f_0(1)+f_4(1)) vs 2/sqrt3: {mp.nstr(8*B*mp.exp(f1[0]+f1[4]),10)} / {mp.nstr(2/mp.sqrt(3),10)}")
