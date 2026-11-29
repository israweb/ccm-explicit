# g2_ampbound.py -- G2 bookkeeping: explicit behaviour of A_2, A_3 as w -> oo (exact series) and rigorous sup bounds for |w| >= 1.
#  A_j = Rat_j'(zeta) + lam_j Ltilde_j(zeta) with zeta = 1/u;  w A_2 and A_3/zeta^4 are holomorphic in |zeta| < 1 (poles only at zeta = +-1, +-i);
#  max principle on |zeta| = 0.45 (the image of {|w|>=1, |Im w|<=1/2, Re w>=0} lies in |zeta| <= 0.436, checked on a grid).
import sys, pickle, math, cmath
sys.path.insert(0, '.')
import sympy as sp
from flint import acb, arb, ctx
from g2_outer import OuterTheta
ctx.prec = 120
pi = arb.pi()
SY = pickle.load(open('./g2_outer_sym.pkl', 'rb'))
u_, X_, t_ = sp.symbols('u X t')
for j in (2, 3):
    A = sp.sympify(SY[j]['Aj'])
    w = (u_ - 1/u_)/2
    # series in t = 1/w: u = (1 + sqrt(1+t^2))/t
    At = A.subs(u_, (1 + sp.sqrt(1+t_**2))/t_)
    ser = sp.series(At, t_, 0, 8).removeO()
    print(f"A_{j}(w) = " + " + ".join(f"({sp.factor(ser.coeff(t_, k))}) w^-{k}" for k in range(1, 8) if ser.coeff(t_, k) != 0) + " + O(w^-8)")
OT = OuterTheta()
def g2(z, X):   # w A_2
    w = (1 - z*z)/(2*z)
    Lt = ((1-z)/(1+z)).log() + 2*z
    return OT.Bval(2, z, X) + w*OT.lam(2, X)*Lt
def g3(z, X):   # A_3 / zeta^4
    w = (1 - z*z)/(2*z)
    Lt = ((1-z)/(1+z)).log() + 2*z + 2*z**3/3
    return (OT.Bval(3, z, X)/w**2 + OT.lam(3, X)*Lt)/z**4
# grid check of the image radius
mx = 0
for i in range(2001):
    for k in range(101):
        y = 0.5*k/100; t = math.sqrt(max(0, 1 - y*y)) + 30*(i/2000)**2*0 + 40*(i/2000)**3
        w = complex(t, y); z = cmath.sqrt(1+w*w) - w; mx = max(mx, abs(z))
print(f"max |zeta| over {{|w|>=1, |Im w|<=1/2, Re w>=0}} (grid) = {mx:.4f}  (< 0.45)")
R = arb(45)/100
for key, Xr in (('n=4', (8.8, 9.0)), ('n=0', (0.95, 1.0))):
    X = acb(arb((Xr[0]+Xr[1])/2, (Xr[1]-Xr[0])/2))
    out = []
    for gname, gf in (('|w A_2|', g2), ('|A_3/zeta^4|', g3)):
        B = arb(0); N = 512
        for i in range(N):
            ph = (2*i+1)*pi/N; r = R*pi/N
            c = acb(R)*acb(0, ph).exp(); rr = float((r + c.real.rad() + c.imag.rad()).upper())*(1+1e-9)
            Z = acb(arb(c.real.mid(), rr), arb(c.imag.mid(), rr))
            v = abs(gf(Z, X)).upper()
            if v > B: B = arb(v)
        out.append(f"sup_(|zeta|<=0.45) {gname} <= {B.upper().str(4)}")
    print(f"{key}, X in {Xr}: " + ";  ".join(out))
print("Hence for |w| >= 1, |Im w| <= 1/2, Re w >= 0 (|zeta| <= 0.45, |w zeta| = |1-zeta^2|/2 <= 0.602):")
print("   |A_2(w)| <= a_2/|w|,   |A_3(w)| <= a_3 |zeta|^4 <= a_3 (0.602)^4 / |w|^4.")
