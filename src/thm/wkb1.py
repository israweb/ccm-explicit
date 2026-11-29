# Hypothesis (from ln W series, leading terms z^2/(16 pi lam^2), 16 z^4/(49152 pi^3 lam^6), 64 z^6/(10485760 pi^5 lam^10)):
#   ln W(4 pi lam^2 x) / (pi lam^2)  ->  S(x) = 2 [ x asin x + sqrt(1-x^2) - 1 ]  = x^2 + x^4/12 + x^6/40 + ...
import sys, math
from flam2 import FL2, fl
from flint import arb, acb, ctx
def g(s): return s*(s-1)/2*(acb(arb.pi())**(-s/2))*(s/2).gamma()
S = lambda x: 2*(x*math.asin(x) + math.sqrt(1-x*x) - 1)
for lam2 in [int(a) for a in sys.argv[1:]] or [13, 20, 30]:
    f = FL2(lam2); out = []
    Z, Mh, T, p = f.parts(0.0); W0 = (p*Mh/g(acb(0.5, 0))).real
    for x in (0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99):
        z = 4*math.pi*lam2*x; Z, Mh, T, p = f.parts(z); W = (p*Mh/g(acb(0.5, z))).real
        r = fl((W/W0).mid() if hasattr(W/W0,'mid') else W/W0)
        out.append((x, math.log(abs(r))/(math.pi*lam2), S(x), math.log(abs(r)) - math.pi*lam2*S(x)))
    print(f"lam2={lam2}  W(0)/(2/sqrt3)={fl(W0)/(2/math.sqrt(3)):.6f}")
    for o in out: print("   x=%.2f  lnW/(pi lam2)=%.6f   S(x)=%.6f   lnW - pi lam2 S = %.4f" % o)
