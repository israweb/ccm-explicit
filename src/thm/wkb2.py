# Check of Gemini 20 (Neon): S1(x) = -(9/4) ln((1+sqrt(1-x^2))/2) - (1/4) ln(1-x^2);  beyond the edge: ln|W| ~ pi lam2 (pi x - 2) + oscillation
import sys, math
from flam2 import FL2, fl
from flint import arb, acb, ctx
def g(s): return s*(s-1)/2*(acb(arb.pi())**(-s/2))*(s/2).gamma()
S  = lambda x: 2*(x*math.asin(x) + math.sqrt(1-x*x) - 1)
S1 = lambda x: -2.25*math.log((1+math.sqrt(1-x*x))/2) - 0.25*math.log(1-x*x)
L2 = [13, 20, 30, 45]; xs = (0.1, 0.2, 0.4, 0.6, 0.8, 0.9); D = {}; fs = {}
for lam2 in L2:
    f = FL2(lam2); fs[lam2] = f
    Z, Mh, T, p = f.parts(0.0); W0 = (p*Mh/g(acb(0.5, 0))).real; f.W0 = W0
    for x in xs:
        z = 4*math.pi*lam2*x; Z, Mh, T, p = f.parts(z); W = (p*Mh/g(acb(0.5, z))).real
        D[(lam2, x)] = math.log(abs(fl(W/W0))) - math.pi*lam2*S(x)
print("x     " + "  ".join(f"lam2={l:<3d}" for l in L2) + "   extrap(30,45)   S1 formula")
for x in xs:
    b = (D[(30,x)] - D[(45,x)])/(1/30 - 1/45); a = D[(45,x)] - b/45
    print(f"{x:.1f}  " + "  ".join(f"{D[(l,x)]:.5f}" for l in L2) + f"   {a:.5f}        {S1(x):.5f}")
print("beyond the edge:  x, ln|W/W0| - pi lam2 (pi x - 2), sign(W)")
for lam2 in (13, 30):
    f = fs[lam2]; row = []
    for k in range(0, 31):
        x = 1.0 + 0.01*k; z = 4*math.pi*lam2*x; Z, Mh, T, p = f.parts(z); W = fl((p*Mh/g(acb(0.5, z))).real/f.W0)
        row.append((x, math.log(abs(W)) - math.pi*lam2*(math.pi*x - 2), '+' if W > 0 else '-'))
    print(f" lam2={lam2}: " + " ".join(f"{x:.2f}:{v:.1f}{s}" for x, v, s in row))
