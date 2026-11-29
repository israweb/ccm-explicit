import sys, math
sys.path.insert(0,'.')
from flam2 import FL2
from flint import acb, arb, ctx
from tableD import Wz  # reuse
for lam2 in (3, 5):
    f = FL2(lam2); h0 = float(f.a[0].mid()) if hasattr(f.a[0],'mid') else float(f.a[0])
    zs = complex(0, 0.5 - math.sqrt(3)/4*h0)
    print(f"lam2={lam2} h(0)={h0:.6e}  predicted zero z*=i(1/2 - (sqrt3/4)h0)")
    for dz in (0, 0.2, -0.2, 1.0, 3.0):
        z = complex(0, 0.5 - math.sqrt(3)/4*h0*(1+dz))
        print(f"   z = i(1/2 - (sqrt3/4)h0*{1+dz:.1f}):  |W| = {abs(Wz(f, z)):.4e}")
