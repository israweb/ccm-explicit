import sys, math
sys.path.insert(0,'.')
from flam2 import FL2
from tableD import Wz
f = FL2(3); h0 = float(f.a[0].mid())
tau = 50*h0; Wv = Wz(f, complex(0, 0.5 - tau)); Wr = Wv + h0/(2*tau)
print("lam2=3 h0=%.6e  W_reg(i/2) ~ %s  (2/sqrt3=%.6f)" % (h0, Wr, 2/math.sqrt(3)))
tz = h0/(2*Wr.real); print("predicted zero tau* = h0/(2 W_reg) = %.6e ; (sqrt3/4)h0 = %.6e" % (tz, math.sqrt(3)/4*h0))
for k in (0.9, 0.99, 1.0, 1.01, 1.1):
    print("  tau = %.2f tau*:  W = %s" % (k, Wz(f, complex(0, 0.5 - k*tz))))
