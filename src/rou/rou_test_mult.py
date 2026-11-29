# rou_test_mult.py -- numerical sanity check of the form-(b) multiplier identity at lam2 = 13 (values from g2_num_13.log)
import sys; sys.path.insert(0, '.')
from rou_lib import *
lam2 = 13.0; c = arb(2*math.pi*lam2); nu = 1/c
X0 = acb('0.990789440594'); X4 = acb('8.86636949482')
lnK4c = arb('-2.1286843918'); lnK0c = arb('-0.521020678344')
def lnY3(s, X):
    w = s/(2*c); q = sq1p(w); u = w + q
    Phi = -w*u.log() + q - 1
    return c*Phi + A1(w, X) + nuA23(w, 1/s, nu, X)
def W_b(z):
    s = acb(0.5) + acb(0, 1)*z
    G4 = lnY3(acb(40), X4) - lnY7(4, acb(40), nu); G0 = lnY3(acb(40), X0) - lnY7(0, acb(40), nu)
    def Wt(n, ss): return (lnK4c - G4 + lnY3(ss, X4)).exp() if n == 4 else (lnK0c - G0 + lnY3(ss, X0)).exp()
    W1_0 = (lnK0c + lnY7(0, acb(1), nu)).exp(); W1_4 = (lnK4c + lnY7(4, acb(1), nu)).exp()
    def Wh(ss): return 2*(W1_0*Wt(4, ss) - W1_4*Wt(0, ss))
    # 1-s via conjugation: Y3(1-s) = conj(Y3(1-conj s))
    s2 = acb(1) - s.conjugate()
    Wh1ms = Wh(s2).conjugate()
    return (Wh(s) + Wh1ms)/(s*(s - 1))
for x, y in ((0.5, 0), (0.5, 1), (0.4, 0), (0.3, 1)):
    z = acb(2*float(c.mid())*x, y)
    print(x, y, W_b(z))
print('16 K0 K4 =', (lnK0c + lnK4c).exp()*16, ' 2/sqrt3 =', 2/arb(3).sqrt())
