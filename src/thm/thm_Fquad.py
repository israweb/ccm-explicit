# thm_Fquad.py -- independent check of the window integral F_lam(z) = int_{-ln lam}^{ln lam} k(e^t) cos(z t) dt,
# k(u) = u^{1/2} sum_{n>=1} h(nu), by direct quadrature with h from thm_prolate (Legendre), against FL2 (lam^2 = 5).
import mpmath as mp
from thm_prolate import Prolate
from flam2 import FL2
from flint import acb
P = Prolate(5, dps=40); mp.mp.dps = 30; lam = P.lam; L = mp.log(lam)
hc = {}
def h(x): return P.h(x) if abs(x) <= lam else 0
def k(t):
    u = mp.exp(t); N = int(mp.floor(lam/u)); return mp.sqrt(u)*sum(h(n*u) for n in range(1, N+1))
brk = sorted(set([-L, L] + [mp.log(lam/n) for n in range(1, 6) if -L <= mp.log(lam/n) <= L]))
f = FL2(5)
for z in (mp.mpc(3.1, 0.4), mp.mpc(14.134725, 0), mp.mpc(0, 0.9)):
    Fq = mp.quad(lambda t: k(t)*mp.cos(z*t), brk)
    Ff = complex(f.F(acb(float(z.real), float(z.imag))))
    print("z=%s  quad=%s  FL2=%s  |diff|=%.2e" % (mp.nstr(z, 6), mp.nstr(Fq, 15), Ff, abs(complex(Fq) - Ff)))
