# DH analogue of FL2: Phi(z)=lam^{s} sum_{n<=M} a(n) n^{-s} int_{n/lam^2}^1 g(y)y^{s-1}dy, s=1/2+iz
#   = lam^{iz} Z^DH Mh - lam^{-iz} T^DH ,  Z^DH=sum a(n)n^{-1/2-iz}, T^DH uses S_j=sum a(n) n^{2j}
import math, sys, os
from flam2 import FL2, fl, M_
from flint import arb, acb, ctx, fmpz
class FLDH(FL2):
    def __init__(self, lam2, prec=None, which='a', twist=True):
        super().__init__(lam2, prec, which); ctx.prec = self.prec
        k = (((10-2*arb(5).sqrt()).sqrt())-2)/(arb(5).sqrt()-1)
        am = [arb(0), arb(1), k, -k, arb(-1)]
        self.an = [am[n % 5] if twist else arb(1) for n in range(1, self.M+1)]
        Ml = len(self.a); l2 = arb(lam2)
        S = [sum((self.an[n-1]*arb(n)**(2*j) for n in range(1, self.M+1)), arb(0)) for j in range(Ml)]
        self.C = [self.a[j]*S[j]/(self.lam.sqrt()*l2**(2*j)) for j in range(Ml)]
        self.rs = [self.an[n]/arb(n+1).sqrt() for n in range(self.M)]
if __name__ == "__main__":
    f = FLDH(13, twist=False); g = FL2(13)
    print(fl(f.Fr(100.3)), fl(g.Fr(100.3)))
