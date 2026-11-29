# Fast exact evaluator (identity suggested by Gemini, verified by derivation):
#   Phi(z) = int_0^L k(t) e^{iz(t-L/2)} dt = lam^{iz} Z_M(z) Mh(z) - lam^{-iz} T(z),  F(z) = (Phi(z)+Phi(-z))/2
#   Z_M = sum_{n<=M} n^{-1/2-iz}, Mh = sum_j lam^{1/2} a_j/(2j+1/2+iz), T = sum_j lam^{-1/2-4j} a_j S_j(M)/(2j+1/2+iz), M = floor(lam2)
import os, sys, math, time
os.environ['ONLYH'] = '1'
import cert2
from flint import arb, acb, ctx, fmpz
import mpmath as mp
M_ = lambda x: x.mid()
fl = lambda a: float(mp.mpf(a.mid().str(25, radius=False)))
class FL2:
    def __init__(self, lam2, prec=None, which='a'):
        if prec is None: prec = int(max(1000, 45*lam2 + 500))
        self.prec = prec; cert2.theorem(lam2, prec=prec, Mextra=max(90, int(2.6*lam2)+50)); ctx.prec = prec   # Legendre length > 5.65*lam2 (Gemini's criterion)
        g = cert2._G; self.a = [M_(x) for x in g[which]]; self.L = g['L']; self.lam = g['lam']; self.lam2 = lam2; Ml = g['Ml']
        self.M = int(math.floor(lam2 + 1e-12)); l2 = arb(lam2); self.lnlam = self.L/2
        self.beta = [arb(2*j)+arb(1)/2 for j in range(Ml)]
        self.B = [self.lam.sqrt()*self.a[j] for j in range(Ml)]
        S = [arb(sum(fmpz(n)**(2*j) for n in range(1, self.M+1))) for j in range(Ml)]
        self.C = [self.a[j]*S[j]/(self.lam.sqrt()*l2**(2*j)) for j in range(Ml)]
        self.ln = [arb(n).log() for n in range(1, self.M+1)]; self.rs = [1/arb(n).sqrt() for n in range(1, self.M+1)]
        self.Ncrit = int(2*lam2*math.log(lam2)); self.edge = 2*math.pi*self.Ncrit/fl(self.L)
        self.h1 = sum(self.a); self.kL = self.lam.sqrt()*self.h1
    def parts(self, z):
        z = acb(z); iz = acb(0,1)*z; Mh = acb(0); T = acb(0)
        for j in range(len(self.beta)):
            d = 1/(self.beta[j]+iz); Mh += self.B[j]*d; T += self.C[j]*d
        Z = acb(0)
        for n in range(self.M): Z += self.rs[n]*(-iz*self.ln[n]).exp()
        return Z, Mh, T, (iz*self.lnlam).exp()
    def Phi(self, z):
        Z, Mh, T, p = self.parts(z); return p*Z*Mh - T/p
    def F(self, z):
        z = acb(z)
        if z.imag == 0: return acb(self.Phi(z).real)
        return (self.Phi(z)+self.Phi(-z))/2
    def Fr(self, x): return M_(self.Phi(acb(arb(x))).real)
if __name__ == "__main__":
    from flam import FL
    for lam2 in (13,):
        f1 = FL(lam2, prec=1000); f2 = FL2(lam2, prec=1000)
        for z in (14.134725, 200.3, 478.7, 2500.1):
            print(lam2, z, fl(f1.Fr(arb(z))), fl(f2.Fr(z)))
        zc = acb(300.2, 1.3); print("complex:", complex(f1.FB(zc)[0]), complex(f2.F(zc)))
        t0 = time.time(); [f2.Fr(333.3+i) for i in range(200)]; print("ms per eval", (time.time()-t0)/200*1000)
    f = FL2(50); t0 = time.time(); v = [fl(f.Fr(x)) for x in (700.3, 1500.7)]; print("lam2=50 prec", f.prec, v, "ms", (time.time()-t0)/2*1000)
    g = FL2(50, prec=f.prec+1200); print("          prec", g.prec, [fl(g.Fr(x)) for x in (700.3, 1500.7)])
