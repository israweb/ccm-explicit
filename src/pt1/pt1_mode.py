# pt1_mode.py -- odd prolate mode Psi_1 on [-1,1] (normalised), as odd polynomial sum a_j y^{2j+1} with arb coefficients;
# m(s) = int_0^1 Psi_1 y^{s-1} dy = sum a_j/(2j+1+s);  Wt(s) = lam^{s-1/2} pi^{(s+1)/2} m(s)/Gamma((s+1)/2)  (odd normalisation),
# W^(d)(z) = (Wt(s)+Wt(1-s))/(2 sqrt d).  Code of the eigen-solver copied from p7_lib.P7 (c given directly).
import math, numpy as np
from flint import arb, acb, ctx, fmpq_poly
class Odd:
    def __init__(self, lam2, prec=None, mode=0):
        c = 2*math.pi*lam2; self.c = c; self.lam2 = lam2
        prec = prec or int(30*c + 1200); ctx.prec = prec; self.prec = prec
        cA = arb.pi()*2*arb(lam2); self.cA = cA
        Ml = int((c+160)/2)+1; ks = [2*i+1 for i in range(Ml)]
        D = [arb(k)*(k+1)+cA*cA*(2*arb(k)*(k+1)-1)/((2*k+3)*(2*k-1)) for k in ks]
        O = [cA*cA*arb(k+1)*(k+2)/((2*k+3)*(arb((2*k+1)*(2*k+5))).sqrt()) for k in ks]
        d = np.array([float(x.mid()) for x in D]); o = np.array([float(x.mid()) for x in O[:-1]])
        w, V = np.linalg.eigh(np.diag(d)+np.diag(o, 1)+np.diag(o, -1))
        th = arb(float(w[mode])); xx = [arb(float(a)) for a in V[:, mode]]
        for it in range(18):
            cp = [arb(0)]*Ml; dp = [arb(0)]*Ml; b0 = D[0]-th; cp[0] = (O[0]/b0).mid(); dp[0] = (xx[0]/b0).mid()
            for i in range(1, Ml):
                den = (D[i]-th)-O[i-1]*cp[i-1]
                if i < Ml-1: cp[i] = (O[i]/den).mid()
                dp[i] = ((xx[i]-O[i-1]*dp[i-1])/den).mid()
            y = [arb(0)]*Ml; y[-1] = dp[-1]
            for i in range(Ml-2, -1, -1): y[i] = (dp[i]-cp[i]*y[i+1]).mid()
            nr = sum(a*a for a in y).sqrt(); xx = [(a/nr).mid() for a in y]
            Jx = [D[i]*xx[i]+(O[i]*xx[i+1] if i+1 < Ml else 0)+(O[i-1]*xx[i-1] if i > 0 else 0) for i in range(Ml)]
            th = sum(a*b for a, b in zip(xx, Jx)).mid()
        self.chi = th; self.X = th/cA; self.xx = xx; self.ks = ks; self.Ml = Ml
        P = [fmpq_poly([1]), fmpq_poly([0, 1])]
        for n in range(1, ks[-1]+1): P.append(((2*n+1)*fmpq_poly([0, 1])*P[n]-n*P[n-1])/(n+1))
        a = [arb(0)]*Ml
        for i, k in enumerate(ks):
            wk = xx[i]*(arb(2*k+1)/2).sqrt(); co = P[k].coeffs()
            for j in range(Ml):
                e = 2*j+1
                if e <= k and co[e] != 0: a[j] += wk*arb(co[e])
        # sign convention: Psi_1'(0) = a_0 > 0  (=> Hermite limit W -> +2^{1/4} sqrt(pi/d))
        if a[0] < 0: a = [-x for x in a]; self.xx = [-x for x in xx]
        self.a = a; self.lnlam = arb(lam2).log()/2
    def m(self, s):
        s = acb(s); t = acb(0)
        for j in range(self.Ml): t += self.a[j]/(acb(2*j+1)+s)
        return t
    def Wt(self, s):
        s = acb(s); return ((s-acb(0.5))*self.lnlam).exp()*(acb(arb.pi())**((s+1)/2))*self.m(s)/((s+1)/2).gamma()
    def W(self, z, d=1):
        z = acb(z); s = acb(0.5)+acb(0, 1)*z
        return (self.Wt(s)+self.Wt(1-s))/(2*arb(d).sqrt())
