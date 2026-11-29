# F_lambda(z) = int k_lambda(s) cos(zs) ds on [-L/2,L/2] (closed form, no quadrature), companion B_lambda, zeros, winding, shifted lattice
import os, sys, math, time
os.environ['ONLYH'] = '1'
import cert2
from flint import arb, acb, ctx, fmpz, arb_poly, acb_poly
import mpmath as mp
M_ = lambda x: x.mid()
fl = lambda a: float(mp.mpf(a.mid().str(25, radius=False)))
class FL:
    def __init__(self, lam2, prec=3200, which='a'):
        cert2.theorem(lam2, prec=prec); ctx.prec = prec
        g = cert2._G; self.a = [M_(x) for x in g[which]]; self.L = g['L']; self.lam = g['lam']; self.lam2 = lam2; Ml = g['Ml']
        self.half = self.L/2; lam2a = arb(lam2); isl = 1/self.lam.sqrt()
        self.beta = [arb(2*j)+arb(1)/2 for j in range(Ml)]
        self.pieces = []       # (t1, t2, A_j, E1_j, E2_j, sign of s)
        for m in range(1, lam2):
            ta = (lam2a/(m+1)).log(); tb = (lam2a/m).log()
            Sj = [arb(sum(fmpz(n)**(2*j) for n in range(1,m+1))) for j in range(Ml)]
            Aj = [self.a[j]*Sj[j]/lam2a**(2*j)*isl for j in range(Ml)]
            segs = [(ta,tb)]
            if ta < self.half and tb > self.half: segs = [(ta,self.half),(self.half,tb)]
            for (t1,t2) in segs:
                sg = 1 if not (t2 <= self.half) and not (t1 < self.half) else -1
                self.pieces.append((t1, t2, Aj, [(b*t1).exp() for b in self.beta], [(b*t2).exp() for b in self.beta], sg))
    def J(self, z, sg):       # int over the half s>0 (sg=1) or s<0 (sg=-1) of k(t) e^{iz(t-L/2)} dt
        z = acb(z); iz = acb(0,1)*z; tot = acb(0); den = [1/(b+iz) for b in self.beta]
        for (t1,t2,Aj,E1,E2,s_) in self.pieces:
            if s_ != sg: continue
            p1 = (iz*(t1-self.half)).exp(); p2 = (iz*(t2-self.half)).exp()
            acc = acb(0)
            for j in range(len(Aj)): acc += Aj[j]*(E2[j]*p2 - E1[j]*p1)*den[j]
            tot += acc
        return tot
    def FB(self, z):          # returns F(z), B(z); E = F - iB
        z = acb(z)
        if z.imag == 0:
            jp = self.J(z,1); jm = self.J(z,-1); jpn = jp.conjugate(); jmn = jm.conjugate()
        else:
            jp = self.J(z,1); jm = self.J(z,-1); jpn = self.J(-z,1); jmn = self.J(-z,-1)
        F = (jp+jm+jpn+jmn)/2
        B = ((jp-jpn) - (jm-jmn))/acb(0,2)
        return F, B
    def Fr(self, x):          # real F at real x (exact-midpoint arb)
        return M_(self.FB(arb(x))[0].real)
    def zero(self, lo, hi, it=40):   # secant/bisection refinement on a sign change
        flo, fhi = self.Fr(lo), self.Fr(hi)
        for _ in range(it):
            mid = M_(lo - flo*(hi-lo)/(fhi-flo))
            if not (mid > lo and mid < hi): mid = M_((lo+hi)/2)
            fm = self.Fr(mid)
            if fm == 0: return mid
            if (fm > 0) == (flo > 0): 
                d = mid-lo; lo, flo = mid, fm; 
                t = M_(lo + 2*d) if False else None
            else: hi, fhi = mid, fm
            if abs(fl(hi-lo)) < 1e-200*max(1,abs(fl(hi))): break
            # Illinois step to avoid stagnation
            mid2 = M_((lo+hi)/2); f2 = self.Fr(mid2)
            if (f2 > 0) == (flo > 0): lo, flo = mid2, f2
            else: hi, fhi = mid2, f2
        return M_(lo - flo*(hi-lo)/(fhi-flo))
if __name__ == "__main__":
    lam2 = int(sys.argv[1]); t0 = time.time(); f = FL(lam2); print("setup", round(time.time()-t0,1), "s; pieces", len(f.pieces))
    t0 = time.time(); v = f.FB(arb(14.134725)); print("real eval", round(time.time()-t0,3), "s", fl(v[0].real), fl(v[1].real))
    t0 = time.time(); v = f.FB(acb(14.134725, 1)); print("complex eval", round(time.time()-t0,3), "s")
    ctx.prec = 1600; g = FL(lam2, prec=1600); w = g.FB(arb(14.134725)); print("prec 1600:", fl(w[0].real), " prec 3200:", fl(v[0].real) if False else "")
