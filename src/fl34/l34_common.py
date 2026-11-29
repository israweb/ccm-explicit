import os, math, sys
os.environ['ONLYH']='1'
import cert2
from flam2 import FL2, fl
from flint import arb, acb, arb_poly, ctx
import mpmath as mp
mp.mp.dps = 450
def A2M(x):   # arb/acb midpoint -> mp
    if isinstance(x, acb): return mp.mpc(A2M(x.real), A2M(x.imag))
    return mp.mpf(x.mid().str(440, radius=False))
class Pro:
    def __init__(self, lam2):
        self.f = FL2(lam2); g = cert2._G; ctx.prec = self.f.prec
        self.lam2 = lam2; self.lam = mp.sqrt(lam2); self.c = 2*mp.pi*lam2
        self.Ml = g['Ml']; Ml = self.Ml
        Pl = [arb_poly([1]), arb_poly([0,1])]
        for n in range(1, 2*Ml-1): Pl.append((arb_poly([0,2*n+1])*Pl[n] - Pl[n-1]*n)*(arb(1)/(n+1)))
        self.x = {}; self.b = {}; self.I = {}
        for n, v in ((0, g['vecs'][0]), (4, g['vecs'][1])):
            self.x[n] = [A2M(a) for a in v]
            pol = arb_poly([0])
            for i in range(Ml): pol = pol + Pl[2*i]*(v[i]*(arb(2*i)+arb(1)/2).sqrt())
            self.b[n] = [A2M(pol[2*j]) for j in range(Ml)]
            self.I[n] = self.x[n][0]*mp.sqrt(2)          # int_{-1}^{1} p_n dt
        self.a = [A2M(a) for a in self.f.a]              # h(t)=I0 p4 - I4 p0 monomial coeffs
        # physical: psi_n(x)=lam^{-1/2} p_n(x/lam); h_phys(x)=h(x/lam)
        self.polys = {0: (self.lam**-0.5, self.b[0]), 4: (self.lam**-0.5, self.b[4]), 'h': (mp.mpf(1), self.a)}
    def ev(self, key, x):   # physical value of function key at real/complex x
        A, b = self.polys[key]; t = mp.mpf(x)/self.lam; t2 = t*t
        return A*mp.polyval(b[::-1], t2)
    def PhiBessel(self, n, y, deriv=False):
        """Phi_n(y)=int psi_n e^{-2 pi i x y}dx, n in (0,4) via Legendre/Bessel. returns (Phi, dPhi/dy) """
        om = 2*mp.pi*self.lam*mp.mpf(y); K = 2*self.Ml
        if om == 0: raise ValueError
        s_, c_ = mp.sin(om), mp.cos(om)
        j = [s_/om, s_/om**2 - c_/om]
        for k in range(1, K): j.append((2*k+1)/om*j[k] - j[k-1])
        xs = self.x[n]; tot = mp.mpf(0); dtot = mp.mpf(0)
        for i in range(self.Ml):
            k = 2*i; w = xs[i]*mp.sqrt(2*i+mp.mpf(1)/2)*(-1)**i
            tot += w*j[k]
            if deriv: dtot += w*((j[k-1] - (k+1)/om*j[k]) if k>=1 else -j[1])
        pre = 2*mp.sqrt(self.lam)
        return pre*tot, pre*dtot*2*mp.pi*self.lam
    def Phi_h(self, y):
        P0 = self.PhiBessel(0, y)[0]; P4 = self.PhiBessel(4, y)[0]
        return self.I_phys(0)*P4 - self.I_phys(4)*P0
    def I_phys(self, n): return self.I[n]*mp.sqrt(self.lam)   # int psi_n dx
    def chi(self, n):
        c = float(self.c); ks = [2*i for i in range(self.Ml)]
        import numpy as np
        ks = np.array(ks, float); dd = ks*(ks+1)+c*c*(2*ks*(ks+1)-1)/((2*ks+3)*(2*ks-1)); oo = c*c*(ks+1)*(ks+2)/((2*ks+3)*np.sqrt((2*ks+1)*(2*ks+5)))
        w = np.linalg.eigvalsh(np.diag(dd)+np.diag(oo[:-1],1)+np.diag(oo[:-1],-1)); return w[n//2]
    # closed-form Fourier tail T_f(s) = sum_k int_lam^inf Phi_f(k v) v^{-s} dv  (analytic continuation), f = polys[key]
    def T(self, key, s):
        A, a = self.polys[key]; lam = self.lam; s = mp.mpmathify(s)
        Mf = lambda s_: A*lam**s_*sum(aj/(2*j+s_) for j, aj in enumerate(a))
        def Inc(y, s_):
            return A*sum(aj*y**(2*j+s_)*lam**(-2*j)/(2*j+s_) for j, aj in enumerate(a))
        W = sum(mp.mpf(m)**(-s)*(Mf(s)-Inc(mp.mpf(m)/lam, s)) for m in range(1, self.lam2+1))
        f0 = A*a[0]; Phi0 = 2*Mf(1)
        return mp.zeta(s)*Mf(s) - W + f0*lam**(-s)/(2*s) - Phi0*lam**(1-s)/(2*(s-1))
