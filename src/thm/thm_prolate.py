# thm_prolate.py -- independent evaluator of even prolate functions on [-lam, lam] (Legendre expansion, mpmath).
# Conventions of theorem_convergence.md:  c = 2 pi lam^2, eps = 1/lam^2,
#   P_lam = -d/dx((lam^2-x^2) d/dx) + 4 pi^2 lam^2 x^2,  A_eps = P_lam/lam^2,  E_n = chi_n/lam^2,
#   (Q f)(y) = int_{-lam}^{lam} f(x) e^{2 pi i x y} dx,  Q psi_n = mu_n psi_n,  psi_n(0) > 0, ||psi_n||_{L2(-lam,lam)} = 1.
import mpmath as mp

class Prolate:
    def __init__(self, lam2, nk=None, dps=60):
        mp.mp.dps = dps
        self.lam2 = mp.mpf(lam2); self.lam = mp.sqrt(self.lam2); self.c = 2*mp.pi*self.lam2; c2 = self.c**2
        if nk is None: nk = int(float(self.c)/2) + 60          # number of even Legendre indices
        self.ks = [2*j for j in range(nk)]; n = nk
        A = mp.matrix(n, n)
        for i, k in enumerate(self.ks):
            A[i, i] = k*(k+1) + c2*mp.mpf(2*k*k+2*k-1)/((2*k-1)*(2*k+3))
            if i+1 < n:
                v = c2*mp.mpf((k+1)*(k+2))/((2*k+3)*mp.sqrt(mp.mpf((2*k+1)*(2*k+5))))
                A[i, i+1] = v; A[i+1, i] = v
        E, Qm = mp.eigsy(A)
        self.chi = [E[i] for i in range(n)]                     # chi_{2j}, ascending
        self.beta = []
        for j in range(n):
            b = [Qm[i, j] for i in range(n)]
            s0 = sum(b[i]*mp.sqrt(self.ks[i]+mp.mpf(1)/2)*mp.legendre(self.ks[i], 0) for i in range(n))
            if s0 < 0: b = [-x for x in b]
            self.beta.append(b)
    def E(self, j): return self.chi[j]/self.lam2                 # eigenvalue of A_eps for psi_{2j}
    def psi(self, j, x):                                         # psi_{2j}(x), |x| <= lam, L2(-lam,lam)-normalised
        t = mp.mpf(x)/self.lam; b = self.beta[j]
        return sum(b[i]*mp.sqrt(self.ks[i]+mp.mpf(1)/2)*mp.legendre(self.ks[i], t) for i in range(len(b)) if abs(b[i]) > mp.mpf(10)**(-mp.mp.dps+5))/mp.sqrt(self.lam)
    def Psi1(self, j):                                           # Psi_{2j}(1), normalisation on [-1,1]
        b = self.beta[j]; return sum(b[i]*mp.sqrt(self.ks[i]+mp.mpf(1)/2) for i in range(len(b)))
    def I(self, j):                                              # int psi_{2j}
        return self.lam**mp.mpf(0.5)*mp.sqrt(2)*self.beta[j][0]
    def mu(self, j): return self.I(j)/self.psi(j, 0)             # I_n = mu_n psi_n(0)
    def fourier(self, j, y):                                     # int_{-lam}^{lam} psi_{2j}(x) e^{2 pi i x y} dx  (real, y real)
        w = self.c*mp.mpf(y)/self.lam; b = self.beta[j]; s = 0
        for i, k in enumerate(self.ks):
            if abs(b[i]) < mp.mpf(10)**(-mp.mp.dps+5): continue
            jk = mp.sqrt(mp.pi/(2*w))*mp.besselj(k+mp.mpf(1)/2, w) if w != 0 else (1 if k == 0 else 0)
            s += b[i]*mp.sqrt(k+mp.mpf(1)/2)*2*(-1)**(k//2)*jk
        return mp.sqrt(self.lam)*s
    def mellin01(self, j, s):                                    # int_0^1 Psi_{2j}(t) t^{s-1} dt
        b = self.beta[j]; tot = 0
        for i, k in enumerate(self.ks):
            if abs(b[i]) < mp.mpf(10)**(-mp.mp.dps+5): continue
            tot += b[i]*mp.sqrt(k+mp.mpf(1)/2)*mp.sqrt(mp.pi)*2**(-s)*mp.gamma(s)*mp.rgamma((s-k+1)/2)*mp.rgamma((s+k)/2+1)
        return tot
    def mellin(self, j, s): return self.lam**(s-mp.mpf(1)/2)*self.mellin01(j, s)   # int_0^lam psi_{2j} x^{s-1} dx
    # h = I0 psi4 - I4 psi0  (indices j=0 -> psi_0, j=2 -> psi_4)
    def h(self, x): return self.I(0)*self.psi(2, x) - self.I(2)*self.psi(0, x)
    def hhat(self, y): return self.I(0)*self.fourier(2, y) - self.I(2)*self.fourier(0, y)
    def Mh(self, s): return self.I(0)*self.mellin(2, s) - self.I(2)*self.mellin(0, s)

def g_fac(s): return s*(s-1)/2*mp.pi**(-s/2)*mp.gamma(s/2)
def Xi(z): s = mp.mpf(1)/2 + 1j*z; return g_fac(s)*mp.zeta(s)
def W_of(P, z):
    s = mp.mpf(1)/2 + 1j*mp.mpc(z); return (P.Mh(s)/g_fac(s) + P.Mh(1-s)/g_fac(1-s))/2

def hermite_phi(n, x):
    return 2**mp.mpf(0.25)/mp.sqrt(2**n*mp.factorial(n))*mp.hermite(n, mp.sqrt(2*mp.pi)*x)*mp.exp(-mp.pi*x**2)
