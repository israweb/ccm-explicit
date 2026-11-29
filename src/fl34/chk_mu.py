from cert_defect import *
import mpmath as mp
c=40
for n in (0,1):
    ks,x,chi,res=eigvec(c,n,130)
    C=mp.mpf(c)
    def Psi(t): return sum(x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2)*mp.legendre(ks[i],t) for i in range(len(ks)))
    def Fint(X):  # int_{-1}^1 e^{icXt} Psi(t) dt
        return sum(x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2)*2*(1j)**ks[i]*mp.sqrt(mp.pi/(2*C*X))*mp.besselj(ks[i]+0.5,C*X) for i in range(len(ks)))
    for X in (mp.mpf('0.3'), mp.mpf('0.7')):
        mu=Fint(X)/Psi(X); lam=C*abs(mu)**2/(2*mp.pi)
        print(n, X, mp.nstr(1-lam,10))
