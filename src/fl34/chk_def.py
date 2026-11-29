from cert_defect import *
import mpmath as mp
c=40
for n in (0,1):
    ks,x,chi,res=eigvec(c,n,130)
    mp.mp.dps=60
    al=[x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2) for i in range(len(ks))]
    def fh(w): return sum(al[i]*2*mp.sqrt(mp.pi/(2*w))*mp.besselj(ks[i]+0.5,w) for i in range(len(ks)))  # |.| up to phase (all same i^k phase within parity)
    # magnitude: fhat = sum al_k 2 (-i)^k j_k(w); within parity (-i)^k = (-1)^{k/2} or ...
    def fh2(w): return sum(al[i]*2*(-1)**(ks[i]//2)*mp.sqrt(mp.pi/(2*w))*mp.besselj(ks[i]+0.5,w) for i in range(len(ks)))
    pts=[c+k*0.5 for k in range(0,201)]
    I=mp.quad(lambda w: fh2(w)**2, pts)
    print(n, 'outside energy (1/pi) int_c^{c+100}', mp.nstr(I/mp.pi,8), ' fhat(c)=',mp.nstr(fh2(mp.mpf(c)),6), 'fhat(c+100)=',mp.nstr(fh2(mp.mpf(c+100)),6))
