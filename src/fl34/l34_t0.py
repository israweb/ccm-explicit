import time,sys
from l34_common import *
lam2=int(sys.argv[1]); t0=time.time(); P=Pro(lam2); print("init",time.time()-t0)
lam=P.lam; c=P.c
# sanity: Bessel vs poly inside window
for n in (0,4):
    y=0.3*lam; Ph=P.PhiBessel(n,y)[0]; ps=P.ev(n,y); mu=Ph/ps
    mu0=P.I_phys(n)/P.ev(n,0)
    print(n,"mu(y=.3lam)",mp.nstr(mu,15),"mu(0)",mp.nstr(mu0,15),"1-mu^2",mp.nstr(1-mu**2,8),"chi",P.chi(n),"c^2/2",float(c*c/2),"psi(lam)",mp.nstr(P.ev(n,lam),8),"Phi(lam)",mp.nstr(P.PhiBessel(n,lam)[0],8))
# h check: Phi_h vs fourier of poly; compare a to FL2
print("h(lam)",mp.nstr(P.ev('h',lam),8), "Phi_h(lam)", mp.nstr(P.Phi_h(lam),8), "h(0)",mp.nstr(P.ev('h',0),8))
print("e^-c",mp.nstr(mp.exp(-c),6))
