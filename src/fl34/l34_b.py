import time,sys
from l34_common import *
lam2=int(sys.argv[1]); P=Pro(lam2); lam=P.lam; c=P.c
z52=mp.zeta(mp.mpf(5)/2)
info={}
for n in (0,4):
    mu=P.I_phys(n)/P.ev(n,0); info[n]=dict(mu=mu, d=mp.sqrt(1-mu**2), Phil=abs(P.PhiBessel(n,lam)[0]))
    print(f"lam2={lam2} c={float(c):.2f} n={n} chi={P.chi(n):.1f} (c^2/2={float(c*c/2):.0f}) 1-mu^2={mp.nstr(1-mu**2,5)} |Phi_n(lam)|={mp.nstr(info[n]['Phil'],5)}")
def bound(Re, s, d, Phil, C0=3):
    a=abs(s)
    t1 = z52*(a+7)**2/(2*mp.sqrt(2)*mp.pi**2*mp.sqrt(2*Re+3)*lam**(mp.mpf(7)/2+Re))*d
    t2 = lam**(-1-Re)*(1+(a+4)/lam**2)*Phil
    return t1, C0*t2, t2
worst={}
rows=[]
for Re in (-0.5,0.5,1.5):
    for fr in (0,0.25,0.5,0.9):
        s=mp.mpc(Re, fr*float(c))
        Tv={k:P.T(k,s) for k in (0,4,'h')}
        for key in (0,4,'h'):
            if key!='h': t1,t2c,t2=bound(Re,s,info[key]['d'],info[key]['Phil'])
            else:
                I0,I4=abs(P.I_phys(0)),abs(P.I_phys(4)); b0=bound(Re,s,info[0]['d'],info[0]['Phil']); b4=bound(Re,s,info[4]['d'],info[4]['Phil'])
                t1=I0*b4[0]+I4*b0[0]; t2c=I0*b4[1]+I4*b0[1]; t2=I0*b4[2]+I4*b0[2]
            val=abs(Tv[key]); B=t1+t2c
            c0need=(val-t1)/t2 if val>t1 else 0
            rows.append((key,Re,fr,val,B,val/B,c0need,t1,t2c))
            print(f"  n={key!s:>1} Re s={Re:5.1f} Im s={fr:4.2f}c  |T|={mp.nstr(val,4)} bound={mp.nstr(B,4)} ratio={mp.nstr(val/B,3)}  [term1={mp.nstr(t1,3)} term2(C0=3)={mp.nstr(t2c,3)}] min C0 needed={mp.nstr(c0need,3)}")
for key in (0,4,'h'):
    print("  max ratio",key, mp.nstr(max(r[5] for r in rows if r[0]==key),4))
# pointwise
print("pointwise bounds, t in [2,50]")
for n in (0,4):
    Pl=info[n]['Phil']; mp1=mp2=0; arg1=arg2=None
    dt=mp.mpf(1)/50
    t=mp.mpf(2)
    while t<=50:
        Ph,dPh=P.PhiBessel(n,t*lam,deriv=True)
        r1=abs(Ph)*t/(4*Pl); r2=abs(dPh)*t/(8*mp.pi*lam*Pl)
        if r1>mp1: mp1,arg1=r1,t
        if r2>mp2: mp2,arg2=r2,t
        t+=dt
    print(f"  n={n}: max |Phi(t lam)| t/(4|Phi(lam)|) = {mp.nstr(mp1,4)} at t={mp.nstr(arg1,4)};  max |Phi'(t lam)| t/(8 pi lam |Phi(lam)|) = {mp.nstr(mp2,4)} at t={mp.nstr(arg2,4)}")
