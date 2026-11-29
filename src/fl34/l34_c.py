import sys
from l34_common import *
z52=mp.zeta(mp.mpf(5)/2)
for lam2 in [int(a) for a in sys.argv[1:]]:
    P=Pro(lam2); lam=P.lam; c=P.c; f=P.f; cf=float(c)
    info={}
    for n in (0,4):
        mu=P.I_phys(n)/P.ev(n,0); info[n]=(mp.sqrt(1-mu**2), abs(P.PhiBessel(n,lam)[0]), abs(P.I_phys(n)))
    def Bh(Re,s):
        a=abs(s); out=0
        for n,m in ((4,0),(0,4)):
            d,Phil,_=info[n]; Im_=info[m][2]
            t1 = z52*(a+7)**2/(2*mp.sqrt(2)*mp.pi**2*mp.sqrt(2*Re+3)*lam**(mp.mpf(7)/2+Re))*d
            t2 = 3*lam**(-1-Re)*(1+(a+4)/lam**2)*Phil
            out += Im_*(t1+t2)
        return out
    def RG(zz):
        Z,Mh,T,p = f.parts(zz); s=acb(0.5,zz); return A2M((s.zeta()-Z)*p*Mh + T/p)
    h0=P.ev('h',0); ec=mp.exp(-c)
    mx={}; 
    print(f"lam2={lam2} c={cf:.2f} e^-c={mp.nstr(ec,4)} |I0|={mp.nstr(info[0][2],4)} |I4|={mp.nstr(info[4][2],4)} h(lam)={mp.nstr(P.ev('h',lam),5)}")
    worst=0; wr=(0,0,0)
    for im in (-1,0,1):
        for fr in (0,0.1,0.25,0.5,0.75,1.0,1.5,3.0):
            x=fr*cf; z=mp.mpc(x,im); zc=complex(z)
            # R(z) with complex z: use parts at complex z; R=-(RG(s)+RG(1-s))/2, 1-s <-> -z
            def RGc(zz):
                Z,Mh,T,p = f.parts(acb(zz.real,zz.imag)); s=acb(0.5,0)+acb(0,1)*acb(zz.real,zz.imag)
                return A2M((s.zeta()-Z)*p*Mh + T/p)
            R=-(RGc(z)+RGc(-z))/2
            s=mp.mpc(0.5,1)*0+ (mp.mpf(1)/2+1j*z) if False else mp.mpf(0.5)+mp.mpc(0,1)*z
            Pl=h0/4*(lam**(-s)/s+lam**(s-1)/(1-s))
            val=abs(R-Pl)
            Tbd=-(P.T('h',s)+P.T('h',1-s))/2
            err=abs(R-Pl-Tbd)
            B=(Bh(s.real,s)+Bh((1-s).real,1-s))/2+abs(Pl)
            old=(1+abs(z)*lam**-4)*c**mp.mpf(3.75)*ec
            r=lambda e: mp.nstr(val/(c**mp.mpf(e)*ec),4)
            print(f" Im z={im:+d} Re z={fr:4.2f}c |R-P|={mp.nstr(val,4)} /(c^{{9/4}}e^-c)={r(2.25)} /(c^{{11/4}}e^-c)={r(2.75)} /(c^{{15/4}}e^-c)={r(3.75)} ; lemmaBound={mp.nstr(B,4)} ({mp.nstr(B/(c**mp.mpf(2.75)*ec),4)} c^{{11/4}}e^-c) ratio={mp.nstr(val/B,3)} ; old envelope ratio={mp.nstr(val/old,3)}  identity err={mp.nstr(err,2)}")
