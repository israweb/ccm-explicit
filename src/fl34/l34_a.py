import time,sys
from l34_common import *
lam2=int(sys.argv[1]); P=Pro(lam2); lam=P.lam; c=P.c; f=P.f
def saw(th): th = th - 2*mp.pi*mp.floor(th/(2*mp.pi)); return (mp.pi-th)/2
print("== pointwise Poisson: sum_{m>=1}Phi_f(m v) = u S(u) + u f(0)/2 - Phi_f(0)/2, u=1/v  (jump via saw + g-sum, M terms)")
for key in (0,4,'h'):
    A,a=P.polys[key]; fl_=P.ev(key,lam); f0=P.ev(key,0)
    Phi = (lambda y,key=key: P.PhiBessel(key,y)[0]) if key!='h' else P.Phi_h
    Phi0 = 2*A*lam*sum(aj/(2*j+1) for j,aj in enumerate(a))
    for vf in (1.33, 1.77, 2.17):
        v = vf*lam; u = 1/v; M=400
        S = sum(P.ev(key, m*u) for m in range(1, int(lam/u)+1) if m*u < lam)
        rhs = u*S + u*f0/2 - Phi0/2
        gs = sum(Phi(m*v) - fl_*mp.sin(2*mp.pi*lam*m*v)/(mp.pi*m*v) for m in range(1,M+1))
        lhs = gs + fl_*saw(2*mp.pi*lam*v)/(mp.pi*v)
        print(key, vf, "lhs",mp.nstr(lhs,8),"rhs",mp.nstr(rhs,8),"rel diff",mp.nstr(abs(lhs-rhs)/abs(rhs),3), "  (g-sum alone", mp.nstr(gs,4),")")
print("== R(z) from code vs P_lam - 1/2[T_h(s)+T_h(1-s)];  and F = W Xi + R")
h0=P.ev('h',0)
def Rcode(z):
    out=0
    for ss,sg in ((mp.mpc(0.5,z),0),):
        pass
    def RG(zz):  # R_G(s) at s=1/2+i zz
        Z,Mh,T,p = f.parts(zz); s=acb(0.5,zz)
        return A2M((s.zeta()-Z)*p*Mh + T/p)
    return -(RG(z)+RG(-z))/2     # 1-s <-> -z
for z in (0.0, 14.134725, 0.5*float(c), float(c), 3*float(c)):
    zz=mp.mpf(z); s=mp.mpc(0.5,zz)
    Rc=Rcode(z)
    Pl = h0/4*(lam**(-s)/s + lam**(s-1)/(1-s))
    Tid = -(P.T('h',s)+P.T('h',1-s))/2
    Rid = Pl+Tid
    # W Xi
    g_ = lambda s_: s_*(s_-1)/2*mp.pi**(-s_/2)*mp.gamma(s_/2)
    Mh_ = lambda s_: lam**s_*sum(aj/(2*j+s_) for j,aj in enumerate(P.a))
    W = (Mh_(s)/g_(s)+Mh_(1-s)/g_(1-s))/2; Xi=g_(s)*mp.zeta(s)
    Fv = A2M(f.F(z)) if z!=0 else A2M(f.F(z))
    print(f"z={z:9.3f} |R|={mp.nstr(abs(Rc),5)} |P_lam|={mp.nstr(abs(Pl),4)} |R-P|={mp.nstr(abs(Rc-Pl),5)}  |(R-Rid)|={mp.nstr(abs(Rc-Rid),3)}  rel={mp.nstr(abs(Rc-Rid)/abs(Rc-Pl),3)}  |F-(W Xi+R)|={mp.nstr(abs(Fv-(W*Xi+Rc)),3)} |F|={mp.nstr(abs(Fv),4)}")
