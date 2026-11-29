# Faithful DH construction. g(y)=odd prolate (finite sine-transform eigenfunction) on [0,1], c=2*pi*N/5.
# Phi(z)=sqrt(N)^s sum_{n<=N} a(n) n^{-s} int_{n/N}^1 g(y) y^{s-1} dy, s=1/2+iz.
import math, sys, numpy as np
from flint import arb, acb, ctx, fmpq_poly, fmpq
class DH:
    def __init__(self, N, prec=None, twist=True, mode=0, scale5=True):
        self.N=N; prec=prec or int(45*N+800); ctx.prec=prec; self.prec=prec
        c = 2*math.pi*N/(5 if scale5 else 1); self.c=c; cA=arb.pi()*2*N/(5 if scale5 else 1)
        Ml=int((c+160)/2)+1; ks=[2*i+1 for i in range(Ml)]
        D=[arb(k)*(k+1)+cA*cA*(2*arb(k)*(k+1)-1)/((2*k+3)*(2*k-1)) for k in ks]
        O=[cA*cA*arb(k+1)*(k+2)/((2*k+3)*(arb((2*k+1)*(2*k+5))).sqrt()) for k in ks]
        d=np.array([float(x.mid()) for x in D]); o=np.array([float(x.mid()) for x in O[:-1]])
        w,V=np.linalg.eigh(np.diag(d)+np.diag(o,1)+np.diag(o,-1))
        th=arb(float(w[mode])); xx=[arb(float(a)) for a in V[:,mode]]; self.theta=th
        for it in range(18):   # inverse iteration, Thomas algorithm, midpoints
            cp=[arb(0)]*Ml; dp=[arb(0)]*Ml; b0=D[0]-th; cp[0]=(O[0]/b0).mid(); dp[0]=(xx[0]/b0).mid()
            for i in range(1,Ml):
                den=(D[i]-th)-O[i-1]*cp[i-1]
                if i<Ml-1: cp[i]=(O[i]/den).mid()
                dp[i]=((xx[i]-O[i-1]*dp[i-1])/den).mid()
            y=[arb(0)]*Ml; y[-1]=dp[-1]
            for i in range(Ml-2,-1,-1): y[i]=(dp[i]-cp[i]*y[i+1]).mid()
            nr=sum(a*a for a in y).sqrt(); xx=[(a/nr).mid() for a in y]
            Jx=[D[i]*xx[i]+(O[i]*xx[i+1] if i+1<Ml else 0)+(O[i-1]*xx[i-1] if i>0 else 0) for i in range(Ml)]
            th=sum(a*b for a,b in zip(xx,Jx)).mid()
        self.theta=th; self.res=float(abs(max((abs(Jx[i]-th*xx[i]) for i in range(Ml)),key=lambda q:q.mid().abs_upper() if hasattr(q.mid(),'abs_upper') else float(q.mid())).mid()))
        # Legendre -> monomial
        P=[fmpq_poly([1]),fmpq_poly([0,1])]
        for n in range(1,ks[-1]+1): P.append(((2*n+1)*fmpq_poly([0,1])*P[n]-n*P[n-1])/(n+1))
        a=[arb(0)]*Ml   # a[j] coefficient of y^{2j+1}
        for i,k in enumerate(ks):
            wk=xx[i]*(arb(2*k+1)/2).sqrt(); co=P[k].coeffs()
            for j in range(Ml):
                e=2*j+1
                if e<=k and co[e]!=0: a[j]+=wk*arb(co[e])
        self.a=a; self.Ml=Ml
        # normalise sign: g(1)>0
        g1=sum(a); 
        if g1<0: self.a=a=[-x for x in a]
        self.g1=g1.abs_upper() if hasattr(g1,'abs_upper') else g1
        kk=(((10-2*arb(5).sqrt()).sqrt())-2)/(arb(5).sqrt()-1); am=[arb(0),arb(1),kk,-kk,arb(-1)]
        self.an=[(am[n%5] if twist else arb(1)) for n in range(1,N+1)]
        self.beta=[arb(2*j+1) for j in range(Ml)]
        self.lnN=arb(N).log(); self.ln=[arb(n).log() for n in range(1,N+1)]
        self.S=[sum((self.an[n-1]*arb(n)**(2*j+1) for n in range(1,N+1)),arb(0)) for j in range(Ml)]
    def Phi(self,z):
        z=acb(z); iz=acb(0,1)*z; s=acb(0.5)+iz; Ml=self.Ml
        Mh=acb(0);T=acb(0)
        for j in range(Ml):
            d=1/(self.beta[j]+s); Mh+=self.a[j]*d; T+=self.a[j]*self.S[j]/arb(self.N)**(2*j+1)*d
        Z=sum((self.an[n]*(-s*self.ln[n]).exp() for n in range(self.N)),acb(0))
        lam_s=(s*self.lnN/2).exp(); Ns=(-s*self.lnN).exp()
        return lam_s*(Z*Mh - Ns*T)
    def F(self,z,sign=1):
        z=acb(z); return (self.Phi(z)+sign*self.Phi(-z))/2
    def Fr(self,x,sign=1):
        v=self.F(acb(arb(x)),sign); return v
if __name__=="__main__":
    N=int(sys.argv[1]); d=DH(N); print("theta",d.theta.mid().str(15,radius=False),"res",d.res)
    for x in (10.3,30.1,60.2): print(x, d.F(x), d.F(x,-1))
