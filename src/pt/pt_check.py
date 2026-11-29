import json, numpy as np, mpmath as mp
from flint import acb
mp.mp.dps=30
chi=[0,1,1,-1,1,-1,-1]
L=lambda s,d=0: mp.dirichlet(s,chi,d)
l1=L(1,1)/L(1); l0=L(0,1)/L(0)
print('L(1)',L(1),'expected pi/sqrt7=',mp.pi/mp.sqrt(7)*1 , ' (h=1: 2pi h/(w sqrt7)=pi/sqrt7)')
print("L'/L(1)",l1,"L'/L(0)",l0,"L(0)",L(0))
# independent numeric derivative
h=mp.mpf('1e-8')
print('fd',(L(1+h)-L(1-h))/(2*h)/L(1),(L(h)-L(-h))/(2*h)/L(0))
lm1=l1-mp.euler-1
C=float(mp.log(2*mp.pi)-l0)
print('logDerivMean(1)',lm1,'const coeff',C)
# von Mangoldt
N=10**6
lam=np.zeros(N+1); sp=np.ones(N+1,bool); sp[:2]=False
for p in range(2,N+1):
    pass
sp=np.ones(N+1,bool);sp[:2]=False
for p in range(2,int(N**.5)+1):
    if sp[p]: sp[p*p::p]=False
lam=np.zeros(N+1)
for p in np.nonzero(sp)[0]:
    q=int(p);lp=np.log(p)
    while q<=N: lam[q]=lp; q*=p
n=np.arange(N+1);cv=np.array([0,1,1,-1,1,-1,-1])[n%7].astype(float)
w=lam*(1-cv)
cw=np.cumsum(w);cwn=np.cumsum(w/np.maximum(n,1))
def R1(x):
    k=int(np.floor(x)); return cwn[k]-cw[k]/x-np.log(x)-float(lm1)
# zeros
gz=[float(z.imag) for z in acb.zeta_zeros(1,2000)]
gl=json.load(open('pt_Lzeros.json')) if True else []
gz=np.array(gz);gl=np.array([float(g) for g in gl])
print('zeta zeros',len(gz),gz[-1],' L zeros',len(gl),gl[-1])
def tail(t,T,q):
    f=lambda g: mp.cos(g*t)*mp.log(q*g/(2*mp.pi))/(2*mp.pi)/(g*g+.25)
    return float(2*mp.quadosc(f,[T,mp.inf],omega=t))
res=[]
for t in range(3,9):
    Jz=2*np.sum(np.cos(gz*t)/(.25+gz**2)); Jc=2*np.sum(np.cos(gl*t)/(.25+gl**2))
    tz=tail(t,gz[-1],1); tc=tail(t,gl[-1],7)
    Jz2=Jz+tz;Jc2=Jc+tc
    x=np.exp(t); lhs=R1(x)
    # R1 from sum_{n<=x} ... exact at x non-integer
    rhs0=np.exp(-t/2)*(Jz2-Jc2); rhs=rhs0+C*np.exp(-t)
    resid=lhs-rhs
    # also tail sensitivity
    print(t,'lhs %.8f rhs0 %.8f rhs %.8f resid %.3e e^-2t %.3e ratio %.2f | tails z %.2e chi %.2e | Jz %.5f Jc %.5f'%(lhs,rhs0,rhs,resid,np.exp(-2*t),resid/np.exp(-2*t),tz,tc,Jz2,Jc2))
    res.append((t,lhs,rhs0,rhs,resid))
json.dump(res,open('pt_check_res.json','w'))
# Task 2
mx=-9;mn=9;arg=None
for x in np.exp(np.linspace(np.log(3),np.log(N-1),20000)):
    v=R1(x)*np.sqrt(x)
    if v>mx:mx=v;ax=x
    if v<mn:mn=v;an=x
print('R1*sqrt(x): max %.4f at %.1f, min %.4f at %.1f'%(mx,ax,mn,an))
for x in [10,100,1e3,1e4,1e5,1e6-1]:
    print(x,R1(x)*np.sqrt(x))
