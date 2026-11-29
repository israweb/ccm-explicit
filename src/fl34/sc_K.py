import json, math, mpmath as mp
mp.mp.dps=25
J=json.load(open('sc_const.json')); A={int(k):mp.mpf(v) for k,v in J['A'].items()}
z52=mp.zeta(2.5); z3=mp.zeta(3)-1; z2=mp.zeta(2)-1
def eps(n,c): return sum(mp.mpf(2)**k*c**(k-0.5)*mp.e**(-c)/(math.factorial(k)*mp.sqrt(mp.pi)*(1-(2*k-1)/(2*c))) for k in range(n+1))
def Iph(n,c):
    lam=mp.sqrt(c/(2*mp.pi)); chi=(2*n+1)*c/(1-eps(n,c)); return mp.sqrt((1+2*mp.sqrt(chi))/(mp.sqrt(2)*lam))
def G(c):
    k=mp.mpf(0.71)/c; S=mp.mpf(0.064)/c; r=1+mp.mpf(18)/c**2
    return mp.mpf(2.07)*(1+k)*mp.e**(S/2)*mp.sqrt(r), 2*mp.pi*mp.mpf(2.482)*(1+k)**2*mp.e**(S/2)*mp.sqrt(r)
def K(c,real=False):
    c=mp.mpf(c); lam=mp.sqrt(c/(2*mp.pi)); G0,G1=G(c)
    S,sig=(mp.sqrt(mp.mpf(1)/4+c*c),mp.mpf(0.5)) if real else (mp.sqrt(mp.mpf(9)/4+c*c),mp.mpf(-0.5))
    Q=z52*(S*S+7*S+20)/mp.sqrt(4*sig+6)+G0*z3*(S+4)+G1*z2*lam**2
    pref=lam**(-mp.mpf(3.5)-sig)*Q/(2*mp.pi**2)
    sD4=mp.sqrt(A[4]*c**4.5)*mp.e**(-c); sD0=mp.sqrt(A[0]*c**0.5)*mp.e**(-c)
    e=mp.mpf(2.25) if real else mp.mpf(2.75)
    return pref*(Iph(0,c)*sD4+Iph(4,c)*sD0)/(c**e*mp.e**(-c))
print('A',{k:mp.nstr(v,6) for k,v in A.items()}, 'Gamma0,Gamma1 at c=20:',[mp.nstr(x,5) for x in G(20)])
import numpy as np
cs=np.linspace(20,40,201)
for real in (False,True):
    v=[K(c,real) for c in cs]; i=int(np.argmax([float(x) for x in v]))
    print('real' if real else 'strip','max K on [20,40]=',mp.nstr(v[i],6),'at c=',cs[i],' K(20)=',mp.nstr(v[0],5),' K(30)=',mp.nstr(v[100],5),' K(40)=',mp.nstr(v[-1],5))
print('Iph bounds c=20:',mp.nstr(Iph(0,20),5),mp.nstr(Iph(4,20),5))
print('c=40 reference (old, A from lemma34 sets): K(40)=74.9')
