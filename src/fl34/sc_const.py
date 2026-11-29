import json, math, numpy as np
import mpmath as mp
mp.mp.dps=30
recs=[json.loads(l) for f in ('sc_grid_0.jsonl','sc_grid_1.jsonl') for l in open(f)]
h=0.5
FU={n:4*mp.sqrt(mp.pi)*mp.mpf(8)**n/math.factorial(n) for n in (0,1,4)}
A={}
print("== grid c in [20,40] ==")
for n in (0,1,4):
    rs=sorted([r for r in recs if r['n']==n], key=lambda r:r['c'])
    R=[mp.mpf(r['e2c_ub'])/mp.mpf(r['c'])**(n+0.5) for r in rs]
    ubs=[mp.mpf(r['ub']) for r in rs]
    mono=all(ubs[i]>ubs[i+1] for i in range(len(ubs)-1))
    i=max(range(len(R)), key=lambda j:R[j])
    A[n]=mp.e**(2*h)*R[i]*(1+mp.mpf('1e-12'))
    of=[mp.mpf(r['over_fuchs']) for r in rs]
    print(f"n={n}: {len(rs)} pts, B decreasing in c: {mono}; max B e^2c/c^(n+1/2)={mp.nstr(R[i],8)} at c={rs[i]['c']}; B/Fuchs in [{mp.nstr(min(of),5)},{mp.nstr(max(of),5)}]; A_n={mp.nstr(A[n],8)}")
    for r in rs:
        if r['c'] in (20.0,30.0,40.0): print('   c',r['c'],'B=',r['ub'][:12],'e2cB=',r['e2c_ub'][:10],'/F=',r['over_fuchs'][:8])
# ---- chi, a
def eps(n,c): return sum(mp.mpf(2)**k*c**(k-0.5)*mp.e**(-c)/(math.factorial(k)*mp.sqrt(mp.pi)*(1-(2*k-1)/(2*c))) for k in range(n+1))
for c in (20,25,40): print('c',c,'eps_4=',mp.nstr(eps(4,c),4),' chi4<=',mp.nstr(9*c/(1-eps(4,c)),8),' c^2/2=',c*c/2,' a<=',mp.nstr(9/(c*(1-eps(4,c))),6))
amax=float(9/(20*(1-eps(4,20)))); print('amax',amax)
# ---- LG constants, sup over a in [0,amax]
import sympy as sp
t,a=sp.symbols('t a',positive=True)
p=t**2-1; Pt=(t**2-1)*(t**2-a); m=Pt**sp.Rational(-1,4)
u=sp.simplify(m*sp.diff(p*sp.diff(m,t),t)); kap=sp.Rational(1,4)*p*sp.diff(Pt,t)*Pt**sp.Rational(-3,2)
rho=(t**2-1)*t/(t**2-a)**2
fu=sp.lambdify((t,a),u,'numpy'); fk=sp.lambdify((t,a),kap,'numpy'); fr=sp.lambdify((t,a),sp.diff(rho,t),'numpy')
av=np.linspace(0,amax,91); 
T=np.concatenate([np.linspace(2,6,8001),np.linspace(6,400,40000)]); T1=np.concatenate([np.linspace(1,3,8001),np.linspace(3,400,40000)])
U4=max(np.max(np.abs(fu(T,x))*T**4) for x in av)
Ik=max(np.trapezoid(np.abs(fu(T,x)),T)+ (np.abs(fu(T[-1],x))*T[-1]**4)/(3*T[-1]**3) for x in av)
KP=max(np.max(fk(T,x)) for x in av)
RP=max(np.max(np.abs(fr(T1,x))) for x in av)
ks=np.arange(2,5000)
C0=max(np.max(ks*(3*(4-x)/((ks**2-1)*(ks**2-x)))**0.25) for x in av)
C0r=max(np.max(T*(3*(4-x)/((T**2-1)*(T**2-x)))**0.25) for x in av)
C1=max(np.max((3*(4-x)*(ks**2-1)*(ks**2-x))**0.25*ks/(ks**2-1)) for x in av)
C1r=max(np.max((3*(4-x)*(T**2-1)*(T**2-x))**0.25*T/(T**2-1)) for x in av)
print(f"U4=sup t^4|c m(pm')'|={U4:.4f}; int_2^inf|u|={Ik:.5f} (bound U4/24={U4/24:.5f}); sup c*kappa={KP:.4f}; sup c^2|rho'|={RP:.4f}; C0(int k)={C0:.4f}, C0(real)={C0r:.4f}; C1(int k)={C1:.4f}, C1(real)={C1r:.4f}")
# monotone in a? values at a=0 and a=amax
for x in (0,0.226,amax): print(' a=%.4f: U4=%.4f int=%.5f kap=%.4f rho=%.4f'%(x,np.max(np.abs(fu(T,x))*T**4),np.trapezoid(np.abs(fu(T,x)),T),np.max(fk(T,x)),np.max(np.abs(fr(T1,x)))))
json.dump(dict(A={k:str(v) for k,v in A.items()},amax=amax,U4=U4,Ik=Ik,KP=KP,RP=RP,C0=C0r,C1=C1r),open('sc_const.json','w'))
