import json, math
import mpmath as mp
mp.mp.dps=30
recs=[json.loads(l) for f in ('grid_0.jsonl','grid_1.jsonl') for l in open(f)]
h=0.5
FU={n:4*mp.sqrt(mp.pi)*mp.mpf(8)**n/math.factorial(n) for n in (0,1,4)}
A={}; worst={}
for n in (0,1,4):
    rs=sorted([r for r in recs if r['n']==n], key=lambda r:r['c'])
    R=[mp.mpf(r['e2c_ub'])/mp.mpf(r['c'])**(n+0.5) for r in rs]
    i=max(range(len(R)), key=lambda j:R[j])
    A[n]=mp.e**(2*h)*R[i]*(1+mp.mpf('1e-12'))
    of=[mp.mpf(r['over_fuchs']) for r in rs]
    print(f"n={n}: grid c in [{rs[0]['c']},{rs[-1]['c']}] ({len(rs)} pts); max B e^2c/c^(n+1/2) = {mp.nstr(R[i],8)} at c={rs[i]['c']}; Fuchs const {mp.nstr(FU[n],8)}; B/Fuchs in [{mp.nstr(min(of),5)},{mp.nstr(max(of),5)}] ; A_n = e^(2h)*max = {mp.nstr(A[n],8)}")
z52=mp.zeta(2.5); z3=mp.zeta(3)-1; z2=mp.zeta(2)-1
def eps(n,c):
    return sum(mp.mpf(2)**k*c**(k-0.5)*mp.e**(-c)/(math.factorial(k)*mp.sqrt(mp.pi)*(1-(2*k-1)/(2*c))) for k in range(n+1))
def Iph(n,c):
    lam=mp.sqrt(c/(2*mp.pi)); chi=(2*n+1)*c/(1-eps(n,c))
    return mp.sqrt((1+2*mp.sqrt(chi))/(mp.sqrt(2)*lam))
def consts(c):
    k=mp.mpf(0.71)/c; S=mp.mpf(0.064)/c; r=1+mp.mpf(18)/c**2
    return mp.mpf(2.07)*(1+k)*mp.e**(S/2)*mp.sqrt(r), 2*mp.pi*mp.mpf(2.482)*(1+k)**2*mp.e**(S/2)*mp.sqrt(r)
def KB(c, real=False, A0=None, A4=None):
    c=mp.mpf(c); lam=mp.sqrt(c/(2*mp.pi)); G0,G1=consts(c)
    if real: S=mp.sqrt(mp.mpf(1)/4+c*c); sig=mp.mpf(0.5)
    else: S=mp.sqrt(mp.mpf(9)/4+c*c); sig=mp.mpf(-0.5)
    Q=z52*(S*S+7*S+20)/mp.sqrt(4*sig+6)+G0*z3*(S+4)+G1*z2*lam**2
    pref=lam**(-mp.mpf(3.5)-sig)*Q/(2*mp.pi**2)
    sD4=mp.sqrt((A4 or A[4])*c**4.5)*mp.e**(-c); sD0=mp.sqrt((A0 or A[0])*c**0.5)*mp.e**(-c)
    tot=pref*(Iph(0,c)*sD4+Iph(4,c)*sD0)
    e= mp.mpf(2.25) if real else mp.mpf(2.75)
    return tot/(c**e*mp.e**(-c)), Iph(0,c), Iph(4,c)
print("|I_0^ph|,|I_4^ph| bounds at c=40:", [mp.nstr(x,5) for x in KB(40)[1:]])
obs={43.98:0.030,62.83:0.023,81.68:0.023,125.66:0.016}
for c in (40,43.98,62.83,81.68,125.66,200,240):
    k,_,_=KB(c); kr,_,_=KB(c,real=True)
    o=obs.get(c)
    print(f"c={c}: K(c) [|R-P|<=K c^(11/4) e^-c, strip] = {mp.nstr(k,5)}; K_real(c) [Im z=0, c^(9/4)] = {mp.nstr(kr,5)}" + (f"; observed max/c^(11/4)e^-c = {o} -> ratio {mp.nstr(o/k,3)}" if o else ""))
# Kaiser-only n=0 variant (valid all c>=40)
def kaiser(c):
    c=mp.mpf(c); et=mp.erf(mp.pi*mp.sqrt(c*mp.sqrt(3)/4))
    return (8/mp.sqrt(mp.pi))*(mp.mpf(1)/2+mp.asinh(c))/(et**2*(mp.erf(mp.sqrt(c)/2)-mp.mpf(0.75)/c))   # D0 <= this * c^{1/2} e^{-2c}
print("Kaiser: D0 <= kap(c) c^(1/2) e^(-2c), kap(40)=",mp.nstr(kaiser(40),6)," kap(240)=",mp.nstr(kaiser(240),6))
