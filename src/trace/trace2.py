# Check of Neon-32 by-product: smoother filter Phi_m=(1/4+z^2)^-m shrinks the truncation error of the operator trace.
# Compare operator trace (real zeros of F_lam below edge) with the full zeta trace (2000 zeros).
import math, mpmath as mp
from flam2 import FL2, fl
lam2=13; f=FL2(lam2); edge=4*math.pi*lam2; F=lambda z: fl(f.Fr(z))
zs=[]; z=0.5; st=0.05; pv=F(z)
while z<edge*0.98:
    z2=z+st; c=F(z2)
    if pv*c<0:
        a,b,fa=z,z2,pv
        for _ in range(55):
            m=(a+b)/2; fm=F(m)
            if fa*fm<=0: b=m
            else: a,fa=m,fm
        zs.append((a+b)/2)
    z,pv=z2,c
full=[float(mp.zetazero(n).imag) for n in range(1,2001)]
L=math.log(lam2)
for m in (1,2,3):
    print(f"m={m}")
    for k in (0.5,1,2,4,6):
        t=k*L
        J=sum(2*math.cos(t*z)/(0.25+z*z)**m for z in zs)
        Jf=sum(2*math.cos(t*g)/(0.25+g*g)**m for g in full)
        print(f"  t={k}L  op={J:+.3e}  full={Jf:+.3e}  err={abs(J-Jf):.1e}")
