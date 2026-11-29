# symbolic check of closed forms used in lgc_bb.py
import sympy as sp
t,a,s=sp.symbols('t a s',positive=True)
p=t**2-1; Pt=(t**2-1)*(t**2-a); m=Pt**sp.Rational(-1,4)
u=m*sp.diff(p*sp.diff(m,t),t)           # = c m (p m')'
u_cl=((6*a-2)*t**4+(3-10*a-a**2)*t**2+2*a+2*a**2)/(4*(t**2-a)**sp.Rational(5,2)*(t**2-1)**sp.Rational(3,2))
kap=sp.Rational(1,4)*p*sp.diff(Pt,t)*Pt**sp.Rational(-3,2)
kap_cl=t*(2*t**2-1-a)/(2*sp.sqrt(t**2-1)*(t**2-a)**sp.Rational(3,2))
x=sp.symbols('x',positive=True)
rho=(t**2-1)*t/(t**2-a)**2     # c^2 rho = p Q'/(2 Q^2) *c^2 with Q=c^2(t^2-a): pQ'/(2Q^2)=(t^2-1)2c^2 t/(2 c^4 (t^2-a)^2)
rho_cl=-(t**4+(3*a-3)*t**2-a)/(t**2-a)**3
import random
def chk(e1,e2,name):
    d=sp.simplify(e1-e2); ok=True
    for _ in range(20):
        v={t:sp.Rational(random.randint(21,90),10),a:sp.Rational(random.randint(0,45),100)}
        ok&=abs(sp.N((e1-e2).subs(v),30))<1e-25
    print(name,'symbolic diff simplify ->',d if d==0 else '(numeric 20 pts ok=%s)'%ok)
chk(u,u_cl,'u'); chk(kap,kap_cl,'kappa'); chk(sp.diff(rho,t),rho_cl,"rho'")
# s=1/t forms used in lgc_bb.py
U4s=((6*a-2)+(3-10*a-a**2)*s**2+(2*a+2*a**2)*s**4)/(4*(1-a*s**2)**sp.Rational(5,2)*(1-s**2)**sp.Rational(3,2))
Ks=s*(2-(1+a)*s**2)/(2*sp.sqrt(1-s**2)*(1-a*s**2)**sp.Rational(3,2))
Rs=s**2*(1+(3*a-3)*s**2-a*s**4)/(1-a*s**2)**3
C0s=3*(4-a)/((1-s**2)*(1-a*s**2)); C1s=3*(4-a)*(1-a*s**2)/(1-s**2)**3
for name,e1,e2 in [('t^4 u',t**4*u_cl,U4s),('kappa',kap_cl,Ks),("rho'",sp.Abs(rho_cl),sp.Abs(Rs)),
   ('C0^4',t**4*3*(4-a)/((t**2-1)*(t**2-a)),C0s),('C1^4',t**4*3*(4-a)*(t**2-1)*(t**2-a)/(t**2-1)**4,C1s)]:
    ok=all(abs(sp.N((e1-e2).subs({t:tv,s:1/tv,a:av}),25))<1e-20 for tv in (sp.Rational(21,10),sp.Integer(3),sp.Integer(7),sp.Rational(100,3)) for av in (0,sp.Rational(1,5),sp.Rational(9,20)))
    print('s-form',name,ok)
