import sympy as sp
t,a=sp.symbols('t a',positive=True)
p=t**2-1; Pt=(t**2-1)*(t**2-a)          # P = c^2 * Pt
m=Pt**sp.Rational(-1,4)                 # m = c^{-1/2} * m~
u=sp.simplify(m*sp.diff(p*sp.diff(m,t),t))   # c*m(pm')' = u (since m(pm')' = c^{-1} m~(p m~')')
num,den=sp.fraction(sp.together(u))
print('u =', sp.factor(sp.together(u)))
kap=sp.simplify(sp.Rational(1,4)*p*sp.diff(Pt,t)*Pt**sp.Rational(-3,2))  # c*kappa
rho=(t**2-1)*t/(t**2-a)**2               # c^2 * rho
print('rho_prime =', sp.factor(sp.diff(rho,t)))
import mpmath as mpm
fu=sp.lambdify((t,a),u,'mpmath'); fk=sp.lambdify((t,a),kap,'mpmath'); fr=sp.lambdify((t,a),sp.diff(rho,t),'mpmath')
for av in (0,0.1,0.226,0.5):
    I=mpm.quad(lambda x: abs(fu(x,av)),[2,3,5,10,100,mpm.inf])
    supt2=max(abs(fu(x,av))*x**2 for x in mpm.linspace(2,200,4000))
    supk=max(fk(x,av) for x in mpm.linspace(2,50,2000))
    supr=max(abs(fr(x,av)) for x in mpm.linspace(1,50,20000))
    print(f"a={av}: int_2^inf |u| = {mpm.nstr(I,6)}, sup t^2|u| = {mpm.nstr(supt2,6)}, sup_(t>=2) c*kappa = {mpm.nstr(supk,6)}, sup_(t>=1) c^2|rho'| = {mpm.nstr(supr,6)}")
