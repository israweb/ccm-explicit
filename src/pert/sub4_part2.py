import sympy as sp
z,x,L,pi=sp.symbols('z x L pi',positive=True)  # L = lambda^2
terms=[(4*z**2-45)/(64*pi),(52*z**2-1005)/(1024*pi**2),(16*z**4+4088*z**2-104085)/(49152*pi**3),
(688*z**4+97880*z**2-2978475)/(524288*pi**4),(64*z**6+49840*z**4+5306828*z**2-183621225)/(10485760*pi**5)]
tot=0
for j,t in enumerate(terms,1): tot+=sp.expand((t/L**j).subs(z,4*sp.pi*L*x).subs(pi,sp.pi))
tot=sp.expand(tot)
P=sp.Poly(tot,L,1/L) if False else None
a2=sp.simplify(tot.coeff(L,1)); a0=sp.simplify(tot.coeff(L,0))
print("L^1 coeff:",sp.factor(a2)); print("L^0 coeff:",sp.expand(a0))
S=2*(x*sp.asin(x)+sp.sqrt(1-x**2)-1); S1=-sp.Rational(9,4)*sp.log((1+sp.sqrt(1-x**2))/2)-sp.Rational(1,4)*sp.log(1-x**2)
sS=sp.series(S,x,0,12).removeO(); sS1=sp.series(S1,x,0,12).removeO()
print("S series:",sS); print("pi*S series:",sp.expand(sp.pi*sS)); print("S1 series:",sS1)
print("diff L^1 vs piS up to x^6:",sp.simplify(sp.expand(a2-sp.pi*sS).subs(x,0)), [sp.simplify(sp.expand(a2-sp.pi*sS).coeff(x,k)) for k in range(0,8)])
print("diff L^0 vs S1 up to x^4:",[sp.simplify(sp.expand(a0-sS1).coeff(x,k)) for k in range(0,8)])
print("S x^8 coeff",sp.series(S,x,0,10).removeO().coeff(x,8),"; S1 x^6 coeff",sS1.coeff(x,6), "; S1 x^8",sS1.coeff(x,8))
print("L^-1,L^-2.. leftover (incomplete orders):",[sp.factor(tot.coeff(L,-k)) for k in (1,)])
