import sympy as sp, re, sys
z,x,L=sp.symbols('z x L',positive=True)
fn=sys.argv[1]; terms={}
for l in open(fn):
    m=re.match(r"ln W, order (\d+): (.*) / pi\^\d+",l.strip())
    if m: terms[int(m.group(1))]=sp.sympify(m.group(2),locals={'z':z})/sp.pi**int(m.group(1))
n=max(terms); print("orders",n)
# coefficient of L^1 x^k and L^0 x^k : z^k at order j gives L^(k-j) x^k (4pi)^k
S=2*(x*sp.asin(x)+sp.sqrt(1-x**2)-1); S1=-sp.Rational(9,4)*sp.log((1+sp.sqrt(1-x**2))/2)-sp.Rational(1,4)*sp.log(1-x**2)
sS=sp.series(S,x,0,2*n+2).removeO(); sS1=sp.series(S1,x,0,2*n+2).removeO()
def co(j,k): return sp.Poly(sp.expand(terms[j]),z).coeff_monomial(z**k)*(4*sp.pi)**k
for k in range(2,n+2,2):
    j=k-1  # L^1
    if j in terms and j>=1:
        v=sp.nsimplify(sp.simplify(co(j,k)/sp.pi)); print(f"L^1 x^{k} (order {j}): {v}  S-series: {sS.coeff(x,k)}  ok={v==sS.coeff(x,k)}")
for k in range(2,n+1,2):
    j=k
    v=sp.simplify(co(j,k)); print(f"L^0 x^{k} (order {j}): {v}  S1-series: {sS1.coeff(x,k)}  ok={v==sS1.coeff(x,k)}")
# L^-1 : z^k at order k+1, compare candidate later
