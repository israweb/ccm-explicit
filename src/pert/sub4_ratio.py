import sys, re, sympy as sp, numpy as np
z=sp.symbols('z'); fn=sys.argv[1]; lam2=float(sys.argv[2]) if len(sys.argv)>2 else 100.
ws={}
for l in open(fn):
    m=re.match(r"w(\d+)\(z\) = (.*) / pi\^(\d+)\s*$",l.strip())
    if m:
        j=int(m.group(1)); e=sp.sympify(m.group(2),locals={'z':z}); ws[j]=sp.Rational(e.subs(z,0))   # coefficient of eps^j * pi^j
n=max(ws); P=sp.pi
c=[sp.Float(ws[j],40)/sp.pi**j for j in range(1,n+1)]   # c_j = w_j(0) coefficients of eps^j
cf=[float(v) for v in c]
print("order",n); 
for j in range(1,n+1): print(j, "c_j(eps^j coeff) = %.6e"%cf[j-1], " at lam2=100: %.4e"%(cf[j-1]/100**j))
print("\n j  ratio c_{j+1}/c_j   (j+9)/(4pi)  rel.diff  increment")
r=[cf[j]/cf[j-1] for j in range(1,n)]
for j in range(1,n):
    rj=r[j-1]; pred=(j+9)/(4*np.pi); inc = rj-r[j-2] if j>1 else float('nan')
    print(f"{j:2d} {rj:10.5f} {pred:10.5f} {(rj-pred)/pred:+9.4f} {inc:9.5f}")
js=np.arange(1,n); r=np.array(r)
print("1/(4pi)=",1/(4*np.pi))
for K in (3,4,5,6):
    jj=js[-K:]; rr=r[-K:]
    A=np.polyfit(jj,rr,1); S0=1/A[0]; alpha=A[1]/A[0]
    # form 2: r = (j+a)/S0*(1+b/j) -> r = p j + q + b' / j ; linear LS in (j,1,1/j)
    M=np.vstack([jj,np.ones(K),1/jj]).T
    if K>=4:
        p,q,t=np.linalg.lstsq(M,rr,rcond=None)[0]; S02=1/p; a2=q/p; b2=t/q if q else float('nan')
    else: S02=a2=b2=float('nan')
    print(f"last {K}: linear fit S0={S0:.4f} (4pi={4*np.pi:.4f}) alpha={alpha:.3f}  |  with 1/j term: S0={S02:.4f} alpha={a2:.3f} t/q={b2:.3f}")
# local slope estimate between consecutive ratios and 1/slope
print("local 1/slope:", [round(1/(r[i+1]-r[i]),3) for i in range(len(r)-1)])
