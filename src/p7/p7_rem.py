# remainder proxy: at true L zeros gamma, Xi=0 so F(gamma)=R. Compare to F amplitude at midpoints.
import sys, json, math
from p7_lib import P7
from flint import acb, arb
N=int(sys.argv[1]); d=P7(N); edge=2*d.c; c=d.c
lz=[x for x in json.load(open('pt_Lzeros.json')) if x<0.6*edge]
F=lambda x: float(d.F(x).real.mid())
out=[]
for i in range(1,len(lz)-1,max(1,len(lz)//6)):
    g=lz[i]; mid=(lz[i]+lz[i+1])/2
    h=1e-4; dF=(F(g+h)-F(g-h))/(2*h)
    out.append((g,F(g),F(mid),F(g)/dF))
    print(f"N={N} c={c:.2f} gamma={g:.3f} F(gamma)={F(g):.3e} |F(mid)|={abs(F(mid)):.3e} ratio={abs(F(g)/F(mid)):.2e} zero shift={F(g)/dF:.2e}",flush=True)
print("c^{3/4}e^{-c}=%.3e  c^{9/4}e^{-c}=%.3e e^{-c}=%.3e"%(c**.75*math.exp(-c),c**2.25*math.exp(-c),math.exp(-c)))
