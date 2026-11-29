import sys, json, cmath, math, time
from p7_lib import P7
from flint import acb
N=int(sys.argv[1]); h=float(sys.argv[2]); d=P7(N); edge=2*d.c; X=0.9*edge
def Fc(x,y):
    v=d.F(acb(x,y)); return complex(float(v.real.mid()),float(v.imag.mid()))
def wind(x0,x1,y0,y1):
    pts=[]
    for a,b,c,e in [(x0,y0,x1,y0),(x1,y0,x1,y1),(x1,y1,x0,y1),(x0,y1,x0,y0)]:
        m=max(4,int(math.hypot(c-a,e-b)/h)+1)
        for k in range(m): t=k/m; pts.append((a+(c-a)*t,b+(e-b)*t))
    v=[Fc(*p) for p in pts]; tot=0;mx=0
    for k in range(len(v)):
        q=cmath.phase(v[(k+1)%len(v)]/v[k]); tot+=q; mx=max(mx,abs(q))
    return tot/(2*math.pi),mx
t0=time.time(); lz=[x for x in json.load(open(f'p7_Fzeros_{N}.json')) if x<X]
# boxes with edges at midpoints between zeros, ~every 12 zeros
cuts=[0.2]+[(lz[i]+lz[i+1])/2 for i in range(11,len(lz)-1,12)]+[X]
tot=0;totz=0
for a,b in zip(cuts[:-1],cuts[1:]):
    # symmetric strip: use [a,b]x[-1,1]
    w,mx=wind(a,b,-1,1); nz=sum(1 for x in lz if a<x<b)
    tot+=round(w); totz+=nz
    print(f"[{a:.2f},{b:.2f}] winding {w:.3f} maxstep {mx:.2f} real zeros {nz}",flush=True)
print("N",N,"total winding",tot,"real zeros in range",totz,"=> complex zeros",tot-totz,"time",time.time()-t0)
