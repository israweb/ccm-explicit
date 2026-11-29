import math, json, sys, cmath
from dh_odd import DH
from flint import acb, arb
d=DH(65)
def Fc(z): v=d.F(acb(z.real,z.imag)); return complex(float(v.real.mid()),float(v.imag.mid()))
def wind(x0,x1,y0,y1,n=40):
    pts=[]
    per=[(x0,y0,x1,y0),(x1,y0,x1,y1),(x1,y1,x0,y1),(x0,y1,x0,y0)]
    for a,b,c,e in per:
        m=max(4,int(n*math.hypot(c-a,e-b)/0.1)+4)
        for k in range(m): t=k/m; pts.append(complex(a+(c-a)*t,b+(e-b)*t))
    vals=[Fc(p) for p in pts]; tot=0; mx=0
    for k in range(len(vals)):
        dv=cmath.phase(vals[(k+1)%len(vals)]/vals[k]); tot+=dv; mx=max(mx,abs(dv))
    return tot/(2*math.pi), mx
def newton(z):
    for _ in range(40):
        h=1e-6; f=Fc(z); df=(Fc(z+h)-Fc(z-h))/(2*h); dz=f/df; z-=dz
        if abs(dz)<1e-11: break
    return z
for name,t,sig in (("sigma=.808517",85.699348,.808517),("sigma=.650830",114.163343,.650830)):
    for sgn in (-1,+1):
        zc=complex(t,sgn*(sig-.5))
        w,mx=wind(zc.real-.2,zc.real+.2,zc.imag-.2,zc.imag+.2)
        print(name,"center",zc,"box +-0.2 winding",round(w,3),"maxstep",round(mx,2),flush=True)
        if round(w)>=1:
            zr=newton(zc); print("   newton root",zr,"|F|",abs(Fc(zr)),"target",zc,"dist",abs(zr-zc))
# strip count
w,mx=wind(80,120,-0.5,0.5,n=12); lz=[x for x in json.load(open('dh_linezeros.json')) if 80<x<120]
print("strip t in[80,120],|Im|<.5: winding",round(w,3),"maxstep",round(mx,2),"line zeros there",len(lz),"expected with 4 off-line:",len(lz)+4)
