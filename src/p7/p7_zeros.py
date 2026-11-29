import sys, json, time
from p7_lib import P7
N=int(sys.argv[1]); t0=time.time(); d=P7(N); edge=2*d.c; X=0.98*edge
F=lambda x: float(d.F(x).real.mid())
zs=[];z=0.5;prev=F(z);step=0.05
while z<X:
    z2=z+step;cur=F(z2)
    if prev*cur<0:
        a,b,fa=z,z2,prev
        for _ in range(45):
            m=(a+b)/2;fm=F(m)
            if fa*fm<=0:b=m
            else:a,fa=m,fm
        zs.append((a+b)/2)
    z,prev=z2,cur
json.dump(zs,open(f'p7_Fzeros_{N}.json','w'))
lz=[x for x in json.load(open('pt_Lzeros.json')) if x<X]
n=min(len(zs),len(lz)); dev=[abs(a-b) for a,b in zip(zs,lz)]
print("N",N,"c",d.c,"edge",edge,"X",X,"time",time.time()-t0,"prec",d.prec)
print("F zeros",len(zs),"L zeros",len(lz),"maxdev first n",max(dev))
for lim in (0.5,0.7,0.8,0.9,0.95,0.98):
    m=[x for x,(a,b) in zip(dev,zip(zs,lz)) if b<lim*edge]
    print(" below",lim,"edge: n",len(m),"maxdev",max(m) if m else None)
print("last 6 F",[round(x,3) for x in zs[-6:]],"L",[round(x,3) for x in lz[-6:]])
