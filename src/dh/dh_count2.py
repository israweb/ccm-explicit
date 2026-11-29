import sys, math, json, time
from dh_odd import DH
N=int(sys.argv[1]); twist=(sys.argv[2]!='0') if len(sys.argv)>2 else True
t0=time.time(); d=DH(N,twist=twist); edge=2*d.c; X=0.98*edge
fl=lambda v: float(v.real.mid())
F=lambda x: fl(d.F(x))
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
lz=[x for x in json.load(open('dh_linezeros.json')) if x<X]
json.dump(zs,open(f'dh_Fzeros_odd{N}_{int(twist)}.json','w'))
print("N",N,"twist",twist,"c",d.c,"edge",edge,"X",X,"time",time.time()-t0)
print("F zeros",len(zs),"DH line zeros",len(lz),"(zeta zeros below X:",sum(1 for _ in range(0)),")")
n=min(len(zs),len(lz)); print("zs[:30]",[round(x,3) for x in zs[:30]]); print("lz[:30]",[round(x,3) for x in lz[:30]])
print("maxdiff first",n, max(abs(a-b) for a,b in zip(zs[:n],lz[:n])))
