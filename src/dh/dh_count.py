import math, json, sys, time
from dh_flam import FLDH, fl
lam2=13; edge=4*math.pi*lam2; X=0.98*edge
def zeros(f,X,step=0.05):
    F=lambda z: fl(f.Fr(z)); zs=[]; z=0.5; prev=F(z)
    while z<X:
        z2=z+step; cur=F(z2)
        if prev*cur<0:
            a,b,fa=z,z2,prev
            for _ in range(50):
                m=(a+b)/2; fm=F(m)
                if fa*fm<=0: b=m
                else: a,fa=m,fm
            zs.append((a+b)/2)
        z,prev=z2,cur
    return zs
if __name__=="__main__":
    t0=time.time(); f=FLDH(lam2); zs=zeros(f,X); print("time",time.time()-t0)
    json.dump(zs,open('dh_Fzeros.json','w'))
    lz=[x for x in json.load(open('dh_linezeros.json')) if x<X]
    print("edge",edge,"X",X,"F zeros",len(zs),"DH line zeros",len(lz))
    print([round(x,2) for x in zs[:40]])
    n=min(len(zs),len(lz)); print("first-n matched maxdiff",max(abs(a-b) for a,b in zip(zs[:n],lz[:n])))
