import sys, json
from flint import *
ctx.prec=80
T=float(sys.argv[1])
chi=None
for k in range(1,7):
    c=dirichlet_char(7,k)
    if c.order()==2: chi=c;print('real char',k,[c(j) for j in range(1,7)],c.parity(),c.is_primitive())
Z=lambda t: chi.hardy_z(arb(t))
zs=[];h=0.04;t=h;prev=Z(t)
while t<T:
    t2=t+h;cur=Z(t2)
    if float(prev.real.mid())*float(cur.real.mid())<0:
        a,b=t,t2;fa=prev
        for _ in range(40):
            m=(a+b)/2;fm=Z(m)
            if float(fa.real.mid())*float(fm.real.mid())<=0:b=m
            else:a=m;fa=fm
        zs.append((a+b)/2)
    prev=cur;t=t2
print(len(zs),zs[:6])
# check Z(0)
print('Z(0)',Z(0.0))
json.dump(zs,open('pt_Lzeros.json','w'))
