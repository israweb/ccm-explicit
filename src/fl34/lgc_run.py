import json, sys
from lgc_bb import *
res={}
for name,f,smin,smax in [('U4',U4,0.0,0.5),('KAP',KAP,0.0,0.5),('RHO',RHO,0.0,1.0),('C0^4',C0,0.0,0.5),('C1^4',C1,0.0,0.5)]:
    lb,u,it=bb(f,smin,smax)
    res[name]=(lb,u,it); print(name,'lower(attained)=%.7f'%lb,'CERTIFIED UPPER=%.7f'%u,'iters',it,flush=True)
# a<=0.226 range (c>=40)
for name,f,smin,smax in [('U4',U4,0.0,0.5),('KAP',KAP,0.0,0.5),('RHO',RHO,0.0,1.0)]:
    lb,u,it=bb(f,smin,smax,amax=0.2261)
    print('a<=0.2261',name,'lower=%.7f upper=%.7f'%(lb,u),flush=True)
json.dump({k:list(v) for k,v in res.items()},open('lgc_res.json','w'))
