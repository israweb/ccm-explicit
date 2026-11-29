from cert_defect import *
import mpmath as mp, json
recs={(r['c'],r['n']):r for f in ('sc_grid_0.jsonl','sc_grid_1.jsonl') for r in map(json.loads,open(f))}
for c in (20,30):
  for n in (0,1,4):
    ks,x,chi,res=eigvec(c,n,int(1.1*c)+80)
    C=mp.mpf(c)
    Psi=lambda t: sum(x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2)*mp.legendre(ks[i],t) for i in range(len(ks)))
    Fint=lambda X: sum(x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2)*2*(1j)**ks[i]*mp.sqrt(mp.pi/(2*C*X))*mp.besselj(ks[i]+0.5,C*X) for i in range(len(ks)))
    X=mp.mpf('0.7') if n%2==0 else mp.mpf('0.55')
    mu=Fint(X)/Psi(X); lam=C*abs(mu)**2/(2*mp.pi)
    print(c,n,'chi=',mp.nstr(chi,8),' 1-lam(direct)=',mp.nstr(1-lam,8),' cert B=',recs[(float(c),n)]['ub'][:12], flush=True)
