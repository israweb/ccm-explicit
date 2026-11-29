import json,glob,mpmath as mp
mp.mp.dps=30
rows=[]
for fn in glob.glob("sub5_res_*.json"):
    o=json.load(open(fn)); rows.append(o)
rows.sort(key=lambda o:(o['lam2'],o['N']))
for o in rows:
    m=lambda s: mp.mpf(s)
    e0,e1=m(o['eps'][0]),m(o['eps'][1]); eta=m(o['eta']); h1=m(o['h1']); c=2*mp.pi*o['lam2']
    de=mp.sqrt((eta-e0)/(e1-e0)) if eta>e0 else float('nan')
    print(f"{o['lam2']:>3} {o['N']:>4} | e0={mp.nstr(e0,4)} e1={mp.nstr(e1,4)} e2={mp.nstr(m(o['eps'][2]),4)} e0/e1={mp.nstr(e0/e1,3)} gap={mp.nstr(e1-e0,4)} | eta={mp.nstr(eta,4)} r={mp.nstr(m(o['res']),3)} | 1-|ov|={mp.nstr(m(o['one_minus_ov']),3)} dist={mp.nstr(m(o['dist']),3)} | r/gap={mp.nstr(m(o['quasi']),2)} sqrt((eta-e0)/gap)={mp.nstr(de,3)} | ln e0/c={mp.nstr(mp.log(e0)/c,4)} e0/h1^2={mp.nstr(e0/h1**2,3)} eta/h1^2={mp.nstr(eta/h1**2,3)} h1={mp.nstr(h1,4)} e^-c={o['e_c']} e^-2c={o['e_2c']}")
