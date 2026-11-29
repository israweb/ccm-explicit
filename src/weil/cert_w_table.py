import json, glob
for lam2 in (5,7,10,13,20):
    try: d=json.load(open(f'cert_w_res_{lam2}.json'))
    except Exception as e: print(lam2,'нет',e); continue
    print('lam2',lam2,'prec',d['prec'],'info',{k:(v if k!='maxrad' else '%.1e'%v) for k,v in d['info'].items() if k in('maxrad','maxrel','t_build')})
    for r in d['runs']:
        if 'ratio_up' not in r: print(r); continue
        print(f"  N={r['N']:4d} PD={r['pd']} minpiv>={r['min_pivot_lower']:.2e} mu1=[{r['mu1'][0]:.9e},{r['mu1'][1]:.9e}] mu2=[{r['mu2'][0]:.6e},{r['mu2'][1]:.6e}] eta={r['eta_str']} sin2<={r['ratio_up']:.3e} sin<={r['sin_theta_up']:.3e} t={r['t']:.0f}s")
