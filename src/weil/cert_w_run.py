# запуск: python3 cert_w_run.py lam2 prec N1,N2,... -> cert_w_res_<lam2>.json
import sys, json, time
from cert_w_core import *
lam2 = int(sys.argv[1]); prec = int(sys.argv[2]); Ns = [int(x) for x in sys.argv[3].split(',')]
Nmax = max(Ns); T0 = time.time()
while True:
    ent, L, info = build_full(lam2, Nmax, prec)
    print('build', info, flush=True)
    kc, kinfo = kvec(lam2, Nmax, prec); print('kvec', kinfo, flush=True)
    out = dict(lam2=lam2, prec=prec, info=info, kinfo=kinfo, runs=[])
    for N in Ns:
        t = time.time(); r = certify(ent, N)
        if 'mu1' in r and 'mu2' in r:
            eta, den = eta_interval(ent, N, kc)
            mu1lo, mu1hi = arb(r['mu1'][0]), arb(r['mu1'][1]); mu2lo, mu2hi = arb(r['mu2'][0]), arb(r['mu2'][1])
            num = eta.upper() - mu1lo; dn = mu2lo - mu1hi
            ratio = num/dn
            r['eta'] = [float(eta.lower()), float(eta.upper())]; r['eta_rad_rel'] = float(eta.rad()/abs(eta.mid()))
            r['eta_str'] = eta.str(12)
            r['ratio_up'] = float(ratio.upper()); r['ratio_ok'] = bool(num > 0 and dn > 0)
            r['sin_theta_up'] = float(ratio.upper().sqrt())
            r['eta_over_mu1'] = float((eta/arb(r['mu1'][0])).upper())
            r['mu2_over_mu1'] = float(mu2lo/mu1hi)
            r['sinsq_exact_str'] = ratio.str(6)
        r['t'] = time.time()-t; out['runs'].append(r)
        print(json.dumps(r), flush=True)
    fail = [r for r in out['runs'] if 'ratio_up' not in r or not r.get('pd')]
    if fail and prec < 3000:
        prec = int(prec*1.5); print('FAIL -> raising prec to', prec, flush=True); continue
    break
out['t_total'] = time.time()-T0
json.dump(out, open(f'cert_w_res_{lam2}.json', 'w'), indent=1)
