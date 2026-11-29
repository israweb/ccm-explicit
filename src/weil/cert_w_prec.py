import sys; from cert_w_core import *
lam2=int(sys.argv[1]); N=int(sys.argv[2])
for P in [int(x) for x in sys.argv[3].split(',')]:
    ent,L,info=build_full(lam2,N,P)
    neg,d,ok=ldl_inertia(ent,N+1)
    r=certify(ent,N) if ok and neg==0 else None
    print(lam2,N,P,'PD ok' if (ok and neg==0) else 'FAIL pivot undetermined/neg', 'cert', ('ok' if r and 'mu2' in r else (r or 'no')) ,flush=True)
