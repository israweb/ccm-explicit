# cov_run.py -- driver: closed-form rigorous cover (cov_core) of lambda^2 in [L1, L2] x sigma in [6, min(10 sqrt c, 0.999 c)] x |Im z| <= 1,
#  plus the real ray s = 1.  Resumable: progress in cov_run_n{n}_{tag}.pkl / .log (re-run the same command to continue).
#  usage: python cov_run.py n L1 L2 Mout cratio beta tag
import sys, math, time, pickle, os
sys.path.insert(0, '.')
from cov_core import Mid

n = int(sys.argv[1]); L1 = float(sys.argv[2]); L2 = float(sys.argv[3]); Mout = float(sys.argv[4])
cr = sys.argv[5]; beta = float(sys.argv[6]); tag = sys.argv[7]
base = f'./cov_run_n{n}_{tag}'
M = Mid(n, Mout, beta)
out = pickle.load(open(base + '.pkl', 'rb')) if os.path.exists(base + '.pkl') else []
log = open(base + '.log', 'a')
def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
if not out: P(f"# n={n} lam2 in [{L1},{L2}] Mout={Mout} cratio={cr} beta={beta}")
R0S = (6, 8, 10)
ca = out[-1]['c'][1] if out else 2*math.pi*L1
cmax = 2*math.pi*L2
def sig_boxes(smax):
    b = []; s = 6.0
    while s < smax - 1e-9:
        r = 1.04 if s < 20 else (1.06 if s < 100 else (1.1 if s < 1000 else 1.3))
        t = min(s*r, smax); b.append((s, t)); s = t
    return b
while ca < cmax*(1 - 1e-12):
    if cr == 'auto': q = 1.05 if ca < 6283 else (1.1 if ca < 6.3e5 else (1.5 if ca < 1e8 else 2.0))
    else: q = float(cr)
    cb = min(ca*q, cmax); t0 = time.time()
    smax = min(10*math.sqrt(ca), 0.999*ca)
    rows = []
    for (sa, sb) in sig_boxes(smax):
        try: r = M.ray(ca, cb, sa, sb)
        except AssertionError as e: r = None
        rows.append((sa, sb, r['E'] if r else float('inf'), r['typ'] if r else None, r.get('N') if r else None))
    try: rr = M.real_ray(ca, cb)
    except AssertionError: rr = None
    Es = {R0: max([E for (sa, sb, E, t, N) in rows if sb > R0] + [0.0]) for R0 in R0S}
    fails = [(round(sa, 2), round(sb, 2)) for (sa, sb, E, t, N) in rows if E == float('inf')]
    wE = max(rows, key=lambda x: x[2] if x[0] >= 8 else -1)
    out.append(dict(c=(ca, cb), rows=rows, real=rr, Es=Es))
    pickle.dump(out, open(base + '.pkl', 'wb'))
    P(f"lam2 [{ca/(2*math.pi):.6g},{cb/(2*math.pi):.6g}] c [{ca:.6g},{cb:.6g}] nsig {len(rows)}: E(R0=6)={Es[6]:.4g} E(R0=8)={Es[8]:.4g} "
      f"E(R0=10)={Es[10]:.4g} | worst(>=8) sig {wE[0]:.1f} {wE[3]} | c*E8={Es[8]*cb:.3g} | real E={(rr['E'] if rr else float('inf')):.4g} "
      f"| fails {fails[:3]}{'...' if len(fails) > 3 else ''} [{time.time()-t0:.1f}s]")
    ca = cb
P("# done")
