# cov_summary.py -- summary of cov_run_*.pkl: per lambda^2-decade the worst E over sigma >= R0 (inf if a box failed),
#  the worst real-ray E, and the covered range.  usage: python cov_summary.py [Cstop]   (only c-boxes with c_lo < Cstop)
import sys, glob, pickle, math
Cstop = float(sys.argv[1]) if len(sys.argv) > 1 else float('inf')
for f in sorted(glob.glob('./cov_run_n*.pkl')):
    out = [x for x in pickle.load(open(f, 'rb')) if x['c'][0] < Cstop]
    if not out: continue
    l1 = out[0]['c'][0]/(2*math.pi); l2 = out[-1]['c'][1]/(2*math.pi)
    # contiguity check
    gaps = [i for i in range(1, len(out)) if abs(out[i]['c'][0] - out[i-1]['c'][1]) > 1e-9*out[i]['c'][0]]
    print(f"== {f.split('/')[-1]}: {len(out)} c-boxes, lam2 {l1:.6g} .. {l2:.6g}, gaps {gaps}")
    print("   lam2-range                 E(R0=6)     E(R0=8)    E(R0=10)   real-ray E   max c*E(R0=8)")
    dec = {}
    for x in out:
        k = math.floor(math.log10(x['c'][0]/(2*math.pi)) + 1e-12)
        dec.setdefault(k, []).append(x)
    tot = [0, 0, 0, 0]
    for k in sorted(dec):
        g = dec[k]
        E = [max(x['Es'][r] for x in g) for r in (6, 8, 10)]
        rr = max((x['real']['E'] if x['real'] else float('inf')) for x in g)
        cE = max(x['Es'][8]*x['c'][1] for x in g)
        for i, v in enumerate(E + [rr]): tot[i] = max(tot[i], v)
        print(f"   [{g[0]['c'][0]/(2*math.pi):10.4g},{g[-1]['c'][1]/(2*math.pi):10.4g}]  " + "  ".join(f"{v:10.4g}" for v in E) + f"  {rr:10.4g}  {cE:10.4g}")
    print("   overall                     " + "  ".join(f"{v:10.4g}" for v in tot))
