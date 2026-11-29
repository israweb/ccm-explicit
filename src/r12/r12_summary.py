# r12_summary.py -- summarise r12_run_*.pkl: for R0 in a list, the worst bound E over sigma >= R0 (inf if a box failed),
#  the worst c*E, and the real-ray bound, per lambda^2 bin.
import sys, glob, pickle, math
R0S = (6, 8, 10, 12, 15, 20)
for f in sorted(glob.glob('./r12_run_n*.pkl')):
    out = pickle.load(open(f, 'rb'))
    print(f"== {f.split('/')[-1]}  ({len(out)} c-boxes, lam2 {out[0]['c'][0]/(2*math.pi):.2f} .. {out[-1]['c'][1]/(2*math.pi):.2f})")
    print("   lam2-range        " + "  ".join(f"E(R0={r})".rjust(11) for r in R0S) + "   max c*E(R0=10)   real-ray E   (E)")
    # bins: group consecutive boxes in ~8 bins
    nb = max(1, len(out)//10)
    for b in range(0, len(out), nb):
        grp = out[b:b+nb]
        la = grp[0]['c'][0]/(2*math.pi); lb = grp[-1]['c'][1]/(2*math.pi)
        Es = []
        for R0 in R0S:
            m = 0.0
            for g in grp:
                if any(sb > R0 for (sa, sb) in g['fails']): m = float('inf'); break
                for (sa, sb, E, typ, N, rN) in g['rows']:
                    if sb > R0: m = max(m, E)
            Es.append(m)
        cE = max(max([E*g['c'][1] for (sa, sb, E, typ, N, rN) in g['rows'] if sb > 10] + [0]) if not any(sb > 10 for (sa, sb) in g['fails']) else float('inf') for g in grp)
        rr = [g['real']['tot'] if g['real'] else float('inf') for g in grp]
        hyp = 'HYP' if any(not g['dXok'] for g in grp) else 'Thm'
        print(f"   [{la:7.2f},{lb:7.2f}]  " + "  ".join(f"{e:11.4g}" for e in Es) + f"   {cE:12.4g}   {max(rr):10.3g}   {hyp}")
