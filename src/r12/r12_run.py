# r12_run.py -- driver: rigorous box covering of lambda^2 in [L1, L2] x sigma in [6, min(10 sqrt c, c)] x Im z in [-1, 1]
#  usage: python r12_run.py n L1 L2 Mout [cratio] [sratio]
#  For every c-box (geometric, ratio cratio) and sigma-box (geometric from 6, ratio sratio) the best of
#     (a) middle chain + junction + outer tail   (representation via K_n e^{Gamma_n} Y7),
#     (b) outer chain from s_0 (|s_0| >= 40)     (representation via K_n Y3)
#  is recorded; plus the real ray s = 1 (middle representation, needed for Wt_n(1)).
import sys, math, time, pickle
sys.path.insert(0, '.')
import r12_chain as R
from r12_common import MidMu
from flint import arb

n = int(sys.argv[1]); L1 = float(sys.argv[2]); L2 = float(sys.argv[3]); Mout = float(sys.argv[4])
cr = float(sys.argv[5]) if len(sys.argv) > 5 else 1.02
sr = float(sys.argv[6]) if len(sys.argv) > 6 else 1.025
BAND = int(sys.argv[7]) if len(sys.argv) > 7 else 8
G2 = R.C[n]['G2']
phi = R.Phi(n); MM = MidMu(n)
re0 = arb(0.5, 1.0)          # Re s_0 = 1/2 - Im z,  |Im z| <= 1
NSUB = int(sys.argv[8]) if len(sys.argv) > 8 else 4
RHOS = tuple(float(x) for x in sys.argv[9].split(',')) if len(sys.argv) > 9 else (0.5, 0.6)
RESUB = [arb(-0.5 + (i + 0.5)*2/NSUB, 1/NSUB*1.000001) for i in range(NSUB)]   # Re s_0 sub-intervals for the middle chain
out = []
assert all('M81' in R.C[n]['mid'][r_] and 'G' in R.C[n]['mid'][r_] for r_ in RHOS) and 'real' in R.C[n], 'constants missing'
log = open(f'./r12_run_n{n}_{L1:g}_{L2:g}.log', 'w')
def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
P(f"n={n} lam2 in [{L1},{L2}] Mout={Mout} G2={G2} cratio={cr} sratio={sr}")
ca = 2*math.pi*L1
while ca < 2*math.pi*L2 - 1e-9:
    cb = min(ca*cr, 2*math.pi*L2)
    c = arb((ca + cb)/2, (cb - ca)/2*1.000001)
    Xb = R.Xball(n, c); t0 = time.time()
    smax = min(10*math.sqrt(ca), ca)          # zone II: 6 <= sigma <= min(10 sqrt c, c)  (lower end of the box: conservative upper limit below)
    smax = min(10*math.sqrt(cb), ca)
    # sigma-boxes, grouped in bands of BAND consecutive boxes sharing one outer chain
    boxes = []; sa = 6.0
    while sa < smax - 1e-9:
        sb = min(sa*sr, smax); boxes.append((sa, sb)); sa = sb
    worst = (0, None); fails = []; nm = no = 0; rows = []
    for b0 in range(0, len(boxes), BAND):
        grp = boxes[b0:b0 + BAND]
        bs = arb((grp[0][0] + grp[-1][1])/2, (grp[-1][1] - grp[0][0])/2*1.000001)
        k0 = R.band_k0(re0, bs)
        try: band, okb = R.outer_chain(c, re0, bs, k0, n, Xb, Mout, G2)
        except AssertionError: band = {}
        for (sa, sb) in grp:
            sig = arb((sa + sb)/2, (sb - sa)/2*1.000001)
            r = None; rs = []
            for rsub in RESUB:
                rr_ = R.mid_ray(c, rsub, sig, n, Xb, phi, Mout, G2, band=band, rhos=RHOS)
                if rr_ is None: rs = None; break
                rs.append(rr_)
            if rs: r = max(rs, key=lambda x: x['tot'])
            o = R.outer_ray(c, re0, sig, n, Xb, Mout, G2, band=band) if k0 == 0 else None
            cand = []
            if r is not None: cand.append((r['tot'], 'mid', r))
            if o is not None: cand.append((o['Lout'], 'out', o))
            if not cand: fails.append((sa, sb)); continue
            b = min(cand, key=lambda x: x[0])
            if b[1] == 'mid': nm += 1
            else: no += 1
            rows.append((sa, sb, b[0], b[1], b[2].get('N'), b[2].get('rN')))
            if b[0] > worst[0]: worst = (b[0], (sa, sb, b[1], b[2]))
    try: rr = R.mid_ray(c, arb(1), arb(0), n, Xb, phi, Mout, G2, real=MM, rhos=RHOS)
    except AssertionError: rr = None
    dX, dXok = R.dX_bound(n, ca)
    out.append(dict(c=(ca, cb), worst=worst, fails=fails, real=rr, rows=rows, dXok=dXok))
    lam_a, lam_b = ca/(2*math.pi), cb/(2*math.pi)
    P(f"lam2 [{lam_a:.3f},{lam_b:.3f}] c [{ca:.2f},{cb:.2f}] sig<= {smax:.1f}: worst E = {worst[0]:.4g} "
      f"(sig {worst[1][0]:.2f}-{worst[1][1]:.2f}, {worst[1][2]}) | c*E = {worst[0]*cb:.3g} | mid {nm} out {no} | "
      f"fails {[(round(a,2),round(b,2)) for a,b in fails][:4]}{'...' if len(fails)>4 else ''} | real ray E = {rr['tot'] if rr else None} | (E) {'Thm' if dXok else 'HYP'} [{time.time()-t0:.0f}s]"
      if worst[1] else f"lam2 [{lam_a:.3f},{lam_b:.3f}]: ALL FAIL {len(fails)}")
    pickle.dump(out, open(f'./r12_run_n{n}_{L1:g}_{L2:g}.pkl', 'wb'))
    ca = cb
