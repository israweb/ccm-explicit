# sew_partner.py -- (paper/formal_partner_sew.md, sections 1, 3, 5)
#  (1) mode 'HI':  hypothesis (H_I^(1)) from Theorem G3^(1):  on Z_I(6), |calW| >= w_I := m_W - C_R(6) eps^2,
#                  m_W = W0 (1 - 5 eps/(32 pi))/N1 (Re z^2 >= -1),  C_R(6) per certified cell (pg3_const.json) / 471.55 (lam^2 >= 1000);
#                  and the pin of Kcal_1 at z = 6 by G3^(1) instead of Prop. A.11:
#                  |calW(6)| >= calW_m(6) - C_R(6) eps^2,  calW_m(6) = W0 (1 + (eps/pi)(36/16 - 3/32))/N1 (real, > W0/N1);
#                  ln|Kcal_1| >= ln|calW(6)| - E_1 - ln|Y_7^(1)(1/2 + 6i)|   (D-II^(1)(a) at |s| < 40).
#  (2) mode 'fin L1 L2':  outer chain n = 1 and Lemma M_b^(1) on [L1, L2] (rou_partner code, E_1 table extended below 1040,
#                  formal_partner2 3.3) -> rou_partner_sew.{log,pkl}
#  (3) mode 'asm d...':  Rouche margins (rou_passemble.margins) on the new range with the G3-pin and the actual w_I.
import sys, math, json, pickle, os, time
sys.path.insert(0, '.')
from flint import arb, acb, ctx
import rou_partner as RP
ctx.prec = 100
PI = arb.pi(); D = './'
W0 = arb(2)**(arb(1)/4)*PI.sqrt()
N1SQ = arb(15)/(512*PI**2)
PG = json.load(open(D + 'pg3_const.json'))['rows']

def E1tab(lam2):
    if lam2 >= 1040: return RP_E1tab_old(lam2)
    if lam2 >= 100: return arb('6.33e-3')
    if lam2 >= 57.47: return arb('0.0125')
    if lam2 >= 27.64: return arb('0.0324')
    if lam2 >= 17.42: return arb('0.0705')
    if lam2 >= 13.05: return arb('0.1162')
    raise ValueError(lam2)
RP_E1tab_old = RP.E1tab
RP.E1tab = E1tab
BRK_NEW = [17.42, 27.64, 57.47, 100.0]

def CR6(lam2_lo, lam2_hi=None):
    """max C_R(6) over certified cells meeting [lam2_lo, lam2_hi]; 471.55 for lam^2 >= 1000 (A.4 gap)"""
    if lam2_lo >= 1000: return arb('471.55')
    hi = lam2_hi if lam2_hi is not None else lam2_lo
    S = [r['CR6'] for r in PG if r['lam2b'] > lam2_lo and r['lam2a'] <= hi]
    v = max(S) if S else 0.0
    if hi > 1000: v = max(v, 471.55)
    return arb(v)*(1 + arb('1e-9'))

def wI(lam2_lo, lam2_hi=None):
    eps = 1/arb(lam2_lo)
    mW = W0*(1 - 5*eps/(32*PI))/(1 + eps**2*N1SQ).sqrt()
    return mW - CR6(lam2_lo, lam2_hi)*eps**2

def ln_Kcal1_G3(lam2_lo, lam2_hi=None):
    eps = 1/arb(lam2_lo); s = acb(0.5, 6)
    Wm6 = W0/(1 + eps**2*N1SQ).sqrt()                  # lower bound of calW_m(6) (the eps-term is positive)
    W6 = Wm6 - CR6(lam2_lo, lam2_hi)*eps**2
    assert W6 > 0
    nu = RP.ball(0, 1/(2*math.pi*lam2_lo))
    lY7 = RP.lnY7odd(s, nu).real
    return RP.lo(W6.log() - E1tab(lam2_lo) - lY7)

def mode_HI():
    log = open(D + 'sew_HI.log', 'w')
    def P(s): print(s); log.write(s + '\n')
    bad = [r['lam2b'] for r in PG if not (W0*(1 - 5/arb(r['lam2a'])/(32*PI))/(1 + N1SQ/arb(r['lam2a'])**2).sqrt()
                                          - arb(r['CR6'])*(1 + arb('1e-9'))/arb(r['lam2a'])**2) > 0]
    P(f"(H_I^(1)) w_I > 0 on every certified cell with lam2 >= {max(bad) if bad else 13.0:.4f}")
    P("lam2      w_I >=     ln w_I >=    ln|Kcal_1| (G3-pin) >=   [old A.11-pin, lam2 >= 1040]")
    for L in (14.62, 15, 17.42, 20, 27.64, 30, 40, 46, 50, 57.47, 100, 200, 500, 999, 1000, 1040, 1.02e4, 1e5, 1.25e6, 1.5915e11):
        w = wI(L); k = ln_Kcal1_G3(L)
        old = RP.ln_Kcal1_lo(L)[0] if L >= 1040 else None
        P(f"{L:<10g} {float(w.lower()):.6f}   {float(w.log().lower()):.6f}    {float(k.lower()):.6f}" + (f"        [{float(old.lower()):.6f}]" if old is not None else ""))
    # monotonicity for lam^2 >= 1000: eps decreasing, C_R(6) = 471.55 fixed => w_I increasing; check also lam^2 -> infinity
    P(f"lim lam->inf: w_I -> W0 = {float(W0.mid()):.6f}, ln W0 = {float(W0.log().mid()):.6f}")

def mode_fin(L1, L2, tag='sew'):
    base = D + f'rou_partner_{tag}'
    for e in ('.pkl', '.log'):
        if os.path.exists(base + e): os.remove(base + e)
    out = []; log = open(base + '.log', 'a')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    import cov_core as CC
    O1 = RP.OuterX(1, CC.load_outc(0.5)[1])
    ca = 2*math.pi*L1; cmax = 2*math.pi*L2
    brk = [2*math.pi*b for b in BRK_NEW + RP.BRK]
    while ca < cmax*(1 - 1e-12):
        cb = min(ca*1.05, cmax)
        for b in brk:
            if ca < b < cb: cb = b
        t0 = time.time()
        cl = arb(ca); cu = arb(cb); nu = 1/RP.ball(ca, cb)
        Xu = RP.up(abs(RP.Xb1(nu, ca)))
        xb0 = 1.02*math.sqrt(cb/2)/ca
        rows = []; worst = None; fails = []
        for (xa, xb) in RP.xboxes1(xb0):
            o = O1.chain_x(cl, cu, xa, xb, Xu, RP.MOUT1)
            if o is None: fails.append(xa); rows.append((xa, xb, None, None)); continue
            kap = nu/RP.ball(xa, xb); rmin = None
            for y in RP.YB:
                r, inf = RP.resW1(xa, xb, nu, kap, y, o[1], ca)
                if r is None: rmin = None; break
                if rmin is None or r < rmin: rmin = r; info = inf
            if rmin is None: fails.append((xa, 'M')); rows.append((xa, xb, float(o[1].upper()), None)); continue
            rows.append((xa, xb, float(o[1].upper()), float(rmin.lower())))
            if worst is None or rmin < worst[0]: worst = (rmin, xa, info)
        out.append(dict(c=(ca, cb), rows=rows, xb=xb0))
        pickle.dump(out, open(base + '.pkl', 'wb'))
        first = next((i for i, r in enumerate(rows) if r[3] is not None), None)
        gap = first is None or any(r[3] is None for r in rows[first:])
        P(f"lam2 [{ca/(2*math.pi):.6g},{cb/(2*math.pi):.6g}] x_b={xb0:.4g} nx {len(rows)} first_ok={rows[first][0] if first is not None else None:.4g} "
          f"E1out<={max((r[2] for r in rows if r[2] is not None), default=float('nan')):.3g} "
          f"min ResW1={float(worst[0].lower()) if worst else float('nan'):.5f} at x={worst[1] if worst else 0:.4f} "
          f"fails {fails[:4]} {'GAP!' if gap else ''} [{time.time()-t0:.1f}s]")
        ca = cb
    P('# done')

def mode_asm(ds, tag='sew'):
    import rou_passemble as PA
    PA.E1tab = E1tab
    A = pickle.load(open(D + f'rou_partner_{tag}.pkl', 'rb'))
    log = open(D + 'sew_passemble.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    for d in ds:
        P(f"=== d = {d} ===  (G3-pin for ln|Kcal_1|; Z1 margin with the actual w_I)")
        keys = ['Z1', 'Z2_h', 'Z3_h', 'V', 'eps']
        P("lam2_lo     lam2_hi   " + "  ".join(f"{k:>10s}" for k in keys) + "   lnL_v    ln delta")
        for b in A:
            ca, cb = b['c']; l2a = ca/(2*math.pi); l2b = cb/(2*math.pi)
            lnK1 = ln_Kcal1_G3(l2a*(1 + 1e-12), l2b)
            m = PA.margins(ca, cb, b['rows'], b['xb'], d, lnK1)
            lw = wI(l2a*(1 + 1e-12), l2b).log()
            m['Z1'] = float((arb(m['Z1_h(H)']) + lw).lower())
            # eps-margin of Z_I also shifts by ln w_I (only if it was the minimum; recompute conservatively)
            m['eps'] = m['eps'] + min(0.0, float(lw.lower()))
            dl = PA.delta_L(m['eps'], cb, d)
            P(f"{l2a:10.5g} {l2b:10.5g} " + "  ".join(f"{m[k]:10.4g}" for k in keys) + f"  {m['lnL_v']:8.2f}  {dl[0]:.3f}")

if __name__ == '__main__':
    if sys.argv[1] == 'HI': mode_HI()
    elif sys.argv[1] == 'fin': mode_fin(float(sys.argv[2]), float(sys.argv[3]))
    elif sys.argv[1] == 'asm': mode_asm([int(x) for x in sys.argv[2:]] or [3, 7, 11, 19, 23, 1000003])
