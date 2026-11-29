# rev_rou_box.py -- revision of Theorem 5.4 (referee M2): the closed forms
#     V(lam)    = pi Theta(1/2) lam^2 - 17 ln lam^2 - VCONST          (Rouche margin on dPi' u dPi_I)
#     Ve(lam)   = pi Theta(1/2) lam^2 -  2 ln lam^2 - ECONST          (-ln eps_Pi)
#  are certified POINTWISE in lam (not only at box left endpoints).
#  Method: the outer-zone data Res_W of rou_outer_A.pkl are valid on the whole (c-box) x (x-box) (rou_outer.py, (ii)).
#  The c-dependence of all other terms is explicit, so for each c-box we bound  margin(c) - V(c)  from below on
#  sub-boxes [c1,c2] (adaptive bisection), with the pi Theta(1/2) lam^2 = (c/2) Theta(1/2) term cancelled symbolically:
#     (c/2) Theta(x) - (c/2) Theta(1/2) = (c/2)(Theta(x)-Theta(1/2)) >= 0 for x <= 1/2  (Theta decreasing on [0,1/2]),
#  every remaining term is monotone in c and is evaluated at the unfavourable end of [c1,c2].
#  Tail c >= 1e12 (rou_outer_T.pkl, valid for all c >= 1e12): each difference is shown increasing in c analytically
#  (coefficient of ln c positive; see the paper) and evaluated at c = 1e12 using the Lemma 5.2 linear form at T >= 1e12.
#  delta(lam): Lemma Delta with -ln eps >= Ve(lam_1) on [lam_1, lam_2] (a step function, values valid on each step).
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, ctx
import rou_assemble as RA
from rou_cartan import zlb
ctx.prec = 120
PI = arb.pi(); TWO_PI = 2*math.pi
VS = sys.argv[1] if len(sys.argv) > 1 else '31.8'; VCONST = arb(VS)
ES = sys.argv[2] if len(sys.argv) > 2 else '1.5'; ECONST = arb(ES)
KB = RA.KB
TH12 = RA.phi(arb('0.5'))
D = './'

def lgx(t, sig):   # ln|g| + pi t/4 lower bound, increasing in t for t >= 8
    return RA.lng_lo(t, sig) + PI*arb(t)/4

def diffs(c1, c2, rows, B, tail=False):
    """lower bounds on [c1,c2] for  vertical - V,  min_rows(horizontal Z3) - V,  -ln eps(Z3) - Ve"""
    c1a, c2a = arb(c1), arb(c2)
    lnR = -KB.log() - arb(11)/4*c2a.log() - arb('1e-250')           # -ln|R| - c, at c2 (decreasing in c)
    Vlog = 17*(c1a/TWO_PI).log() + VCONST                            # -(V - (c/2)Th(1/2)), at c1
    Elog = 2*(c1a/TWO_PI).log() + ECONST
    dh = de = None
    for (xa, xb, resw) in rows:
        common = (2/arb(3).sqrt()).log() - arb(8).log() - B + arb(resw)
        tl = 2*c1*xa if xa > 0 else 10*math.sqrt(c1)
        dth = c1a/2*(RA.phi(arb(xb)) - TH12)                            # >= 0 (xb <= 1/2); c1 is the unfavourable end
        assert dth >= 0 or dth.contains(0)
        dth = arb(max(0.0, float(dth.lower())))
        h = dth + common + RA.LZ3 + lgx(tl, 1.5) + lnR + Vlog
        e = dth + common + lgx(tl, 0.5) + lnR + Elog
        dh = h if dh is None or h < dh else dh
        de = e if de is None or e < de else de
        if xb >= 0.5 - 1e-12:
            # vertical side: t = T' in [c - 0.45, c], s* = sigma + iT', sigma in [1/2,3/2] (worst 1/2); Lemma Z at T = c - 0.45
            tv = c1 - 0.45
            if not tail:
                lz = zlb(c2 - 0.45, RA.CA, RA.CH)[0]
            else:   # linear form, valid for all T >= 1e12 (constant A(T) decreasing in T); evaluated at T = c2 - 0.45
                lz = zlb(c2 - 0.45, RA.CA, RA.CH)[0]
            dv = dth + common + lgx(tv, 0.5) + lnR + lz + Vlog
    return float(dv.lower()), float(dh.lower()), float(de.lower())

def certify_box(ca, cb, rows, B, tol=0.0, depth=0, out=None):
    dv, dh, de = diffs(ca, cb, rows, B)
    if min(dv, dh, de) > tol:
        out.append((ca, cb, dv, dh, de)); return True
    if depth > 40: out.append((ca, cb, dv, dh, de)); return False
    cm = math.sqrt(ca*cb) if cb/ca > 1.001 else (ca + cb)/2
    a = certify_box(ca, cm, rows, B, tol, depth + 1, out)
    b = certify_box(cm, cb, rows, B, tol, depth + 1, out)
    return a and b

if __name__ == '__main__':
    A = pickle.load(open(D + 'rou_outer_A.pkl', 'rb')); Tl = pickle.load(open(D + 'rou_outer_T.pkl', 'rb'))
    log = open(D + f'rev_rou_box_{VS}_{ES}.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    P(f"V = pi Th(1/2) lam^2 - 17 ln lam^2 - {VS};  Ve = pi Th(1/2) lam^2 - 2 ln lam^2 - {ES};  pi Th(1/2) = {float((PI*TH12).mid()):.6f}")
    allsub = []; ok = True
    worst = [1e99]*3
    for b in A:
        ca, cb = b['c']; E14, E10, B = RA.consts(ca/TWO_PI*(1 + 1e-12))
        rows = [(r[0], r[1], r[4]) for r in b['rows']]
        sub = []
        good = certify_box(ca, cb, rows, B, out=sub)
        ok = ok and good
        for s in sub:
            for i in range(3): worst[i] = min(worst[i], s[2 + i])
        # Z_I, Z_II, Pi_I pieces: box-level values (assembly) against V at the right end
        m = RA.box_margins(ca, cb, rows, B, E14, ca/TWO_PI)
        Vhi = float((PI*TH12*arb(cb/TWO_PI) - 17*arb(cb/TWO_PI).log() - VCONST).upper())
        Vehi = float((PI*TH12*arb(cb/TWO_PI) - 2*arb(cb/TWO_PI).log() - ECONST).upper())
        oth = min(m['Z1_h'], m['Z2_h'], m['PiI_v']) - Vhi; e2 = m['eps_Z2'] - Vehi
        ok = ok and oth > 0 and e2 > 0
        P(f"[{ca/TWO_PI:11.5g},{cb/TWO_PI:11.5g}] sub-boxes {len(sub):4d} {'OK ' if good else 'FAIL'}  "
          f"min(vert-V)={min(s[2] for s in sub):9.4f} min(Z3h-V)={min(s[3] for s in sub):10.4g} "
          f"min(-ln epsZ3-Ve)={min(s[4] for s in sub):9.4f}  Z1/Z2/PiI-V(hi)={oth:10.4g}  -ln epsZ2-Ve(hi)={e2:10.4g}")
        allsub += [(s[0], s[1]) for s in sub]
    # tail c >= 1e12: differences are increasing in c (paper, proof of Thm 5.4); evaluate at c = 1e12
    E14, E10, B = RA.consts(1.6e11)
    rows = [(r[0], r[1], r[2]) for r in Tl['rows']]
    dv, dh, de = diffs(1e12, 1e12, rows, B, tail=True)
    P(f"tail c >= 1e12 (at c = 1e12): vert-V={dv:.4f}  Z3h-V={dh:.4g}  -ln eps-Ve={de:.4f}")
    ok = ok and min(dv, dh, de) > 0
    P(f"min over all finite sub-boxes: vert-V={worst[0]:.4f}, Z3h-V={worst[1]:.4f}, -ln eps-Ve={worst[2]:.4f}")
    P(f"ALL CERTIFIED: {ok}")
    pickle.dump(dict(sub=allsub, ok=ok), open(D + 'rev_rou_box.pkl', 'wb'))
