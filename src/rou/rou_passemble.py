# rou_passemble.py -- assembly of the explicit Rouche theorem for the partner (paper/formal_rouche.md, section 8).
#  Inputs: rou_partner_A.pkl (lam^2 in [1040, 1.59e11]), rou_partner_T.pkl (c >= 1e12); (P-pin) ln|Kcal_1|; Theorem B^(d)
#  (|R^(d)| <= 10.4 d^{3/4} c^{5/4} e^{-c}, |Re z| <= c, |Im z| <= 1); Lemma Z^(d) (rou_cartan, q = d); hypothesis (H_I^(1)):
#  |calW(z)| >= w_I for |Re z| <= 6, |Im z| <= 1 (we report the margins for w_I = 1, i.e. ln w_I = 0; the margin shifts by ln w_I).
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, ctx
from rou_cartan import zlb
ctx.prec = 100
PI = arb.pi(); D = './'
LZ3 = (arb(3).zeta()/arb(1.5).zeta()).log(); LZ4 = (arb(4).zeta()/arb(2).zeta()).log()
KB1 = arb('10.4'); CA, CH = 1.033, 0.45; X0 = 0.5
import rou_partner as RP

def phi(x): x = arb(x); return 2*(x*x.asin() + (1 - x*x).sqrt()) - PI*x
def lngchi_lo(t, sig, d):
    """ln|g_chi(sig+it)| >= ((sig+1)/2) ln(d/pi) + (sig/2) ln(t/2) - pi t/4 + (1/2) ln 2pi - xi^3/(3 tau^2) - 1/(6 tau)"""
    t = arb(t); xi = (arb(sig) + 1)/2; tau = t/2
    return xi*(arb(d)/PI).log() + arb(sig)/2*tau.log() - PI*t/4 + (2*PI).log()/2 - xi**3/(3*tau*tau) - 1/(6*tau)
def lnR1_up(c, d): c = arb(c); return KB1.log() + arb(3)/4*arb(d).log() + arb(5)/4*c.log() - c

def CY(lam2, tb):
    """crude: |sum_a nu^a L_a(s)| <= sum_a nu^a sum_j |N_a[j]| S^j,  S = |s| <= sqrt(9/4 + tb^2)"""
    from fractions import Fraction as F
    nu = 1/arb(2*math.pi*lam2); S = (arb(2.25) + arb(tb)**2).sqrt(); tot = arb(0); nua = arb(1)
    for a in range(1, len(RP.FM1['N'])):
        nua = nua*nu
        tot += nua*sum((abs(arb(F(co).numerator)/F(co).denominator)*S**j for j, co in enumerate(RP.FM1['N'][a])), arb(0))
    return tot

def lnL_v(T, d): v, H, smin = zlb(T, CA, CH, q=d); return v

def lnMf_L(t, rho2, d, b_re=2.0):
    z32 = arb(1.5).zeta().log()
    bm1 = (arb(b_re - 1)**2 + arb(t)**2).sqrt() + rho2; bp1 = (arb(b_re + 1)**2 + arb(t)**2).sqrt() + rho2
    smin = arb(b_re) - rho2
    c2 = max(arb(0), (d*bp1/(2*PI)).log())
    c3 = arb(2).log() + arb(1)/9 + max(arb(0), (0.5 - smin)*(d*bm1/(2*PI)).log()) if smin < -0.5 else arb(-1e9)
    return z32 + arb(max(0.0, float(c2.upper()), float(c3.upper())))

def delta_L(lneps_neg, cmax, d):
    best = None; r = 1.5
    for r1 in (2.0, 2.5, 3.0, 4.0, 5.0):
        k = (r1 + r)/(r1 - r)
        for fac in (1.5, 2.0, 2.718281828, 3.5, 5.0):
            rho2 = fac*(r + r1); worst = None; t1 = 0.0
            while t1 < cmax:
                t2 = min(cmax, max(16.0, t1*2))
                lnMf = lnMf_L(t2, rho2, d); lnm = LZ4
                n = (lnMf - lnm)/(arb(rho2)/(r + r1)).log()
                num = -arb(lneps_neg) + (k - 1)*lnMf - k*lnm
                val = float('inf') if not num < 0 else math.log(r1) + float((num/n).upper())
                worst = val if worst is None or val > worst else worst
                t1 = t2
            if best is None or worst < best[0]: best = (worst, r1, rho2)
    return best

def E1tab(l): return RP.E1tab(l)

def margins(ca, cb, rows, xb0, d, lnK1, tail=False):
    lam2lo = ca/(2*math.pi); out = {}
    mh = None; meps = None; mv0 = None
    first = next(i for i, r in enumerate(rows) if r[3] is not None)
    assert all(r[3] is not None for r in rows[first:])
    rows = rows[first:]; xb0 = rows[0][0]
    for (xa, xb, E1o, rw) in rows:
        t_lo = 2*ca*xa if xa > 0 else 10*math.sqrt(ca)      # tail box [0,1e-6]: Z_III points have t >= 10 sqrt c
        common = lnK1 - arb(2).log() + arb(rw) - arb(1)/2*arb(d).log()
        rest = -(KB1.log() + arb(3)/4*arb(d).log() + arb(5)/4*arb(cb).log())
        main = arb(ca)/2*phi(xb)
        m_h = main + common + LZ3 + lngchi_lo(t_lo, 1.5, d) + PI*arb(t_lo)/4 + rest
        # sigma-derivative of the bound lngchi_lo is (1/2) ln(d t/2pi) + O(1/t^2) > 0 for t >= 6, d >= 3: the minimum over
        # sigma in [1/2, 3/2] is at sigma = 1/2 for EVERY d (round-5 fix; the earlier 'd > pi else 1.5' took the maximum for d = 3)
        sig_w = 0.5
        m_e = main + common + lngchi_lo(t_lo, sig_w, d) + PI*arb(t_lo)/4 + rest
        mh = m_h if mh is None or m_h < mh else mh
        meps = m_e if meps is None or m_e < meps else meps
        if xb >= X0 - 1e-12: mv0 = m_e
    out['Z3_h'] = float(mh.lower())
    lz = lnL_v(cb*2*X0, d); out['lnL_v'] = float(lz.lower())
    out['V'] = float((mv0 + lz).lower())
    # Z_II-low: 6 <= |t| <= tb = 2 cb xb0 (D-II^(1)(a)):  |calW| >= (2 - e^{E1}) |Kcal_1| e^{-C_Y}
    tb = 2*cb*xb0 if not tail else 10*math.sqrt(cb)
    lW = (2 - E1tab(lam2lo).exp()).log() + lnK1 - CY(lam2lo, tb)
    # points of Z_II-low with |s| >= 40 may be served by form (b) in D-II^(1): bound that case too (Res_W1 with E = E_1(lam))
    nu = 1/RP.ball(ca, cb); xa = 20/ca; E1 = E1tab(lam2lo)
    if tail:      # one box x in [0, 5/sqrt(C2)], kappa = nu/x in [0, 1/20] (|s| >= 40), nu in [0, 1/C2]
        nu = RP.ball(0, 1/ca); kap = RP.ball(0, 0.05)
        for y in RP.YB:
            r, inf = RP.resW1(0.0, 5/math.sqrt(ca), nu, kap, y, E1, ca, tail=True)
            assert r is not None
            lWb = lnK1 - arb(2).log() + r
            if lWb < lW: lW = arb(lWb.lower())
        xa = xb0
    while xa < xb0:
        xb_ = min(xb0, xa*1.2); kap = nu/RP.ball(xa, xb_)
        for y in RP.YB:
            r, inf = RP.resW1(xa, xb_, nu, kap, y, E1, ca)
            assert r is not None
            lWb = lnK1 - arb(2).log() + r              # + pi lam^2 S(x) >= 0 dropped
            if lWb < lW: lW = arb(lWb.lower())
        xa = xb_
    mII = lW - arb(1)/2*arb(d).log() + LZ3 + lngchi_lo(arb(6), 1.5, d) + PI*arb(6)/4 - PI*arb(tb)/4 + arb(ca) \
          - (KB1.log() + arb(3)/4*arb(d).log() + arb(5)/4*arb(cb).log())
    out['Z2_h'] = float(mII.lower())
    sig_w = 0.5                                   # minimum over sigma in [1/2, 3/2] at sigma = 1/2 for every d (t = 6)
    eII = lW - arb(1)/2*arb(d).log() + lngchi_lo(arb(6), sig_w, d) + PI*arb(6)/4 - PI*arb(tb)/4 + arb(ca) \
          - (KB1.log() + arb(3)/4*arb(d).log() + arb(5)/4*arb(cb).log())
    # Z_I under (H_I^(1)) with w_I = 1:  |g_chi(sigma+it)| >= min over |t| <= 6
    def gl(sa, sb, ta, tb, dep=0):
        s = acb(arb((sa + sb)/2, (sb - sa)/2*1.000001), arb((ta + tb)/2, (tb - ta)/2*1.000001))
        v = abs((arb(d)/PI)**((s + 1)/2)*((s + 1)/2).gamma()).lower()
        if v > 0 or dep > 12: return v
        if (sb - sa) > (tb - ta): m = (sa + sb)/2; return min(gl(sa, m, ta, tb, dep + 1), gl(m, sb, ta, tb, dep + 1), key=lambda a: float(a.lower()) if a > 0 else -1)
        m = (ta + tb)/2; return min(gl(sa, sb, ta, m, dep + 1), gl(sa, sb, m, tb, dep + 1), key=lambda a: float(a.lower()) if a > 0 else -1)
    gh = min((gl(1.5, 1.5, 6*k/120, 6*(k + 1)/120) for k in range(120)), key=lambda a: float(a.lower()))
    ge = min((gl(0.5 + 0.1*m, 0.6 + 0.1*m, 6*k/120, 6*(k + 1)/120) for k in range(120) for m in range(10)), key=lambda a: float(a.lower()))
    assert gh > 0 and ge > 0
    eI = arb(ge).log() - arb(1)/2*arb(d).log() - lnR1_up(cb, d) - arb(cb) + arb(ca)
    hI = arb(gh).log() - arb(1)/2*arb(d).log() - lnR1_up(cb, d) - arb(cb) + arb(ca)
    out['Z1_h(H)'] = float((hI + LZ3).lower())
    out['eps'] = min(float(meps.lower()), float(eII.lower()), float(eI.lower()))
    return out

if __name__ == '__main__':
    A = pickle.load(open(D + 'rou_partner_A.pkl', 'rb')); Tl = pickle.load(open(D + 'rou_partner_T.pkl', 'rb'))
    log = open(D + 'rou_passemble.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    for d in [int(x) for x in sys.argv[1:]] or [3, 7, 11, 19, 23]:
        P(f"=== d = {d} ===  (margins for w_I = 1; add ln w_I to Z1_h(H) and to eps)")
        keys = ['Z1_h(H)', 'Z2_h', 'Z3_h', 'V', 'eps']
        P("lam2_lo     lam2_hi   " + "  ".join(f"{k:>10s}" for k in keys) + "   lnL_v    ln delta")
        allm = []
        for b in A:
            ca, cb = b['c']
            if cb - ca < 1e-9*ca: continue
            lnK1, _, _ = RP.ln_Kcal1_lo(ca/(2*math.pi)*(1 + 1e-12))
            m = margins(ca, cb, b['rows'], b['xb'], d, lnK1); allm.append((ca, cb, m))
        lnK1, _, _ = RP.ln_Kcal1_lo(1.5915e11)
        rows = [(xa, xb, Tl['E1'], rw) for (xa, xb, rw) in Tl['rows']]
        m = margins(1e12, 1e12*(1 + 1e-9), rows, None, d, lnK1, tail=True); allm.append((1e12, float('inf'), m))
        for (ca, cb, m) in allm:
            dl = delta_L(m['eps'], cb if cb != float('inf') else ca*10, d)
            P(f"{ca/(2*math.pi):10.5g} {cb/(2*math.pi):10.5g} " + "  ".join(f"{m[k]:10.4g}" for k in keys)
              + f"  {m['lnL_v']:8.2f}  {dl[0]:.3f} (r1={dl[1]}, rho2={dl[2]:.2f})")
        P("MIN: " + ", ".join(f"{k}={min(mm[k] for _,_,mm in allm):.4g}" for k in keys))
