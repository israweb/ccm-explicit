# rou_partner.py -- explicit Rouche for the partner F^(d) = d^{-1/2} calW Xi_chi + R^(d) (paper/formal_rouche.md, section 8).
#  calW(z) = (1/2)[Wt_1(s) + Wt_1(1-s)],  Wt_1 = Wt^e_1 / g_K,  g_K(s) = Gamma((s+1)/2)/(sqrt(pi) Gamma(s/2)) (gauge, formal_partner2 2.1).
#  Pieces:  (P-pin) |Kcal_1| from Prop. A.11 at z = 6 + D-II^(1)(a)  (lam^2 >= 1040);
#           (P-III) form (b) of Wt_1 by the outer chain (n = 1, M_out = 18.39) and the multiplier Res_W1 on x >= x_b(c);
#           (P-IIlow) 6 <= |Re z| <= 2 c x_b: D-II^(1)(a) with a crude bound of |Y_7^(1)|;
#           Lemma Z^(d) (rou_cartan with q = d), Theorem B^(d), delta-lemma for L(s, chi).
#  The compact zone |Re z| <= 6 (all Im z) is the hypothesis (H_I^(1)) |calW| >= w_I there (G3^(1) is not proved).
import sys, math, pickle, time, os
sys.path.insert(0, '.')
import pt2_core                                     # registers n = 1 in r12_chain / cov_core
from rou_lib import *
from rou_lib import _peu
from rou_outer import ball, xlnx, YB, chain_tail as _ct
from rou_cartan import zlb
from pt2_lib import FM1, dX_bound1, BK
from fractions import Fraction as F
import cov_core as CC

MOUT1 = arb('18.39'); C2 = 1e12
W0 = arb(2)**(arb(1)/4)*PI.sqrt()
I = acb(0, 1)

def E1tab(lam2):
    if lam2 >= 1.5915e11: return arb('6.90e-7')
    if lam2 >= 1.25e6: return arb('7.81e-7')
    if lam2 >= 1e5: return arb('1.91e-6')
    if lam2 >= 1.02e4: return arb('1.62e-5')
    if lam2 >= 1040: return arb('2.43e-4')
    raise ValueError
BRK = [1040.0, 1.02e4, 1e5, 1.25e6, 1.5915e11]

def Xb1(nu, c_lo):
    X = arb(3); nua = arb(1)
    for a in range(1, len(FM1['kap'])):
        nua = nua*nu; X -= fa(F(FM1['kap'][a]))*nua
    dX, _ = dX_bound1(c_lo)
    return X + arb(0, dX*1.0000001)

def lnY7odd(s, nu):
    tot = acb(0); nua = acb(1)
    for a in range(1, len(FM1['N'])):
        nua = nua*nu; La = acb(0)
        for co in reversed(FM1['N'][a]): La = La*s + fa(F(co))
        tot += nua*La
    return tot

def l1(e):
    """ln(1+e)/e for |e| <= 0.05 (series + remainder; e may be a ball containing 0)"""
    s = acb(0); p = acb(1)
    for k in range(13): s += p/(k + 1); p = -p*e
    return s + acb(arb(0, 1), arb(0, 1))*abs(e)**13/(1 - abs(e))*1.0000001

def rho_g(eta, r_lo):
    """rho_g(s) = ln g_K(s) - (1/2) ln(s/2) + (1/2) ln pi  as a function of eta = 1/s (|eta| <= 1/40), plus |G| <= e_G(|s|)"""
    v = l1(eta)/2 - (1 + eta)*l1(2*eta) + arb(1)/2
    i1 = 2*eta/(1 + eta); i2 = 2*eta/(1 + 2*eta)
    for k in (1, 2, 3):
        v += fa(BK[k])/(2*k*(2*k - 1))*(i1**(2*k - 1) - i2**(2*k - 1))
    eg = 2*16*arb(1)/30/56*((arb(r_lo) - 2)/2)**-7
    return v + acb(arb(0, 1), arb(0, 1))*eg

def resW1(xa, xb, nu, kap, y, E1o, c_lo, tail=False):
    """lower bound of Res_W1:  ln|calW(z)| >= ln|Kcal_1| - ln 2 + pi lam^2 S(x) + Res_W1  on the box (form (b), single mode)"""
    x = ball(xa, xb); X = Xb1(nu, c_lo)
    a1 = arb(0.5) - y; a2 = arb(0.5) + y
    w1 = x*acb(a1*kap/2, 1); w2 = x*acb(a2*kap/2, 1)
    sinv1 = kap/(2*acb(a1*kap/2, 1)); sinv2 = kap/(2*acb(a2*kap/2, 1))
    r_lo = 2*float((x*arb(1)/arb(kap.upper())).lower()) if float(kap.upper()) > 0 else 1e30      # |s| >= t = 2x/nu = 2/kappa
    r_lo = max(r_lo, 40.0)
    def nuA23s(w, sinv, a):
        q = sq1p(w); u = w + q; v = u*u + 1
        Lr = (acb(a*kap/2, 1)/(1 + q)).log()
        nuL = kap*xlnx(xa, xb) + nu*Lr
        return _peu(NUM2, u, X)*sinv/(48*v**3) + (X*X + 5)/32*nuL + _peu(NUM3, u, X)*sinv*sinv/(384*u*v**6) + nu*3*X*(X*X + 7)/256*nuL
    seg1 = x*acb(ball(min(0, float(a1.lower())), max(0, float(a1.upper())))*kap/2, 1)
    corr = -(a1*a1)*nu/8*abs(1/sq1p(seg1))
    rg1 = rho_g(sinv1, r_lo); rg2 = rho_g(sinv2, r_lo)
    part1 = corr + A1_noln(w1, X).real + nuA23s(w1, sinv1, a1).real - rg1.real
    # ((X-3)/4) ln(|s1|/40):  X - 3 = -(7/4) nu - ... < 0;  ln(|s1|/40) in [0, ln(1/(40 nu)) + 0.0002]
    dX3 = (X - 3)/4
    if tail:
        nh = arb(nu.upper()); lnsterm = lo(-arb(2)/4*(nh*(1/nh).log() + arb('0.0002')*nh))
        assert (X - 3 + 2*nh) > 0 or float(nu.lower()) == 0
    else:
        lnsterm = lo(dX3*up((1/(40*nu)).log() + arb('0.0002')))
    # normalisation at s = 40:  Re[ln Y7(40) - c Phi(w40) - A1_noln(w40) - nA40 + rho_g(40)] - ((X-1)/4) ln 40 + (1/2) ln 40 ... combined:
    w40 = 20*nu; q40 = (1 + w40*w40).sqrt(); u40 = w40 + q40; v40 = u40*u40 + 1
    cPhi40 = -200*nu + arb(0, 1)*160000*nu**3/11
    A1n40 = u40.log()/4 - X/4*(1 + q40).log() - (1 + w40*w40).log()/4
    nuL40 = nulnnu(nu, 20.0) - nu*(1 + q40).log()
    nA40 = _peu(NUM2, acb(u40), acb(X))/(48*40*v40**3) + (X*X + 5)/32*nuL40 \
           + _peu(NUM3, acb(u40), acb(X))/(384*1600*u40*v40**6) + nu*3*X*(X*X + 7)/256*nuL40
    norm = lnY7odd(acb(40), nu).real - (cPhi40 + A1n40 + nA40.real) + rho_g(acb(1)/40, 40.0).real
    # (X-1)/4 (ln|w1| - ln w40) - (1/2)(ln|s1/2| - ln 20) = ((X-3)/4) ln(|s1|/40): the term lnsterm above
    # --- rho = conj(A(s2))/A(s1), A = Y3/g_K
    segc = x*acb(ball(-0.25, 0.75)*kap, 1)
    iqc = abs(1/sq1p(segc))
    ReD = (-y*segc.asinh().real) + (A1_noln(w2, X) - A1_noln(w1, X)).real \
          + (X - 3)/8*((a2*a2*kap*kap/4 + 1)/(a1*a1*kap*kap/4 + 1)).log() \
          + (nuA23s(w2, sinv2, a2) - nuA23s(w1, sinv1, a1)).real - (rg2 - rg1).real
    Dl = arb(3)/4*nu*iqc
    ImD = x.asin()/2 + arb(0, 1)*Dl - (A1_noln(w1, X) + A1_noln(w2, X)).imag \
          - (X - 3)/4*(PI - (a1*kap/2).atan() - (a2*kap/2).atan()) - (nuA23s(w1, sinv1, a1) + nuA23s(w2, sinv2, a2)).imag \
          + (rg1 + rg2).imag
    rho = acb(ReD, ImD).exp(); arho = abs(rho)
    M = abs(1 + rho) - (E1o.exp() - 1)*(1 + arho)
    if not M > 0: return None, dict(one_rho=float(abs(1 + rho).lower()))
    return lo(part1 + lnsterm + norm + M.log()), dict(one_rho=float(abs(1 + rho).lower()), M=float(M.lower()),
                                                     part1=float(part1.lower()), norm=float(norm.lower()))

def ln_Kcal1_lo(lam2_lo):
    """(P-pin):  |calW(6) - W0| <= K_D eps/|gamma_1(1/2+6i)|  (Prop. A.11, eps <= 1e-3, K_D <= 3.54 + 0.01),
       calW(6) = (1/2) Kcal_1 Y7(s)(e^d1 + e^d2), |d_i| <= E_1  =>  |Kcal_1| >= (W0 - K_D eps/|gamma_1|) e^{-E_1}/|Y7(1/2+6i)|"""
    eps = 1/arb(lam2_lo); s = acb(0.5, 6)
    gam1 = abs(PI**(-(s + 1)/2)*((s + 1)/2).gamma())
    nu = ball(0, 1/(2*math.pi*lam2_lo))
    lY7 = lnY7odd(s, nu).real
    val = (W0 - arb('3.55')*eps/gam1).log() - E1tab(lam2_lo) - lY7
    return lo(val), float(gam1.lower()), float(up(lY7).upper())

def xboxes1(xa):
    out = []; x = xa
    while x < 0.5 - 1e-12:
        x2 = min(0.5, x*1.08 if x < 0.2 else x + 0.01); out.append((x, x2)); x = x2
    return out

def run(tag):
    base = D + f'rou_partner_{tag}'
    out = pickle.load(open(base + '.pkl', 'rb')) if os.path.exists(base + '.pkl') else []
    log = open(base + '.log', 'a')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    O1 = OuterX(1, CC.load_outc(0.5)[1])
    ca = out[-1]['c'][1] if out else 2*math.pi*1040
    cmax = C2; brk = [2*math.pi*b for b in BRK]
    while ca < cmax*(1 - 1e-12):
        q = 1.05 if ca < 6.3e4 else (1.1 if ca < 6.3e5 else (1.5 if ca < 1e8 else 2.0))
        cb = min(ca*q, cmax)
        for b in brk:
            if ca < b < cb: cb = b
        t0 = time.time(); lam2lo = ca/(2*math.pi)
        cl = arb(ca); cu = arb(cb); nu = 1/ball(ca, cb)
        Xu = up(abs(Xb1(nu, ca)))
        # first x with a successful chain: x_b ~ sqrt(cu/2)/cl
        xb0 = 1.02*math.sqrt(cb/2)/ca
        rows = []; worst = None; fails = []; xstart = None
        for (xa, xb) in xboxes1(xb0):
            o = O1.chain_x(cl, cu, xa, xb, Xu, MOUT1)
            if o is None: fails.append(xa); rows.append((xa, xb, None, None)); continue
            if xstart is None: xstart = xa
            kap = nu/ball(xa, xb); rmin = None
            for y in YB:
                r, inf = resW1(xa, xb, nu, kap, y, o[1], ca)
                if r is None: rmin = None; break
                if rmin is None or r < rmin: rmin = r; info = inf
            if rmin is None: fails.append((xa, 'M')); rows.append((xa, xb, float(o[1].upper()), None)); continue
            rows.append((xa, xb, float(o[1].upper()), float(rmin.lower())))
            if worst is None or rmin < worst[0]: worst = (rmin, xa, info)
        out.append(dict(c=(ca, cb), rows=rows, xb=xb0))
        pickle.dump(out, open(base + '.pkl', 'wb'))
        P(f"lam2 [{lam2lo:.6g},{cb/(2*math.pi):.6g}] x_b={xb0:.4g} nx {len(rows)} E1out<={max(r[2] for r in rows if r[2] is not None):.3g} "
          f"min ResW1={float(worst[0].lower()):.5f} at x={worst[1]:.4f} info={worst[2]} fails {fails[:4]} [{time.time()-t0:.1f}s]")
        ca = cb
    P('# done')

def run_tail(tag):
    base = D + f'rou_partner_{tag}'
    log = open(base + '.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    import rou_outer
    rou_outer.MOUT[1] = MOUT1
    E1, k1, t1 = _ct(1)
    P(f"Lemma O_T (n=1): L_out <= {float(E1.upper()):.3g} for c >= 1e12")
    nu = ball(0, 1/C2)
    edges = [0.0, 1e-6]
    while edges[-1] < 0.5 - 1e-12:
        e = edges[-1]; edges.append(min(0.5, e*1.25 if e < 0.2 else e + 0.01))
    rows = []; worst = None
    for xa, xb in zip(edges[:-1], edges[1:]):
        kh = xb/25 if xa == 0 else min(xb/25, 1/(C2*xa))
        kap = ball(0, kh); rmin = None
        for y in YB:
            r, inf = resW1(xa, xb, nu, kap, y, E1, C2, tail=True)
            assert r is not None, (xa, inf)
            if rmin is None or r < rmin: rmin = r; info = inf
        rows.append((xa, xb, float(rmin.lower())))
        if worst is None or rmin < worst[0]: worst = (rmin, xa, info)
    pickle.dump(dict(rows=rows, E1=float(E1.upper())), open(base + '.pkl', 'wb'))
    P(f"tail (n=1): min ResW1 = {float(worst[0].lower()):.5f} at x = {worst[1]:.3g}, info {worst[2]}")

if __name__ == '__main__':
    if sys.argv[1] == 'fin': run(sys.argv[2])
    elif sys.argv[1] == 'tail': run_tail(sys.argv[2])
    elif sys.argv[1] == 'pin':
        for l2 in (1040, 1.02e4, 1e5, 1.25e6, 1.5915e11):
            print(l2, ln_Kcal1_lo(l2), 'ln W0 =', float(W0.log().mid()))
