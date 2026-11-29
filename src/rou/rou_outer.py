# rou_outer.py -- outer zone Z_III for the explicit Rouche theorem (paper/formal_rouche.md, sections 3-4).
#  For each (c-box, x-box), x = Re z/(2c) in [5/sqrt(c), 1/2]  (Z_III, |Im z| <= 1):
#   (i)  form (b) for n = 4 and n = 0 by the closed-form outer chain from s_0 (rou_lib.OuterX):  E^out_4, E^out_0;
#   (ii) the form-(b) multiplier (Lemma M_b): a rigorous lower bound  Res_W  such that for all z in the box
#        ln|W(z)| >= ln(2/sqrt3) - ln 8 - B(lam) + pi lam^2 S(x) + Res_W,
#        where B(lam) bounds |ln(16 Kcal_0 Kcal_4) - ln(2/sqrt3)| (D-II*, formal_J0_KD 2.4).
#  usage: python rou_outer.py mode tag      mode = 'fin' (c in [c0, C2] by boxes) | 'tail' (c >= C2, nu in [0, 1/C2])
import sys, math, pickle, time, os
sys.path.insert(0, '.')
from rou_lib import *
from rou_lib import _peu, _pe

MOUT = {4: arb('168.3'), 0: arb('7.60')}
C2 = 1e12
LAM_BREAK = [100.0, 1040.0, 1.5915e11]          # E^(1), B tables (formal_cover 8, formal_J0_KD 2.4) change here

def consts(lam2_lo):
    """E^(1)_4, E^(1)_0, B (R0 = 8) valid on [lam2_lo, next break)"""
    if lam2_lo >= 1.5915e11: return arb('6.9e-6'), arb('2.5e-8'), arb('4.9e-3')
    if lam2_lo >= 1040: return arb('1.2e-3'), arb('1.57e-3'), arb('0.0180')
    if lam2_lo >= 100: return arb('0.0270'), arb('1.57e-3'), arb('0.518')
    raise ValueError

def Xb(n, nu, c_lo):
    kap = FM[n]['kap']; X = arb(2*n + 1); nua = arb(1)
    for a in range(1, len(kap)):
        nua = nua*nu; X -= fa(kap[a])*nua
    dX, _ = dX_bound(n, c_lo)
    return X + arb(0, dX*1.0000001)

def ball(a, b): return arb((a + b)/2, (b - a)/2*1.0000001 + 1e-300)

def xlnx(xa, xb):
    f = lambda t: 0.0 if t == 0 else t*math.log(t)
    pts = [xa, xb] + ([math.exp(-1)] if xa < math.exp(-1) < xb else [])
    v = [f(p) for p in pts]; lo_, hi_ = min(v), max(v)
    return arb((lo_ + hi_)/2, (hi_ - lo_)/2 + 1e-15)

I = acb(0, 1)

def resW(xa, xb, nu, kap, y, E4, E0, E14, E10, c_lo, tail=False):
    """lower bound of Res_W over x in [xa,xb], nu in nu (ball), kappa = nu/x in kap (ball), y in y (ball)."""
    x = ball(xa, xb)
    X4 = Xb(4, nu, c_lo); X0 = Xb(0, nu, c_lo)
    a1 = arb(0.5) - y; a2 = arb(0.5) + y
    w1 = x*acb(a1*kap/2, 1); w2 = x*acb(a2*kap/2, 1)
    sinv1 = kap/(2*acb(a1*kap/2, 1)); sinv2 = kap/(2*acb(a2*kap/2, 1))      # 1/s_j = nu/(2 w_j)
    # nu*L term needs care when x is small: nu*ln(w/(1+q)) = nu*ln x + nu*ln((a k/2 + i)/(1+q))
    def nuA23s(w, sinv, a, X):
        q = sq1p(w); u = w + q; v = u*u + 1
        Lr = (acb(a*kap/2, 1)/(1 + q)).log()                  # ln(w/(1+q)) - ln x
        nuL = kap*xlnx(xa, xb) + nu*Lr                          # nu ln x = kappa * x ln x
        t2 = _peu(NUM2, u, X)*sinv/(48*v**3) + (X*X + 5)/32*nuL
        t3 = _peu(NUM3, u, X)*sinv*sinv/(384*u*v**6) + nu*3*X*(X*X + 7)/256*nuL
        return t2 + t3
    # --- main mode n = 4 at s1:  -(a1^2 nu/8) sup|1/q| + Re A1_noln(w1) + Re nuA23(w1)
    seg1 = x*acb(ball(min(0, float(a1.lower())), max(0, float(a1.upper())))*kap/2, 1)
    iq = abs(1/sq1p(seg1)); corr = -(a1*a1)*nu/8*iq
    part1 = corr + A1_noln(w1, X4).real + nuA23s(w1, sinv1, a1, X4).real
    # ((X4-9)/4) ln|s1|  with ln|s1| <= ln(1.0001 * 2x/nu) <= ln(1/nu) + ln(1.0002)  (x <= 1/2)
    dX9 = (X4 - 9)/4
    if tail:
        # X4 - 9 = -sum kap_a nu^a +- dX >= -11 nu (kap_1 = 43/4, nu <= 1e-12);  ln|s| <= ln(1/nu) + 0.0002;
        # nu ln(1/nu) increasing on (0, 1/e):  dX9 ln|s| >= -(11/4)(nh ln(1/nh) + 0.0002 nh)
        nh = arb(nu.upper()); assert float(nh.upper()) < 1e-6
        assert ((X4 - 9) + 11*nh) > 0 or float(nu.lower()) == 0
        lnsterm = lo(-arb(11)/4*(nh*(1/nh).log() + arb('0.0002')*nh))
    else:
        lnsmax = (1/nu).log() + arb('0.0002')
        lnsterm = lo(dX9*up(lnsmax)) if dX9 < 0 else arb(0)
    # -ln|1 - 1/s1|
    om = -(abs(1 - sinv1)).log()
    # normalisation at s = 40 and s = 1 (Y7), and Y3_4(40)
    w40 = 20*nu
    cPhi40 = -200*nu + arb(0, 1)*(20*nu)**4/11*(1/nu if not tail else arb(1e12))   # |c Phi(w) + c w^2/2| <= c|w|^4/11
    if tail: cPhi40 = -200*nu + arb(0, 1)*160000*nu**3/11
    else: cPhi40 = -200*nu + arb(0, 1)*160000*nu**3/11
    q40 = (1 + w40*w40).sqrt(); u40 = w40 + q40
    A1n40 = u40.log()/4 - X4/4*(1 + q40).log() - (1 + w40*w40).log()/4
    v40 = u40*u40 + 1
    nuL40 = nulnnu(nu, 20.0) - nu*(1 + q40).log()
    nA40 = _peu(NUM2, acb(u40), acb(X4))/(48*40*v40**3) + (X4*X4 + 5)/32*nuL40 \
           + _peu(NUM3, acb(u40), acb(X4))/(384*1600*u40*v40**6) + nu*3*X4*(X4*X4 + 7)/256*nuL40
    norm = lnY7(0, acb(1), nu).real + lnY7(4, acb(40), nu).real - (cPhi40 + A1n40 + nA40.real) - (X4 - 1)/4*arb(40).log()
    # --- the ratio rho = Y3_4(1-s)/Y3_4(s) = conj(Y3_4(s2))/Y3_4(s1), Dt = ln rho + i(X4-1)pi/4
    segc = x*acb(ball(-0.25, 0.75)*kap, 1)                      # covers w1 + [0, y nu] (real parts a nu/2, a in [-1/2,3/2])
    iqc = abs(1/sq1p(segc))
    ReD = (-y*segc.asinh().real) + (A1_noln(w2, X4) - A1_noln(w1, X4)).real \
          + (X4 - 1)/8*((a2*a2*kap*kap/4 + 1)/(a1*a1*kap*kap/4 + 1)).log() \
          + (nuA23s(w2, sinv2, a2, X4) - nuA23s(w1, sinv1, a1, X4)).real
    Dl = arb(3)/4*nu*iqc
    ImD = x.asin()/2 + arb(0, 1)*Dl - (A1_noln(w1, X4) + A1_noln(w2, X4)).imag \
          + (X4 - 1)/4*((a1*kap/2).atan() + (a2*kap/2).atan()) - (nuA23s(w1, sinv1, a1, X4) + nuA23s(w2, sinv2, a2, X4)).imag
    rho = acb(ReD, ImD - (X4 - 1)*PI/4).exp()
    arho = abs(rho)
    one_rho = abs(1 + rho)
    # --- r(s_j) = [Y7_4(1)/Y7_0(1)] e^{G4 - G0} Y3_0(s_j)/Y3_4(s_j)
    def lnr(w, sinv, a):
        q = sq1p(w)
        t = (lnY7(4, acb(1), nu) - lnY7(0, acb(1), nu) - lnY7(4, acb(40), nu) + lnY7(0, acb(40), nu)).real
        ln40t = (20*kap).log() if float(kap.lower()) > 0 else (20*arb(kap.upper())).log()
        br = up(ln40t) - (1 + q40).log() + abs(1 + q).log()
        t += (X4 - X0)/4*br
        nA40_4 = nA40
        nA40_0 = _peu(NUM2, acb(u40), acb(X0))/(48*40*v40**3) + (X0*X0 + 5)/32*nuL40 \
                 + _peu(NUM3, acb(u40), acb(X0))/(384*1600*u40*v40**6) + nu*3*X0*(X0*X0 + 7)/256*nuL40
        t += (nA40_4 - nA40_0).real + (nuA23s(w, sinv, a, X0) - nuA23s(w, sinv, a, X4)).real
        return up(t)
    r1 = lnr(w1, sinv1, a1).exp(); r2 = lnr(w2, sinv2, a2).exp()
    al = E10 + E4; be = E14 + E0
    M = one_rho - (al.exp() - 1)*(1 + arho) - be.exp()*(r1 + arho*r2)
    if not M > 0: return None, dict(one_rho=float(one_rho.lower()), arho=float(arho.upper()), r1=float(r1.upper()))
    res = part1 + lnsterm + om + norm + M.log()
    return lo(res), dict(one_rho=float(one_rho.lower()), r1=float(r1.upper()), r2=float(r2.upper()), M=float(M.lower()),
                         part1=float(part1.lower()), norm=float(norm.lower()), lns=float(lnsterm.lower()))

YB = [ball(-1 + 0.25*k, -0.75 + 0.25*k) for k in range(8)]

def xboxes(xa):
    out = []; x = xa
    while x < 0.5 - 1e-12:
        x2 = min(0.5, x*1.08 if x < 0.2 else x + 0.01); out.append((x, x2)); x = x2
    return out

def run_fin(tag, L1=100.0, L2=None):
    base = D + f'rou_outer_{tag}'
    out = pickle.load(open(base + '.pkl', 'rb')) if os.path.exists(base + '.pkl') else []
    log = open(base + '.log', 'a')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    O4 = outer_for(4); O0 = outer_for(0)
    ca = out[-1]['c'][1] if out else 2*math.pi*L1
    cmax = C2 if L2 is None else 2*math.pi*L2
    brk = [2*math.pi*b for b in LAM_BREAK]
    while ca < cmax*(1 - 1e-12):
        q = 1.05 if ca < 6283 else (1.1 if ca < 6.3e5 else (1.5 if ca < 1e8 else 2.0))
        cb = min(ca*q, cmax)
        for b in brk:
            if ca < b < cb: cb = b
        t0 = time.time()
        lam2lo = ca/(2*math.pi)
        E14, E10, B = consts(lam2lo*(1 + 1e-12))
        cl = arb(ca); cu = arb(cb); cbb = ball(ca, cb); nu = 1/cbb
        X4u = up(abs(Xb(4, nu, ca))); X0u = up(abs(Xb(0, nu, ca)))
        rows = []; worst = None; fails = []
        for (xa, xb) in xboxes(5/math.sqrt(cb)):
            o4 = O4.chain_x(cl, cu, xa, xb, X4u, MOUT[4]); o0 = O0.chain_x(cl, cu, xa, xb, X0u, MOUT[0])
            if o4 is None or o0 is None: fails.append((xa, 'chain')); rows.append((xa, xb, None, None, None)); continue
            E4 = o4[1]; E0 = o0[1]
            kap = nu/ball(xa, xb)
            rmin = None; info = None
            for y in YB:
                r, inf = resW(xa, xb, nu, kap, y, E4, E0, E14, E10, ca)
                if r is None: rmin = None; info = inf; break
                if rmin is None or r < rmin: rmin = r; info = inf
            if rmin is None: fails.append((xa, 'M')); rows.append((xa, xb, float(E4.upper()), float(E0.upper()), None)); continue
            rows.append((xa, xb, float(E4.upper()), float(E0.upper()), float(rmin.lower())))
            if worst is None or rmin < worst[0]: worst = (rmin, xa, info)
        out.append(dict(c=(ca, cb), rows=rows, B=float(B.upper()), E14=float(E14.upper()), E10=float(E10.upper())))
        pickle.dump(out, open(base + '.pkl', 'wb'))
        E4m = max(r[2] for r in rows if r[2] is not None) if rows else None
        E0m = max(r[3] for r in rows if r[3] is not None) if rows else None
        P(f"lam2 [{ca/(2*math.pi):.6g},{cb/(2*math.pi):.6g}] nx {len(rows)}: E4out<={E4m:.3g} E0out<={E0m:.3g} "
          f"min ResW={float(worst[0].lower()) if worst else float('nan'):.5f} at x={worst[1] if worst else 0:.4f} "
          f"info={worst[2] if worst else None} fails {fails[:3]} [{time.time()-t0:.1f}s]")
        ca = cb
    P('# done')

def chain_tail(n):
    """Lemma O_T: analytic outer chain bound for all c >= C2, x in [5/sqrt c, 1/2] (sigma >= 10 sqrt c):
       T+ <= 0.292 nu, S <= e^{T+}(0.0401 M/c), L_out <= 0.0403 M/c  -- each step re-checked here in arb at c = C2 (all terms decrease in c)."""
    oc = CC.load_outc(0.5)[n]; M = MOUT[n]; c = arb(C2); nu = 1/c
    K1, K2, K3, k0, k1 = oc['K1'], oc['K2'], oc['K3'], oc['kap0'], oc['kap1']
    X = arb(2*n + 1); sig = 10*c.sqrt(); s2 = sig*sig
    vt = X*c/s2
    # first two steps of ell (Lemma O), x_l = 1.5 and 3.5, |s|^2 >= 100 c:
    def ell(xl):
        sl = s2.sqrt()
        th = 16*M/sl**4; d = th/(1 - th)
        return (-k0*xl/c*(1 - vt) + nu*k1/2 + 1/(2*s2*(1 - 1/sl)) + nu*nu/3*arb('1.3')/(1 - arb('0.25'))**1.5
                + (8*K1/3 + 16*K3)/(sl - 2)**3 + 8*K2/(sl - 2)**2 + d)
    l1 = ell(arb(1.5)); l2 = ell(arb(3.5))
    assert l2 < 0 and vt <= 1
    Tp = l1 if l1 > 0 else arb(0)
    if not (l1 < 0 or l1 > 0): Tp = arb(abs(l1).upper())
    smd = 16*M*(1/(4*s2) + PI/(16*sig**3) + 1/sig**3)*(1 + 1e-15)
    JU = (c + 7)*4*M/c**4*arb('1.0001')
    S = Tp.exp()*(smd + JU)
    Ltail = 16*M*(1/(16*c**4) + 1/(48*c**3))*arb('1.0001')/(1 - arb('0.19'))
    L = S/(1 - 2*S) + Ltail
    # mbar check: 2 ln zb <= 2 ln(1/(1+sqrt(7/4))) and O(nu) terms
    zb = 1/(1 + arb(7/4).sqrt()); mb = (2*zb.log() + 1/(2*c) + 2*nu*(1 + X) + 2*nu*1.572 + 2*nu*nu*13.1).exp()*(1 + M/c**4)
    assert mb < 0.19
    return up(L), up(L*c/M), float(Tp.upper()*c.upper())

def run_tail(tag):
    base = D + f'rou_outer_{tag}'
    log = open(base + '.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    E4, k4, t4 = chain_tail(4); E0, k0_, t0_ = chain_tail(0)
    P(f"Lemma O_T: c >= {C2:g}: L_out(4) <= {float(E4.upper()):.3g} (= {float(k4.upper()):.4f} M/c), L_out(0) <= {float(E0.upper()):.3g}; T+ c <= {t4:.3f}")
    E14, E10, B = consts(1.6e11)
    nu = ball(0, 1/C2)
    edges = [0.0, 1e-6]
    while edges[-1] < 0.5 - 1e-12:
        e = edges[-1]; edges.append(min(0.5, e*1.25 if e < 0.2 else e + 0.01))
    rows = []; worst = None
    for xa, xb in zip(edges[:-1], edges[1:]):
        kh = xb/25 if xa == 0 else min(xb/25, 1/(C2*xa))
        kap = ball(0, kh)
        rmin = None
        for y in YB:
            r, inf = resW(xa, xb, nu, kap, y, E4, E0, E14, E10, C2, tail=True)
            assert r is not None, (xa, inf)
            if rmin is None or r < rmin: rmin = r; info = inf
        rows.append((xa, xb, float(rmin.lower())))
        if worst is None or rmin < worst[0]: worst = (rmin, xa, info)
    pickle.dump(dict(rows=rows, E4=float(E4.upper()), E0=float(E0.upper()), B=float(B.upper())), open(base + '.pkl', 'wb'))
    P(f"tail: {len(rows)} x-boxes, min ResW = {float(worst[0].lower()):.5f} at x = {worst[1]:.3g}, info {worst[2]}")
    P('# done')

if __name__ == '__main__':
    mode = sys.argv[1]; tag = sys.argv[2]
    if mode == 'fin':
        L1 = float(sys.argv[3]) if len(sys.argv) > 3 else 100.0
        L2 = float(sys.argv[4]) if len(sys.argv) > 4 else None
        run_fin(tag, L1, L2)
    elif mode == 'tail':
        run_tail(tag)
