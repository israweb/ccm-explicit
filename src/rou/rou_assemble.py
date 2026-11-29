# rou_assemble.py -- assembly of the explicit Rouche theorem (paper/formal_rouche.md, sections 5-7), zeta case.
#  Inputs: rou_outer_A.pkl (Z_III, lam^2 in [100, 1.59e11]), rou_outer_T.pkl (c >= 1e12), Lemma Z (rou_cartan), tables of
#  formal_cover 8 / formal_J0_KD 2.4 / 3.2 (B, E^(1), C_R(10)), Theorem B (K = 53.71, c >= 240).
#  For every c-box: margins on the horizontal sides (Z_I, Z_II, Z_III), on the vertical sides (x = x0 = 1/2), on the sides
#  Re z = +-10 of Pi_I, the bound eps_Pi = sup |R|/(|W| |g(s*)|) on Pi' n {|Re z| >= 10}, and delta(lam) (Lemma Delta).
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, ctx
from rou_cartan import zlb, lnM
ctx.prec = 100
PI = arb.pi(); D = './'
KB = arb('53.71')                                  # Theorem B, c >= 240 (K(240) = 53.7027 in arb, rev_KB_arb.py)
LZ3 = (arb(3).zeta()/arb(1.5).zeta()).log()       # |zeta(3/2+it)| >= zeta(3)/zeta(3/2)
LZ4 = (arb(4).zeta()/arb(2).zeta()).log()
CA, CH = 1.033, 0.45                               # Lemma Z parameters (a, h)
X0 = 0.5

def phi(x): x = arb(x); return 2*(x*x.asin() + (1 - x*x).sqrt()) - PI*x
def lng_lo(t, sig):
    """ln|g(sig+it)| >= 2 ln t - ln2 - (sig/2) ln pi + ((sig-1)/2) ln(t/2) - pi t/4 + (1/2) ln 2pi - 1/(3t) - 1/t^2   (t >= 8)"""
    t = arb(t)
    return 2*t.log() - arb(2).log() - arb(sig)/2*PI.log() + (arb(sig) - 1)/2*(t/2).log() - PI*t/4 + (2*PI).log()/2 - 1/(3*t) - 1/(t*t)
def lnR_up(c):
    c = arb(c); return KB.log() + arb(11)/4*c.log() - c + arb('1e-250')      # ln(1+p_rel) <= 1e-250 for c >= 628
def CR10(lam2):
    return arb(4157) if lam2 < 210 else (arb(4116) if lam2 < 500 else (arb(4094) if lam2 < 1000 else arb(7213)))

# exact |g(s)| on |t| <= 8 and |xi| on Re z = 10 (rigorous: balls over sub-intervals)
def g_acb(s): return s*(s - 1)/2*PI**(-s/2)*(s/2).gamma()
def min_abs(f, a, b, n=400):
    m = None
    for k in range(n):
        x = arb(a + (b - a)*(k + 0.5)/n, (b - a)/(2*n)*1.000001)
        v = abs(f(x)).lower()
        m = v if m is None or v < m else m
    return arb(m)
G_I = min_abs(lambda t: g_acb(acb(1.5, t)), 0.0, 8.0)                 # min |g(3/2+it)|, |t| <= 8
XI10 = min_abs(lambda sg: g_acb(acb(sg, 10))*acb(sg, 10).zeta(), 0.5, 1.5)   # min |xi(sigma+10i)|, sigma in [1/2,3/2]

def base_common(c_lo, c_hi, t_lo, B, resw):
    """ln(2/sqrt3) - ln8 - B + ResW - lnR(c_hi) (+ the t-independent part of ln g is added by the caller)"""
    return (2/arb(3).sqrt()).log() - arb(8).log() - B + resw - lnR_up(c_hi) - arb(c_hi) + arb(c_hi)

def lnzeta_v(T):
    v, H, smin = zlb(T, CA, CH); return v

def box_margins(ca, cb, rows, B, E14, lam2lo, tail=False):
    """returns dict of rigorous lower bounds (floats) for the c-box"""
    out = {}
    lam2_lo = ca/(2*math.pi)
    # ---- Z_III horizontal (Im z = +-1, s' = 3/2 + it):  m = (c/2)phi(x) + base
    mh = None; mv0 = None; epsq = None
    for r in rows:
        xa, xb, resw = r[0], r[1], r[-1]
        t_lo = 2*ca*xa if xa > 0 else 10*math.sqrt(ca)      # tail box [0,1e-6]: Z_III points have t >= 10 sqrt c
        common = (2/arb(3).sqrt()).log() - arb(8).log() - B + arb(resw)
        # -ln R uses c: -ln R >= -ln KB - (11/4) ln c + c ; combine c - pi t/4 + (c/2)S(x) = (c/2) phi(x): use c_lo for (c/2)phi,
        # the rest: ln g without -pi t/4 at t_lo; -(11/4) ln c at c_hi
        lg = lng_lo(t_lo, 1.5) + PI*arb(t_lo)/4
        lgv = lng_lo(t_lo, 0.5) + PI*arb(t_lo)/4
        rest = -KB.log() - arb(11)/4*arb(cb).log() - arb('1e-250')
        main = arb(ca)/2*phi(xb)
        m_h = main + common + LZ3 + lg + rest
        m_eps = main + common + lgv + rest               # -ln(|R|/(|W||g(s*)|)) on the box, sigma* in [1/2,3/2] (worst 1/2)
        mh = m_h if mh is None or m_h < mh else mh
        epsq = m_eps if epsq is None or m_eps < epsq else epsq
        if xb >= X0 - 1e-12:
            mv0 = m_eps
    out['Z3_h'] = float(mh.lower()); out['eps_Z3'] = float(epsq.lower())
    # ---- vertical sides: x in [x0 - h/(2c), x0] lies in the last x-box; T' in [T, T+h], T = 2 c x0 - h  (T' <= c)
    T = ca*2*X0 - CH
    lz = lnzeta_v(T if not tail else ca*2*X0 - CH)
    # Lemma Z bound decreases in T: use T = cb (upper) for the box
    lz = lnzeta_v(cb*2*X0)
    out['V'] = float((mv0 + lz).lower()); out['lnzeta_v'] = float(lz.lower())
    # ---- Z_II horizontal (8 <= |t| <= 10 sqrt c):  ln|W| >= ln(2/sqrt3) - B - 0.01 ;  margin >= c - pi t/4 + ...
    tII = 10*math.sqrt(cb)
    mII = (2/arb(3).sqrt()).log() - B - arb('0.01') + LZ3 + lng_lo(arb(8), 1.5) + PI*arb(8)/4 - PI*arb(tII)/4 \
          + 2*arb(tII).log() - 2*arb(8).log() + arb(ca) - KB.log() - arb(11)/4*arb(cb).log() - arb('1e-250')
    # (2 ln t grows: we used ln g at t = 8 for the t-terms except -pi t/4 and the 2 ln t term; (1/4)ln(t/2) >= (1/4) ln 4 > 0 dropped)
    out['Z2_h'] = float(mII.lower())
    epsII = (2/arb(3).sqrt()).log() - B - arb('0.01') + lng_lo(arb(10), 0.5) + PI*arb(10)/4 - PI*arb(tII)/4 + arb(ca) \
            - KB.log() - arb(11)/4*arb(cb).log()
    out['eps_Z2'] = float(epsII.lower())
    # ---- Z_I horizontal (|t| <= 8, Im z = +-1) with G3 (C_R(10)):  |W| >= |calW|min - C_R eps^2 - (2/3)|h(0)|
    eps = arb(1)/arb(lam2_lo); z2 = arb(65)
    calW = 2/arb(3).sqrt()*(1 - eps/PI*(z2/16 + arb(45)/64) - eps*eps/PI**2*(arb(27)/2048 + 3*z2/1024)) \
           / ((1 + 3*eps*eps/(512*PI**2))*(1 + 213*eps*eps/(512*PI**2))).sqrt()
    mI = calW - CR10(lam2_lo)*eps*eps - arb('5e-15')
    assert mI > 0
    out['W_I'] = float(mI.lower())
    out['Z1_h'] = float((mI.log() + LZ3 + G_I.log() - lnR_up(cb) - arb(cb) + arb(ca)).lower())
    # ---- Pi_I vertical sides Re z = +-10 (Z_II, R0 = 8): |W| >= (2/sqrt3) e^{-B-0.01}, |Xi| >= min|xi(sigma+10i)|
    out['PiI_v'] = float(((2/arb(3).sqrt()).log() - B - arb('0.01') + XI10.log() - lnR_up(cb) - arb(cb) + arb(ca)).lower())
    out['eps'] = min(out['eps_Z3'], out['eps_Z2'])        # -ln eps_Pi  (lower bound)
    return out

def lnMf_disc(t, rho2, b_re=2.0):
    """upper bound of ln max |(s-1) zeta(s)| on |s - (b_re + i t)| <= rho2 (any t >= 0):
       sigma >= 3/2: |s-1| zeta(3/2);  -1/2 <= sigma <= 3/2 (Rademacher, eta = 1/2): 3|1+s| max(1,|1+s|/2pi) zeta(3/2);
       sigma < -1/2 (functional equation + Stirling): 2 e^{1/9} |1-s| (|1-s|/2pi)^{1/2-sigma} zeta(3/2)."""
    z32 = arb(1.5).zeta().log()
    bm1 = (arb(b_re - 1)**2 + arb(t)**2).sqrt() + rho2; bp1 = (arb(b_re + 1)**2 + arb(t)**2).sqrt() + rho2
    smin = arb(b_re) - rho2
    c1 = bm1.log()
    c2 = arb(3).log() + bp1.log() + max(arb(0), (bp1/(2*PI)).log())
    c3 = arb(2).log() + arb(1)/9 + bm1.log() + max(arb(0), (0.5 - smin)*(bm1/(2*PI)).log()) if smin < -0.5 else arb(-1e9)
    return z32 + arb(max(float(c1.upper()), float(c2.upper()), float(c3.upper())))

def delta_bound(lneps_neg, cmax):
    """Lemma Delta for f(s) = (s-1) zeta(s), b = 2 + i t_e, s* = sigma* + i t_e (sigma* in [1/2,3/2]), r = |b - s*| <= 3/2.
       |f(s*)| <= |s*-1| eps,  |f(b)| >= 0.658 |b-1|,  n <= ln(M/m)/ln(rho2/(r+r1)),
       delta <= r1 [ |f(s*)| M^{k-1} / m^k ]^{1/n},  k = (r1+r)/(r1-r);  worst over t_e in [10, cmax] (dyadic subintervals)."""
    best = None; r = 1.5
    for r1 in (2.0, 2.5, 3.0, 4.0, 5.0, 6.0):
        k = (r1 + r)/(r1 - r)
        for fac in (1.5, 2.0, 2.718281828, 3.5, 5.0, 8.0):
            rho2 = fac*(r + r1)
            worst = None; t1 = 10.0
            while t1 < cmax:
                t2 = min(cmax, t1*2)
                lnMf = lnMf_disc(t2, rho2)
                lnm = LZ4 + arb(1 + t1*t1).sqrt().log()
                n = (lnMf - lnm)/(arb(rho2)/(r + r1)).log()
                lnf = (arb(0.25) + arb(t2)**2).sqrt().log() - arb(lneps_neg)
                num = lnf + (k - 1)*lnMf - k*lnm
                val = float('inf') if not num < 0 else math.log(r1) + float((num/n).upper())
                worst = val if worst is None or val > worst else worst
                t1 = t2
            if best is None or worst < best[0]: best = (worst, r1, rho2)
    return best

def lnMdisc(a, t, rho):
    """upper bound of ln max |zeta| on the disc |s - (a + i t)| <= rho (t - rho > 2)"""
    smin = arb(a) - rho; tmax = arb(t) + rho; tmin = arb(t) - rho
    z32 = arb(1.5).zeta()
    cands = [z32.log()]
    s1 = (arb(6.25) + tmax**2).sqrt()
    cands.append((3*s1/tmin).log() + (s1/(2*PI)).log() + z32.log())
    if smin < -0.5:
        m1 = ((1 - smin)**2 + tmax**2).sqrt()
        cands.append(arb(2).log() + (0.5 - smin)*(m1/(2*PI)).log() + 1/(6*tmin) + z32.log())
    return arb(max(float(c_.upper()) for c_ in cands)), float(smin)

def consts(lam2_lo):
    if lam2_lo >= 1.5915e11: return arb('6.9e-6'), arb('2.5e-8'), arb('4.9e-3')
    if lam2_lo >= 1040: return arb('1.2e-3'), arb('1.57e-3'), arb('0.0180')
    return arb('0.0270'), arb('1.57e-3'), arb('0.518')

if __name__ == '__main__':
    A = pickle.load(open(D + 'rou_outer_A.pkl', 'rb')); Tl = pickle.load(open(D + 'rou_outer_T.pkl', 'rb'))
    log = open(D + 'rou_assemble.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    P(f"G_I = min_|t|<=8 |g(3/2+it)| >= {float(G_I.lower()):.6g};  XI10 = min |xi(sigma+10i)| >= {float(XI10.lower()):.6g}")
    allm = []
    for b in A:
        ca, cb = b['c']; E14, E10, B = consts(ca/(2*math.pi)*(1 + 1e-12))
        rows = [(r[0], r[1], r[4]) for r in b['rows']]
        m = box_margins(ca, cb, rows, B, E14, ca/(2*math.pi))
        allm.append((ca, cb, m))
    # tail: check at c = C2 (all margins increase with c for fixed x; the x-box [0,1e-6] is handled analytically in the paper)
    ca = 1e12; cb = 1e12
    E14, E10, B = consts(1.6e11)
    rows = [(r[0], r[1], r[2]) for r in Tl['rows']]
    mt = box_margins(ca, cb*1.0000001, rows, B, E14, ca/(2*math.pi), tail=True)
    allm.append((ca, float('inf'), mt))
    keys = ['Z1_h', 'Z2_h', 'Z3_h', 'V', 'PiI_v', 'eps']
    P("lam2_lo      lam2_hi    " + "  ".join(f"{k:>10s}" for k in keys) + "   lnzeta_v   delta")
    for (ca, cb, m) in allm:
        dl = delta_bound(m['eps'], cb if cb != float('inf') else ca*10)
        P(f"{ca/(2*math.pi):10.5g} {cb/(2*math.pi):10.5g} " + "  ".join(f"{m[k]:10.4g}" for k in keys)
          + f"   {m['lnzeta_v']:9.3f}   ln delta <= {dl[0]:.3f} (r1={dl[1]}, rho2={dl[2]:.2f})")
    P(f"MIN margins over all boxes: " + ", ".join(f"{k}={min(m[k] for _,_,m in allm):.4g}" for k in keys[:-1]))
    pickle.dump(allm, open(D + 'rou_assemble.pkl', 'wb'))
