# j0_kd.py -- assembly of the fully explicit Theorem D-II in target form
#     | ln W(z) - ln(2/sqrt3) - pi lambda^2 S(x) - S_1(x) | <= B(lambda),   z in Z_II(R0)
# from: (A) normalization at z = R0 (real) by Theorem G3 with the certified constants of j0_g3.py  ("K_D-term");
#       (B) eps_Lambda(c) = sup |G - pred_0 - ln 8|  (j0_lam.json, DFT majorant of f; monotone decreasing in c);
#       (C) spread delta_J = sup |D_n(s) - Gamma_n| over Z_II, |s| >= 40, needed where form (b) of D-II was used,
#           from the EXACT Taylor coefficients of Lemma J0 (j0_symb.pkl, a<=12, b<=8) + DFT moduli (r12_junction_n.pkl) + aliasing T;
#       (D) the Corollary for W with kappa = (1+g)/(1-g), g = 3 e^{sup|F4|}/(4 R0^2 - 2)   (kappa_W = 1 exactly: L_a(1-s) = L_a(s)).
import sys, json, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, ctx
ctx.prec = 160
pi = arb.pi()
# ---------------- (C) spread via J0 ----------------
J0 = pickle.load(open('./j0_symb.pkl', 'rb'))
def supp(a, b): return b >= 4 or (a >= 8 and b >= 1) or (a >= 9 and b == 0)
def phi_coeffs(n):
    D = pickle.load(open(f'./r12_junction_{n}.pkl', 'rb'))
    rp, re, T = D['rp'], D['re'], D['T']; cf = D['coef']
    A = {}
    for a in range(len(cf)):
        for b in range(len(cf[0])):
            if not supp(a, b): continue                       # exact zero by Lemma J0 (all a<=7,b<=3 and (10,0),(12,0) proved; others: a>12 or b>8 -> keep)
            if a <= 12 and b <= 8:
                num, den = J0[n].get((a, b), (0, 1)); A[(a, b)] = abs(num/den)*(1 + 1e-15)     # exact
            else:
                A[(a, b)] = (cf[a][b] + T)/(rp**a*re**b)
    BJ = {4: 9984.0, 0: 1405.0}[n]   # crude bound on the torus (0.95, 1/5), r12_const_J.log
    return A, rp, re, (BJ, len(cf), len(cf[0]))
def tail(TT, x, y):               # Cauchy: sum over a >= N1 or b >= N2 of B (|p|/0.95)^a (5|eta|)^b
    BJ, N1, N2 = TT; X = x/0.95; Y = 5*y
    return BJ*(X**N1 + Y**N2)/((1 - X)*(1 - Y))
def phi(Aco, rp, re, TT, r, c):     # sup_{|s|=r} |F_n|, valid for 20 <= r <= 0.6 c
    x = r/c; y = 1.0/r
    v = sum(v*x**a*y**b for (a, b), v in Aco.items())
    return (v + tail(TT, x, y))*(1 + 1e-9)
def spread(n, c, ncell=400):
    rmax = math.hypot(1.5, 10*math.sqrt(c)) + 0.01
    if rmax > 0.6*c: return float('inf')
    Aco, rp, re, T = phi_coeffs(n)
    rs = [40*(rmax/40)**(i/ncell) for i in range(ncell + 1)] if rmax > 40 else [40, 40]
    integ = 0.0; best = 0.0
    for r1, r2 in zip(rs[:-1], rs[1:]):
        # on [r1, r2]: each monomial (r/c)^a r^-b is bounded by its value at r2 (if a>=b) or r1 (if a<b) -> bound by max of both
        f = max(phi(Aco, rp, re, T, r1, c), phi(Aco, rp, re, T, r2, c))
        f = (sum(v*max((r2/c)**a*r2**-b, (r1/c)**a*r1**-b) for (a, b), v in Aco.items()) + tail(T, r2/c, 1/r1))*(1 + 1e-9)
        integ += f*(r2 - r1)
        best = max(best, integ + f*r2*(math.pi/2 + math.asin(1/(2*r2))))
    dX = 9.08e6*c**-8*2*(math.log(c) + 7)          # Theorem E, c >= 150
    return best + dX
# ---------------- (A) K_D at z = R0 ----------------
def pred0(R0, c):
    x = arb(R0)/(2*c)
    S = 2*(x*x.asin() + (1 - x*x).sqrt() - 1)
    S1 = -arb(9)/4*((1 + (1 - x*x).sqrt())/2).log() - (1 - x*x).log()/4
    return c/2*S + S1
def Wm(R0, eps):
    z2 = arb(R0)**2
    num = 1 + eps/pi*(z2/16 - arb(45)/64) + eps**2/pi**2*(arb(27)/2048 - 3*z2/1024)
    den = ((1 + 3*eps**2/(512*pi**2))*(1 + 213*eps**2/(512*pi**2))).sqrt()
    return 2/arb(3).sqrt()*num/den
def KD_cell(R0, a, b, Rpt, h0):
    # c in [a, b];  eps = 2 pi / c
    c = arb((a + b)/2, (b - a)/2); eps = 2*pi/c
    W = Wm(R0, eps)
    L = abs(W.log() - pred0(R0, c) - (2/arb(3).sqrt()).log())        # |ln Wm(R0) - pred(R0)|
    dlt = (arb(Rpt) + arb(h0)/(2*(arb(R0)**2 + arb(1)/4)))/W
    if not (dlt < 1): return None, None
    KD = L + (-(1 - dlt).log())
    return float(KD.upper()), float(dlt.upper())
if __name__ == '__main__':
    G3 = json.load(open('./j0_g3_1.01.json'))
    # K_D on cells lam^2 in [13, 1000]
    print("(A) K_D-term N(lambda) = |ln W(R0) - pred(R0)| bound (Theorem G3, certified gap):")
    KDc = {6: [], 8: []}
    for rw in G3:
        for R0 in (6, 8):
            kd, d = KD_cell(R0, rw['a'], rw['b'], rw[f'Rpt{R0}'], rw['h0'])
            KDc[R0].append((rw['a']/(2*math.pi), rw['b']/(2*math.pi), kd, d))
    for R0 in (6, 8):
        bad = [hi for lo, hi, kd, d in KDc[R0] if kd is None]
        thr = max(bad) if bad else 13
        print(f"  R0={R0}: normalization works for lambda^2 >= {thr:.2f}")
        for lo, hi in ((thr, 50), (50, 60), (60, 100), (100, 210), (210, 500), (500, 1000.01)):
            S = [kd for l, h, kd, d in KDc[R0] if l >= lo - 1e-9 and l < hi and kd is not None]
            if S: print(f"     lam^2 in [{lo:.2f},{hi}): K_D-term <= {max(S):.4e}")
    # lam^2 >= 1000: Lemma 4.4 constants, eps <= 1e-3 : |R(R0)| <= 140.993 eps^2 / |g| + 0.201 eps^4 |Wm|, |ln Wm - pred| <= ...
    # lam^2 >= 1000 (eps <= 1e-3, nu <= 1/6283.18): Lemma 4.4 constants (K_tot <= 140.9931 eps^2, kappa <= 0.2010 eps^4) and Lemma G3.8:
    #   |ln Wm(R0) - pred(R0)| <= (45/32) nu + sup|G2| nu^2  (sup|G2| <= 98.4797 for R0 <= 10, |nu| <= 1/(26 pi)); all terms increase with eps.
    gam = {6: 4.289245, 8: 12.51434}
    for R0 in (6, 8):
        eps = 1e-3; nu = eps/(2*math.pi)
        mW = float(Wm(R0, arb(eps)).lower())*(1 - 1e-12)
        dlt = (140.9931*eps**2*gam[R0] + 0.2010*eps**4*1.2)/mW
        kd = (45/32*nu + 98.4797*nu**2 + -math.log(1 - dlt))*(1 + 1e-9)
        print(f"  R0={R0}, lam^2 >= 1000: K_D-term <= {kd:.4e};  asymptotically <= 0.2238 eps + {140.9931*gam[R0]/mW:.1f} eps^2")
        KDc[R0].append((1000, float('inf'), kd, dlt))
    # (C) spread
    print("(C) spread delta_J(n) = sup |D_n(s) - Gamma_n| over Z_II (needs 10 sqrt c + 0.2 <= 0.6 c, i.e. lambda^2 >= 44.4):")
    SP = {}
    for c in (278.9, 300, 400, 628.3, 1000, 6283.2, 1e5, 1e8, 1e12):
        SP[c] = (spread(4, c), spread(0, c))
        print(f"  c={c:<9.4g} lam2={c/(2*math.pi):<9.4g}: delta_J(4) <= {SP[c][0]:.4e}, delta_J(0) <= {SP[c][1]:.4e}")
    # (D) assembly by bands (E-values from formal_cover.md section 8, R0 = 8; for lam^2 >= 100 also R0 = 6)
    bands = [  # lam2_lo, lam2_hi, E4, E4_1, E0, E0_1, R0
        (44.40, 57.47, 0.251, 0.0037, 0.0040, 0.00113, 8),
        (57.47, 100, 0.105, 0.0019, 0.0040, 0.00113, 8),
        (100, 1040, 0.140, 0.0270, 1.78e-3, 1.57e-3, 8),
        (1040, 1.6e11, 3.3e-3, 1.2e-3, 1.78e-3, 1.57e-3, 8),
        (1040, 1.6e11, 7.2e-3, 1.2e-3, 1.78e-3, 1.57e-3, 6),
        (1.5915e11, float('inf'), 2.35e-3, 6.9e-6, 2.0e-8, 2.5e-8, 8),
        (1.5915e11, float('inf'), 1.94e-2, 6.9e-6, 2.0e-8, 2.5e-8, 6)]
    try: LAM = json.load(open('./j0_lam.json'))
    except Exception: print("no j0_lam.json yet"); sys.exit()
    def lamrow(lam2, R0):
        c = 2*math.pi*lam2; cand = [r for r in LAM if r['R0'] == R0 and r['c'] <= c + 1e-9]
        return max(cand, key=lambda r: r['c']) if cand else None
    def spr(lam2):
        c = 2*math.pi*lam2; cand = [k for k in SP if k <= c + 1e-9]
        return SP[max(cand)] if cand else (float('inf'), float('inf'))
    def kdv(lam2, R0):
        S = [kd for l, h, kd, d in KDc[R0] if h > lam2 and kd is not None and (l >= lam2 - 1e-9 or l <= lam2 < h)]
        S = [kd for l, h, kd, d in KDc[R0] if kd is not None and h > lam2]
        return max(S) if S else float('inf')
    print("(D) explicit D-II in target form: B = K_D + 2 eps_Lambda + 2 eta_W,  eta_W = -ln(1 - kappa (e^{E'} - 1)),  E' = E + delta_J(0) + delta_J(4)")
    out = []
    for lo, hi, E4, E41, E0, E01, R0 in bands:
        lr = lamrow(lo, R0)
        if lr is None: print(f"  [{lo},{hi}) R0={R0}: no Lambda data"); continue
        epsL = lr['epsL']; F4 = lr['F4']
        g = 3*math.exp(F4)/(4*R0**2 - 2); kap = (1 + g)/(1 - g)
        d4, d0 = spr(lo)
        Ep = E4 + E41 + E0 + E01 + d4 + d0
        t = kap*(math.exp(Ep) - 1)
        etaW = -math.log(1 - t) if t < 1 else float('inf')
        # K_D: worst over the band (G3 cells up to 1000, then the lam^2 >= 1000 bound)
        KD = max(kd for l, h, kd, d in KDc[R0] if kd is not None and h > lo and l < hi) if any(kd is not None and h > lo and l < hi for l, h, kd, d in KDc[R0]) else float('inf')
        if lo >= 1000:     # Lemma 4.4 regime: formula with eps = 1/lo (all terms increase with eps)
            eps = 1/lo; nu = eps/(2*math.pi); mW = float(Wm(R0, arb(eps)).lower())*(1 - 1e-12)
            dlt = (140.9931*eps**2*gam[R0] + 0.2010*eps**4*1.2)/mW
            KD = (45/32*nu + 98.4797*nu**2 - math.log(1 - dlt))*(1 + 1e-9)
        B = KD + 2*epsL + 2*etaW
        out.append(dict(lo=lo, hi=hi, R0=R0, KD=KD, epsL=epsL, kappa=kap, F4=F4, dJ4=d4, dJ0=d0, E=Ep, etaW=etaW, B=B))
        print(f"  lam^2 in [{lo:.4g},{hi:.4g}) R0={R0}: K_D<={KD:.3e}  eps_Lambda<={epsL:.3e}  sup|F4|<={F4:.3e} kappa<={kap:.5f}  "
              f"delta_J(4,0)<={d4:.2e},{d0:.2e}  E'={Ep:.4e}  eta_W<={etaW:.4e}  =>  B<={B:.4e}")
    json.dump(out, open('./j0_kd.json', 'w'))
