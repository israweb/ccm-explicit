# pd_general.py -- the partner Rouche theorem and matching for EVERY prime d = 3 mod 4 (Proposition prop:Pd, App. C).
#  Run in the flat build/ directory (tools/mkwork.sh).  Reads only stored pickles (rou_partner_A.pkl, rou_partner_T.pkl,
#  pt1_mid.pkl) and imports, without modifying them, rou_passemble.py, rou_partner.py, rou_cartan.py.
#  Parts (all inequalities in ball arithmetic, python-flint / Arb):
#   A  Cartan slope B = H (1/2 - sigma_min) of Lemma Z and the shift ell_d >= ell_7 - B ln(d/7) (d >= 7) on test values.
#   B  the box-wise partner margins of thm:Rd (the function margins() of rou_passemble.py, i.e. the certified assembly),
#      recomputed in full precision for d = 3 and d = 7 on all boxes of [1040, 1e12/2pi] and at c = 1e12 (tail family):
#      e_V(d) = min(V - 2 lam_lo^2), e_eps(d) = min(-ln eps - 2 lam_lo^2), min of the horizontal margins; box ratio <= 2.
#      Check of the d-shift identities against d = 1000003 and d = 10^20 on every box (10^40 is used in part A only).
#   C  facts used for c >= 1e12 (monotonicity in c): phi(1/2) = sqrt3 - pi/3, deg L_a <= a+1; tail margins for d = 7 at c = 1e14, 1e20.
#   D  zero-free discs |s-1| <= 0.3/d, |s| <= 0.3/d of L(s,chi_d): closed-form majorant and direct ball checks d = 3,7,11.
#   E  the constants of the threshold lambda_1(d)^2 = 10 (ln d + 20)^2 and evaluation of delta_chi, theta, n_* at it.
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, ctx, dirichlet_char
import rou_passemble as RA
from rou_cartan import zlb
ctx.prec = 120
PI = arb.pi(); E = arb(1).exp()
def P(s): print(s, flush=True)
def lo(x): return float(x.lower())
def up(x): return float(x.upper())

P("pd_general.py: partner Rouche theorem and matching for every prime d = 3 mod 4")
# ---------------------------------------------------------------- A
_, H, smin = zlb(600, 1.033, 0.45)
R = ((arb(1.033) - 0.5)**2 + arb(0.45)**2/4).sqrt()
eta = arb(0.45)/(8*R)*(1 - arb(1e-9)); Hb = 2 + (3*E/(2*eta)).log(); sminb = arb(1.033) - 2*E*R
Bb = Hb*(arb(0.5) - sminb)
BU = arb('14.98459')
P(f"A: H = {Hb.str(10)}, sigma_min = {sminb.str(10)}, B = H(1/2 - sigma_min) in {Bb.str(10)};  B <= {BU}: {Bb < BU}")
okA = True
for T in (600.0, 6534.0, 1e6, 1e12, 1e30):
    l7 = zlb(T, 1.033, 0.45, q=7)[0]
    for d in (11, 1000003, 10**40):
        ld = zlb(T, 1.033, 0.45, q=d)[0]
        okA &= bool(ld >= l7 - BU*(arb(d)/7).log())
P(f"A: ell_d(T) >= ell_7(T) - {BU} ln(d/7) for T in (600,...,1e30), d in (11, 1000003, 1e40): {okA}")
assert okA and Bb < BU

# ---------------------------------------------------------------- B
A = pickle.load(open('rou_partner_A.pkl', 'rb')); Tl = pickle.load(open('rou_partner_T.pkl', 'rb'))
boxes = [b for b in A if not (b['c'][1] - b['c'][0] < 1e-9*b['c'][0])]
assert abs(boxes[0]['c'][0] - 2*math.pi*1040) < 1e-6*boxes[0]['c'][0] and abs(boxes[-1]['c'][1] - 1e12) < 1
assert all(abs(b1['c'][1] - b2['c'][0]) < 1e-9*b2['c'][0] for b1, b2 in zip(boxes, boxes[1:]))
ratio = max(b['c'][1]/b['c'][0] for b in boxes)
P(f"B: {len(boxes)} contiguous boxes covering lam^2 in [1040, 1e12/2pi], max ratio lam_hi^2/lam_lo^2 = {ratio:.12f} (<= 2: {ratio <= 2})")
assert ratio <= 2
def allm(d):
    out = []
    for b in boxes:
        ca, cb = b['c']
        lnK1, _, _ = RA.RP.ln_Kcal1_lo(ca/(2*math.pi)*(1 + 1e-12))
        out.append((ca, RA.margins(ca, cb, b['rows'], b['xb'], d, lnK1)))
    lnK1, _, _ = RA.RP.ln_Kcal1_lo(1.5915e11)
    rows = [(xa, xb, Tl['E1'], rw) for (xa, xb, rw) in Tl['rows']]
    out.append((1e12, RA.margins(1e12, 1e12*(1 + 1e-9), rows, None, d, lnK1, tail=True)))
    return out
HK = ('Z1_h(H)', 'Z2_h', 'Z3_h')
M = {}
for d in (3, 7):
    M[d] = allm(d)
    eV = min(m['V'] - 2*ca/(2*math.pi) for ca, m in M[d]); ee = min(m['eps'] - 2*ca/(2*math.pi) for ca, m in M[d])
    hm = min(min(m[k] for k in HK) for ca, m in M[d])
    P(f"B: d = {d}: min_boxes (V - 2 lam_lo^2) = {eV:.4f},  min (-ln eps - 2 lam_lo^2) = {ee:.4f},  min horizontal margin = {hm:.2f}")
    assert eV > -20 and ee > 140 and hm > 2000
for D in (1000003, 10**20):
    MD = allm(D); bad = 0; z1 = 0.0; lr = math.log(D/7); Bu = 14.98459
    for (ca, m7), (_, mD) in zip(M[7], MD):
        tol = 1e-6 + 1e-12*abs(m7['V'])      # the margins are returned as floats (relative rounding 1e-16)
        bad += mD['V'] < m7['V'] - (0.5 + Bu)*lr - tol
        bad += mD['eps'] < m7['eps'] - 0.5*lr - tol
        bad += any(abs(mD[k] - m7[k]) > tol for k in ('Z2_h', 'Z3_h'))
        z1 = min(z1, mD['Z1_h(H)'] - m7['Z1_h(H)'])
    P(f"B: shift identities for d = {D}: V_d >= V_7 - (1/2+B) ln(d/7), eps_d >= eps_7 - (1/2) ln(d/7), Z2_h, Z3_h equal: "
      f"{'ok' if bad == 0 else 'FAIL'} on {len(MD)} boxes;  Z1_h(H): d-run lower by at most {-z1:.3f} (ball overestimate of "
      f"|(d/pi)^(it/2)| on t-cells; analytically d-independent, the d = 7 value is used)")
    assert bad == 0

# ---------------------------------------------------------------- C
ph = RA.phi(arb(0.5)); P(f"C: phi(1/2) = {ph.str(12)} = sqrt3 - pi/3: {abs(ph - (arb(3).sqrt() - PI/3)) < 1e-30}")
degok = all(len(RA.RP.FM1['N'][a]) <= a + 2 for a in range(1, len(RA.RP.FM1['N'])))
P(f"C: deg L_a <= a+1 for the inner approximant Y_7^(1) (a = 1..{len(RA.RP.FM1['N'])-1}): {degok}")
assert degok
lnK1, _, _ = RA.RP.ln_Kcal1_lo(1.5915e11)
rows = [(xa, xb, Tl['E1'], rw) for (xa, xb, rw) in Tl['rows']]
prev = None
for c in (1e12, 1e14, 1e20):
    m = RA.margins(c, c*(1 + 1e-9), rows, None, 7, lnK1, tail=True)
    s = min(m[k] for k in HK + ('V', 'eps')) - 2*c/(2*math.pi)
    P(f"C: tail family, d = 7, c = {c:.0e}: min(all margins) - 2 lam^2 = {s:.6g}  (V = {m['V']:.6g})")
    if prev is not None: assert s >= prev
    prev = s

# ---------------------------------------------------------------- D
z32 = arb(1.5).zeta()
def Mcauchy(d, r):          # majorant of |L(w)| on |w-1| <= r + 1/2 (Rademacher, eta' = 1/2, and |L| <= zeta(3/2) for sigma >= 3/2)
    base = arb(d)*(arb(2.5) + r)/(2*PI); base = base if base > 1 else arb(1)
    return z32*base**((1 + arb(r))/2)
okD = True
for d in (3, 7, 11, 19, 23, 1000003):
    r = arb('0.3')/d; L1lo = PI/(3*arb(3).sqrt()) if d == 3 else PI/arb(d).sqrt()
    okD &= bool(2*r*Mcauchy(d, r) < L1lo)
# closed-form majorant for d >= 7:  2 r M sqrt(d)/pi <= 0.6 zeta(3/2)/pi * ((2.5+0.3/7)/2pi)^(1/2) * e^(0.15/e)
F7 = arb('0.6')*z32/PI*((arb(2.5) + arb(0.3)/7)/(2*PI)).sqrt()*(arb('0.15')/E).exp()
P(f"D: 2 r_d M_d < L(1,chi_d) lower bound for d in (3,7,11,19,23,1000003): {okD};  closed-form ratio for all d >= 7 <= {F7.str(6)} < 1")
assert okD and F7 < 1
for d in (3, 7, 11):          # independent check: |L| at exact grid points minus (Cauchy) Lipschitz bound 2 M_d * half-diagonal
    chi = next(dirichlet_char(d, i) for i in range(1, d) if dirichlet_char(d, i).is_real() and dirichlet_char(d, i).is_primitive())
    r = arb('0.3')/d; K = 48; hd = r*arb(2).sqrt()/K; Lip = 2*Mcauchy(d, r); okz = True; mn = None
    for i in range(K):
        for j in range(K):
            x0 = 1 - r + (2*i + 1)*r/K; y0 = -r + (2*j + 1)*r/K
            if not ((x0 - 1)**2 + y0**2).sqrt() - hd <= r: continue        # cell does not meet the disc
            v = abs(acb(x0, y0).dirichlet_l(chi)) - Lip*hd
            okz &= bool(v > 0); mn = v if mn is None or v < mn else mn
    P(f"D: d = {d}: L(1,chi_d) = {acb(1).dirichlet_l(chi).real.str(10)}; on |s-1| <= 0.3/d: |L| >= {lo(mn):.4f} > 0 (grid {K}x{K} + Lipschitz): {okz}")
    assert okz

# ---------------------------------------------------------------- E
betaM = arb('3.5')*E - arb(1.5); kap0 = (2*z32).log() + arb(1)/9; mu = (15/PI**2).log()
P(f"E: beta_M = 3.5e - 3/2 = {betaM.str(8)}, kappa_0 = ln(2 zeta(3/2)) + 1/9 = {kap0.str(8)}, mu = ln(15/pi^2) = {mu.str(8)}")
eps_e = {d: min(m['eps'] - 2*ca/(2*math.pi) for ca, m in M[d]) for d in (3, 7)}
def Qchi(T, q): Y = (arb(q)*(T + 2)).log(); return arb('0.317')*Y + 2*(1 + Y).log() + arb('6.9')
def data(d, lam2):
    lam2 = arb(lam2); c = 2*PI*lam2; ld = arb(d).log()
    Lam = kap0 + betaM*(arb(d)*(c + 14)/(2*PI)).log()
    e = arb(eps_e[3]) if d == 3 else arb(eps_e[7]) - (arb(d)/7).log()/2
    N = lam2 + e - 6*Lam - 7*mu
    lndel = arb(2).log() - N/(Lam + mu)
    L = (arb(d)*(c + 1)/(2*PI)).log(); th = 4*lndel.exp()*L/PI      # theta_chi = 4 delta_chi L_d / pi
    nst = (2*Qchi(c + 1, d) + 10*L/PI)/(1 - th)
    return N, lndel, th, nst
# linearisation constants on X = ln d + ln lam^2 >= X0 = ln(3*1040)
X0 = arb(3*1040).log(); Y0 = X0 + arb('1.8389')
n0 = 2*(arb('0.317')*Y0 + 2*(1 + Y0).log() + arb('6.9')) + 10/PI*(X0 + arb('0.0002'))
alpha = n0/X0; c4 = 8*alpha + 2/X0
cL = betaM + (kap0 + betaM*arb('0.0023') + mu)/X0; c6 = 6*betaM + (6*kap0 + 6*betaM*arb('0.0023') + 7*mu)/X0
off = c4.log() + arb(2).log() - arb('0.15').log() + (c6 + arb('0.5'))/cL
P(f"E: n^0 <= alpha X with alpha = {alpha.str(6)};  4n_*+2 <= {c4.str(6)} X;  Lambda+mu <= {cL.str(6)} X;  6 Lambda + 7mu <= {c6.str(6)} X")
P(f"E: sufficient: lam^2 >= {up(cL):.4f} X (ln d + {up(off):.4f} + ln X);  used: 8.29 X (ln d + 12.7 + ln X)")
assert cL < arb('8.29') and off < arb('12.7')
# the closed form 10 (ln d + 20)^2 dominates 8.29 X (ln d + 12.7 + ln X) (proved in App. C; checked here on a grid)
okE = True
for l in [math.log(3)] + [math.log(7)*1.3**k for k in range(0, 80)]:
    u = 10*(arb(l) + 20)**2; X = arb(l) + u.log()
    okE &= bool(u > arb('8.29')*X*(arb(l) + arb('12.7') + X.log()))
P(f"E: 10(l+20)^2 > 8.29 X (l + 12.7 + ln X) on the grid l = ln 3, ln7 * 1.3^k (k < 80): {okE}")
assert okE
for d in (3, 7, 11, 19, 23, 1000003, 10**100):
    u = 10*(math.log(d) + 20)**2
    N, lndel, th, nst = data(d, u)
    rhs = (arb('0.15')/d).log() - (4*nst + 2).log()
    P(f"E: d = {d if d < 1e7 else '1e100'}: lambda_1^2 = {u:.6g}: N = {N.str(6)}, ln delta_chi <= {up(lndel):.4f}, theta <= {up(th):.3g}, "
      f"n_* <= {up(nst):.2f}, ln((4n_*+2) delta_chi) <= {up(lndel + (4*nst + 2).log()):.3f} < ln(0.15/d) = {lo((arb('0.15')/d).log()):.3f}: "
      f"{lndel < rhs}")
    assert lndel < rhs and th < 1 and N > 0
# the tail of thm:Rd(3) for c >= 1e13 (stored run: t_e <= 1e13 only): closed form, decreasing in lambda
for d in (3, 7, 11, 19, 23, 1000003):
    N, lndel, th, nst = data(d, 1e13/(2*math.pi))
    P(f"E: d = {d}: lambda^2 = 1e13/2pi: ln delta_chi <= {up(lndel):.5g}  (<= -4.7e9: {lndel < -4.7e9})")
    assert lndel < -4.7e9
# Theorem K (d = 7): delta_chi at lambda(t)^2 = (t + ln 7 + 4) e^{t/2}, t >= 60
t = 60; u = (t + math.log(7) + 4)*math.exp(t/2); N, lndel, th, nst = data(7, u)
P(f"E: d = 7, t = 60, lambda(t)^2 = {u:.4g}: ln delta_chi <= {up(lndel):.5g}")
P("pd_general.py: all checks passed")
