# r12_chain.py -- RIGOROUS (arb) explicit Levinson chains for Theorem D-II at finite lambda (closes R1 for lambda^2 >= 13).
#
#  Lemma R (majorant recursion; replaces D.6/D.6' in the computer-assisted range).  On a ray s_k = s_0 + 2k let
#     |delta_k| <= d_k,  |mu_k| (1 + d_k) <= m_k   (both evaluated at s_{k+1}),   |u_N| <= U_N,
#  and define backwards  U_k = (d_k + m_k U_{k+1}) / (1 - m_k U_{k+1})  (requires m_k U_{k+1} < 1, U_k < 1).
#  Then |u_k| <= U_k (exact identity (3.2) + triangle inequality) and
#     | ln(y_0/Y(s_0)) - ln(y_N/Y(s_N)) | <= L := sum_{k<N} -ln(1 - U_k).
#
#  Middle ray (approximant Y7, true chi):  per step at s = s_{k+1}, (p, eta) = (s/c, 1/s), |p| <= rho, |eta| <= 1/6:
#     |theta| <= M*(rho)|p|^8 + G(rho)|dX|/|s|  (Lemma M.3'),   d = |theta|/(1-|theta|),
#     ln|mu| <= -Re p + (2n+1) Re eta + A|p|^3 + B|eta|^2 + Cc|p||eta| + K0   (r12_const part P).
#  Outer ray (approximant Y3 with EXACT X):  per step, |s| >= 40:
#     |theta| <= 16 M_out/|s|^4  (Theorem G2.2),   ln|mu| <= 2 ln|zeta| + Re(eps g0) + G2|eps|^2   (r12_const part O),
#     g0 = (X+w)/(2q) - w^2/(1+w^2);   tail k >= J: monotone majorants + fixed point U* of the recursion.
#  Junction at s_N (|s_N| >= 40, |p| <= 0.6):  1 + u_N = (1 + u_N^out) exp(D(s_{N+1}) - D(s_N)),  D = ln Y3 - ln Y7,
#     |dD/ds| <= phi(|s|)  (DFT majorant of F_n on the torus (0.6, 1/20), r12_const part J),
#     |D(s_N) - D(40)| <= phi(r_N) * arc + int_40^{r_N} phi  (+ |dX| |d_X ln Y3| terms).
#  Output per (c-box, sigma-box): total bound  E = L_mid + L_out(N) + |D(s_N) - Gamma_n|   (Gamma_n := D(40), exact X)
#     | ln Wt_n(s_0) - ln K_n - Gamma_n - ln Y7(s_0) | <= E    (middle rays)
#     | ln Wt_n(s_0) - ln K_n - ln Y3(s_0) |           <= L_out(0)  (outer rays, |s_0| >= 40)
import sys, math, pickle, time
sys.path.insert(0, '.')
from flint import arb, acb, arb_poly, ctx
ctx.prec = 64

# ---------------- constants (rigorous upper bounds from r12_const_*.log; see formal_R1R2.md) ----------------
DEBUG = False
C = {
 4: dict(X0=9, mid={0.5: dict(M=0.29094, G=3.5990, A=0.0428821, B=8.02928, Cc=1.37324, K0=1e-15),
                    0.6: None},
         G2=None, Mout=None),
 0: dict(X0=1, mid={0.5: dict(M=0.010792, G=1.4758, A=None, B=None, Cc=None, K0=None), 0.6: None},
         G2=None, Mout=None),
}
def load_consts():
    import re
    txt = open('./r12_const_P.log').read()
    for m in re.finditer(r"P n=(\d) rho=([\d.]+):.*?\n\s+A = ([\d.e+-]+),\s+B = ([\d.e+-]+),\s+Cc = ([\d.e+-]+),\s+K0 = ([\d.e+-]+)", txt):
        n, rho = int(m.group(1)), float(m.group(2))
        d = C[n]['mid'].get(rho) or {}
        d.update(A=float(m.group(3)), B=float(m.group(4)), Cc=float(m.group(5)), K0=float(m.group(6)))
        C[n]['mid'][rho] = d
    try:
        import os
        txt = ''.join(open(f).read() for f in ('./r12_const_M.log', './r12_const_M_n0.log') if os.path.exists(f))
        for blk in re.split(r'(?=^M n=)', txt, flags=re.M):
            h = re.match(r"M n=(\d) rho=([\d.]+):", blk)
            if not h: continue
            n, rho = int(h.group(1)), float(h.group(2))
            mM = re.search(r"M\* <= [\d.e+-]+ \(coef sum\),\s+M\* <= ([\d.e+-]+)", blk)
            mS = re.search(r"split: M80 <= ([\d.e+-]+), M81 <= ([\d.e+-]+), M9 <= ([\d.e+-]+), 2T\+low <= ([\d.e+-]+)", blk)
            mG = re.search(r"G_n\(rho\) <= ([\d.e+-]+)", blk)
            if not (mM and mS and mG): continue
            d = C[n]['mid'].get(rho) or {}
            d.update(M=float(mM.group(1)), M80=float(mS.group(1)), M81=float(mS.group(2)), M9=float(mS.group(3)), K2=float(mS.group(4)), G=float(mG.group(1)))
            C[n]['mid'][rho] = d
        for m in re.finditer(r"R n=(\d) eta0=([\d.]+): M_eta0 <= ([\d.e+-]+),\s+G_eta0 <= ([\d.e+-]+)", open('./r12_const_R.log').read()):
            C[int(m.group(1))].setdefault('real', {})[round(1/float(m.group(2)))] = dict(M=float(m.group(3)), G=float(m.group(4)))
    except FileNotFoundError: pass
    try:
        txt = open('./r12_const_O.log').read()
        for m in re.finditer(r"O n=(\d): G_out = max_k G_k <= ([\d.e+-]+);\s+G2_out = max_k G2_k <= ([\d.e+-]+)", txt):
            C[int(m.group(1))]['G2'] = float(m.group(3))
    except FileNotFoundError: pass
load_consts()

def dX_bound(n, c_lo):
    # Theorem E (formal_chi.md): |chi_n/c - X7| <= K/c^8.  n=4 proven for c >= 150; for c < 150 used as HYPOTHESIS (E').
    if n == 0: return 667/c_lo**8, True
    if c_lo >= 1000: return 2.08e6/c_lo**8, True
    if c_lo >= 300: return 3.20e6/c_lo**8, True
    return 9.08e6/c_lo**8, c_lo >= 150

# ---------------- junction majorant phi(r) ----------------
class Phi:
    def __init__(self, n):
        J = pickle.load(open(f'./r12_junction_{n}.pkl', 'rb'))
        self.rp, self.re, self.T = J['rp'], J['re'], J['T']
        coef = J['coef']; nb = len(coef[0])
        self.polys = [arb_poly([arb(coef[a][b]) for a in range(len(coef))]) for b in range(nb)]
    def __call__(self, x, y):
        # majorant of |F| for |p| <= x*rp, |eta| <= y*re  (x, y <= 1):  sum_b P_b(x) y^b + 2T
        s = arb(0); yb = arb(1)
        for P in self.polys:
            s += P(x)*yb; yb *= y
        return s + 2*self.T
    def at(self, r1, r2, c_lo):
        # sup of the majorant over r in [r1, r2]  (increasing in x = r/(c rp), decreasing in r through y = 1/(r re))
        x = arb(r2)/(arb(c_lo)*self.rp); y = 1/(arb(r1)*self.re)
        assert x <= 1 and y <= 1, (r1, r2, c_lo)
        return self(x, y)
    def integral(self, r1, r2, c_lo, ratio=1.05):
        tot = arb(0); a = r1
        while a < r2:
            b = min(a*ratio, r2); tot += (arb(b) - a)*self.at(a, b, c_lo); a = b
        return tot

# ---------------- d/dX ln Y3 (for the exact-X vs X7 mismatch at the junction) ----------------
def dX_lnY3(s, c, X):
    # |d/dX ln Y3| = |dA1/dX + nu dA2/dX + nu^2 dA3/dX|, from sympy (factored; u^2 - 1 = 2wu, eps = nu/w = 2/s):
    #   dA1/dX = L/4,  L = ln(w/(1+q)) = ln((u-1)/(u+1))
    #   nu dA2/dX = eps (X u^4 - X + 2u^3 - 6u)/(16 (u^2+1)^2) + nu X L/16
    #   nu^2 dA3/dX = eps^2 P3(u,X)/(1536 u (u^2+1)^5) + nu^2 3(3X^2+7) L/256
    w = s/(2*c); q = (1 + w*w).sqrt(); u = w + q; eps = 2/s; nu = 1/c
    L = (w/(1 + q)).log(); u2 = u*u; v = u2 + 1
    P3 = (27*X*X*(u2**6 + 1) + 90*X*X*(u2**5 + u2) + 21*X*X*(u2**4 + u2**2) - 84*X*X*u2**3
          + 96*X*u**9 - 1056*X*u**7 - 864*X*u**5 + 288*X*u**3
          + 63*u2**6 + 210*u2**5 + 2033*u2**4 - 2756*u2**3 + 2801*u2**2 - 174*u2 + 63)
    val = L/4 + eps*(X*u2*u2 - X + 2*u2*u - 6*u)/(16*v*v) + nu*X*L/16 + eps*eps*P3/(1536*u*v**5) + nu*nu*3*(3*X*X + 7)*L/256
    return abs(val).upper()

def theta_mid(mc, pa, ea, dXa):
    # Lemma M.3' (rigorous): |theta| <= min( M* |p|^8,  |p|^8 (M80 + M81 |eta| + M9 |p|) + K2 ) + G |dX| |eta|
    t1 = mc['M']*pa**8
    if 'M81' in mc:
        t2 = pa**8*(mc['M80'] + mc['M81']*ea + mc['M9']*pa) + mc['K2']
        if t2 < t1: t1 = t2
    return t1 + mc['G']*dXa*ea

# ---------------- outer chain on a band of rays ----------------
from r12_outer import lnmu_upper, lnmu_upper_box
K2K3 = {4: (1.572, 13.1), 0: (0.441, 3.43)}      # Lemma G2.1 / formal_W_G2 2.4: |A2| <= K2/|w|, |A3| <= K3/|w|^4 (|w| >= 1)
def outer_chain(c, re0, sig, k0, n, Xb, Mout, G2=None, kmax=10**7):
    """Outer approximant Y3 (exact X), true recursion.  Points s_{k+1} = re0 + 2(k+1) + i sig (balls), k >= k0.
       per step: d_k from Theorem G2.2 (|theta| <= 16 Mout/|s|^4, |s| >= 40), m_k = exp(lnmu_upper)(1 + d_k)  (r12_outer).
       tail (Re w >= 1 + nu): monotone majorants (Lemma G2.1 bounds for A2, A3) and the fixed point U* of the recursion.
       returns (dict k -> (U_k, L_k = sum_{j>=k} -ln(1 - U_j)), ok)"""
    Xu = abs(Xb).upper(); K2, K3 = K2K3[n]
    cl = arb(c.lower()); cu = arb(c.upper()); nu_u = 1/cl
    ms, ds = [], []
    k = k0
    while True:
        x = re0 + 2*(k+1); s = acb(x, sig)
        sl = (arb(x.lower())**2 + arb(sig.lower())**2).sqrt() if x.lower() > 0 else arb(sig.lower())
        assert sl >= 40, 'outer chain below |s| = 40'
        th = 16*Mout/sl**4; d = th/(1 - th)
        lnm = lnmu_upper_box(s, c, Xb)
        ms.append(arb((lnm.exp()*(1 + d)).upper())); ds.append(arb(d.upper()))
        t = arb(x.lower())/(2*cu); xi = arb(sig.upper())/(2*cl)
        if t > 1 + nu_u:
            # monotone tail majorant for all j >= k (points with Re w >= t, |Im w| <= xi <= 1/2, |s| >= sl)
            assert xi <= 0.5
            zb = 1/(t + (1 + t*t - xi*xi).sqrt())
            tm = t - nu_u; a1 = (1 + Xu)/(4*(tm*tm + 0.75).sqrt()) + 1/(4*tm) + (tm*tm + 0.25).sqrt()/(2*(tm*tm + 0.75))
            lnmb = 1/(sl - 1) + 2*zb.log() + 2*nu_u*a1 + nu_u**2/3 + 2*nu_u*K2/(t - nu_u) + 2*nu_u**2*K3/(t - nu_u)**4
            mbar = lnmb.exp()*(1 + d)
            if mbar < 0.5:
                disc = (1 - mbar)**2 - 4*mbar*d
                Ust = ((1 - mbar) - disc.sqrt())/(2*mbar)
                D = 16*Mout/(1 - th)*(1/sl**4 + 1/(6*sl**3))
                S = D/(1 - mbar - mbar*Ust)
                Ltail = S/(1 - Ust)
                J = k; break
        k += 1
        if k - k0 > kmax: raise RuntimeError('outer tail not reached')
    res = {}
    U = arb(Ust.upper()); L = arb(Ltail.upper())
    res[J] = (U, L)
    for k in range(J - 1, k0 - 1, -1):
        i = k - k0
        m, d = ms[i], ds[i]
        prod = m*U
        if not prod < 1: return res, False
        U = arb(((d + prod)/(1 - prod)).upper())
        if not U < 1: return res, False
        L = arb((L - (1 - U).log()).upper())
        res[k] = (U, L)
    return res, True

def band_k0(re0, sig):
    # smallest k such that all points s_{j+1}, j >= k, have |s| >= 40
    k = 0
    while True:
        x = re0 + 2*(k+1)
        sl = (arb(max(x.lower(), 0))**2 + arb(sig.lower())**2).sqrt()
        if sl >= 40: return k
        k += 1

# ---------------- middle chain on one ray, with junction ----------------
def mid_ray(c, re0, sig, n, Xb, phi, Mout, G2, rhos=(0.5, 0.6), targets=None, real=None, band=None):
    cst = C[n]; X0 = cst['X0']
    cl = arb(c.lower())
    dX, dX_ok = dX_bound(n, float(c.lower()))
    dXa = arb(dX)
    # farthest admissible index: |p_{k+1}| <= 0.6 for all used points (junction majorant needs |s_{N+1}|/c <= 0.6)
    pts = []
    k = 0
    while True:
        s = acb(re0 + 2*(k+1), sig)
        sa = abs(s)
        if (sa/c).upper() > 0.6: break
        pts.append((s, sa)); k += 1
        if k > 10**6: break
    Kmax = len(pts) - 1        # points s_1..s_{Kmax+1} have |p| <= 0.6
    # candidate junction indices N: |s_N| >= target radius, N+1 <= Kmax+1
    sabs = [abs(acb(re0 + 2*kk, sig)) for kk in range(Kmax + 2)]
    cands = []
    if targets is None:
        cm = float(c.mid()); RJ = 2*math.sqrt(2*cm*math.log(cm))
        targets = sorted(set([40.0, 50.0, 60.0, 80.0] + [f*RJ for f in (0.6, 0.8, 1.0, 1.2, 1.5) if f*RJ >= 40]))
    for R in targets:
        for N in range(1, Kmax + 1):
            if sabs[N].lower() >= R:
                if N not in cands: cands.append(N)
                break
    if not cands: return None
    # outer chain once from the smallest candidate
    if band is None:
        N0 = min(cands)
        ores, ok = outer_chain(c, re0, sig, N0, n, Xb, Mout, G2)
        if not ok: return None
    else:
        ores = band
        if not ores: return None
    best = None
    CACHE = {}
    for N in sorted(cands):
        Jmax = max(ores)
        if N not in ores and N < Jmax: continue
        if N < min(ores): continue
        rN = abs(acb(re0 + 2*N, sig)); rN1 = abs(acb(re0 + 2*N + 2, sig))
        rmax = max(rN.upper(), rN1.upper()); rmin = min(rN.lower(), rN1.lower())
        rho = next((r for r in rhos if (arb(rmax)/cl).upper() <= r), None)
        if rho is None: continue
        mc = cst['mid'][rho]
        # middle per-step bounds k = 0..N-1 (points s_1..s_N), cached per rho
        cache = CACHE.setdefault(rho, dict(ms=[], ds=[], mlo=[], ok=True))
        okm = True
        cu = arb(c.upper()); sl = arb(sig.lower()); su = arb(sig.upper())
        ms, ds, mlo = cache['ms'], cache['ds'], cache['mlo']
        for kk in range(len(ms), N):
            if not cache['ok']: break
            xl = arb((re0 + 2*(kk+1)).lower()); xu = arb((re0 + 2*(kk+1)).upper())
            assert xl > 0
            sal = (xl*xl + sl*sl).sqrt(); sau = (xu*xu + su*su).sqrt()
            pa = arb((sau/cl).upper()); ea = arb((1/sal).upper())
            rep = xl/cu; reeta = xu/(sal*sal)
            if real is not None:
                # real ray s = 1 + 2k: points s = 3, 5 are outside |eta| <= 1/6 -> Schwarz in p at fixed eta (r12_const part R);
                # mu evaluated directly (MidMu.lnmu at the real p-ball, eta exact)
                sv = 3 + 2*kk
                pb = acb(arb(sv)/c); eb = acb(arb(1)/sv)
                if pa > rho: cache['ok'] = False; break
                if sv in (3, 5):
                    rc = C[n]['real'][sv]; th = rc['M']*pa**8 + rc['G']*dXa*eb.real
                else:
                    th = theta_mid(mc, pa, ea, dXa)
                if not th < 1: cache['ok'] = False; break
                d = th/(1 - th)
                lnmc = real.lnmu(pb, eb).real
                lnm = lnmc
                mlo.append(arb((lnmc.exp()*(1 - d)).lower()))
            else:
                if pa > rho or ea > arb(1)/6: cache['ok'] = False; break
                th = theta_mid(mc, pa, ea, dXa)
                if not th < 1: cache['ok'] = False; break
                d = th/(1 - th)
                lnm = -rep + X0*reeta + mc['A']*pa**3 + mc['B']*ea**2 + mc['Cc']*pa*ea + mc['K0']
            ms.append(arb((lnm.exp()*(1 + d)).upper())); ds.append(arb(d.upper()))
        if len(ms) < N: okm = False
        if not okm:
            if DEBUG: print('  N',N,'okm fail')
            continue
        # junction
        Uo, Lo = ores[N] if N in ores else ores[Jmax]     # k >= J: U_k <= U*, sum_{j>=k} <= tail sum (monotone)
        dD = 2*phi.at(rmin, rmax, cl) + dXa*(dX_lnY3(acb(re0 + 2*N, sig), c, Xb) + dX_lnY3(acb(re0 + 2*N + 2, sig), c, Xb))
        UN = arb(((1 + Uo)*dD.exp() - 1).upper())
        # spread of D between s_N and the reference point s = 40
        argmax = (math.pi/2 + math.asin(min(1.0, 0.5/float(rN.lower()))))
        spread = phi.at(rN.lower(), rN.upper(), cl)*arb(rN.upper())*argmax + phi.integral(40.0, float(rN.upper()), cl) \
                 + dXa*(dX_lnY3(acb(re0 + 2*N, sig), c, Xb) + dX_lnY3(acb(40), c, Xb))
        # backward middle recursion (Lemma R); on the real ray also the forward recursion from the EXACT u_0
        # (recursion at s = 1:  Wt(3)/Wt(1) = X_n, so u_0 = X_n Y7(1)/Y7(3) - 1), |u_{k+1}| <= (d_k + |u_k|)/(|mu_k|(1-d_k)(1-|u_k|)).
        Ub = [None]*(N + 1); Ub[N] = UN; U = UN; okr = True
        for kk in range(N - 1, -1, -1):
            prod = ms[kk]*U
            if not prod < 1: U = None; break
            U = arb(((ds[kk] + prod)/(1 - prod)).upper())
            if not U < 1: U = None; break
            Ub[kk] = U
        Uf = [None]*(N + 1)
        if real is not None:
            rho0 = real.rho(acb(1/c), acb(1))[0]        # Y7(3)/Y7(1) = rho_+ at s = 1 (p = 1/c, eta = 1; exact algebraic identity)
            Uf[0] = arb(abs(Xb/rho0 - 1).upper())
            for kk in range(N):
                if Uf[kk] is None or not Uf[kk] < 1 or not mlo[kk] > 0: break
                v = (ds[kk] + Uf[kk])/(mlo[kk]*(1 - Uf[kk]))
                Uf[kk + 1] = arb(v.upper()) if v < 1 else None
        L = arb(0)
        for kk in range(N):
            cands_u = [x for x in (Ub[kk], Uf[kk]) if x is not None]
            if not cands_u: okr = False; break
            Uk = min(cands_u, key=lambda x: float(x.upper()))
            L = arb((L - (1 - Uk).log()).upper())
        U = Ub[0] if Ub[0] is not None else Uf[0]
        if not okr:
            if DEBUG: print('  N',N,'recursion fail at k',kk)
            continue
        tot = arb((L + Lo + spread).upper())
        rec = dict(N=N, rN=float(rN.mid()), rho=rho, Lmid=float(L.upper()), Lout=float(Lo.upper()), spread=float(spread.upper()),
                   UN=float(UN.upper()), U0=float(U.upper()), tot=float(tot.upper()), dX_ok=dX_ok)
        if DEBUG: print('  N',N,rec)
        if best is None or rec['tot'] < best['tot']: best = rec
    return best

def outer_ray(c, re0, sig, n, Xb, Mout, G2, band=None):
    s0 = acb(re0, sig)
    if abs(s0).lower() < 40: return None
    # recursion for u_k, k >= 0 uses points s_{k+1}; ln(y_0/Y3(s_0)) - ln K_n = -sum_{k>=0} Log(1+u_k)
    if band is None:
        res, ok = outer_chain(c, re0, sig, 0, n, Xb, Mout, G2)
        if not ok: return None
    else: res = band
    if 0 not in res: return None
    U, L = res[0]
    return dict(Lout=float(L.upper()), U0=float(U.upper()))

def Xball(n, c):
    # exact X_n = chi_n/c lies in X7(nu) +- dX  (Theorem E / hypothesis E')
    kap = pickle.load(open('./mid_formal.pkl', 'rb'))[n]['kap']
    nu = 1/c; X = arb(2*n + 1); nua = arb(1)
    for a in range(1, len(kap)):
        nua = nua*nu; X -= arb(kap[a].numerator)/kap[a].denominator*nua
    dX, _ = dX_bound(n, float(c.lower()))
    return acb(arb(X.mid(), float(X.rad()) + dX*1.0000001))

if __name__ == '__main__':
    # quick test
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    lam2 = float(sys.argv[2]) if len(sys.argv) > 2 else 13
    Mout = float(sys.argv[3]) if len(sys.argv) > 3 else 200.0
    cm = 2*math.pi*lam2; c = arb(cm, cm*1e-3)
    phi = Phi(n); Xb = Xball(n, c); G2 = C[n]['G2'] or 50.0
    print('consts', C[n]['mid'], 'G2', G2, 'Mout', Mout, 'X', Xb)
    re0 = arb(0.5, 1.0)
    for sg in (6, 10, 20, 30, 40, 60, 90):
        sig = arb(sg, 0.1)
        t0 = time.time()
        r = mid_ray(c, re0, sig, n, Xb, phi, Mout, G2)
        o = outer_ray(c, re0, sig, n, Xb, Mout, G2)
        print(sg, r, o, f'{time.time()-t0:.2f}s', flush=True)
