# pt2_const.py -- RIGOROUS (arb) constants for the closed-form cover of the partner mode n = 1 (formal_partner2.md, section 2).
#  usage: python pt2_const.py M|P|J|O|G   (log: pt2_const_<part>.log)
#  M: M*_1(rho), G_1(rho) of Lemma M.3' on |p| <= rho, |eta| <= 1/6 for rho = 0.6 (rho = 0.5: pt1_Mstar.log / pt1_G.log)
#  P: profile remainder r = ln mu - [3 eta - p]:  |r| <= A|p|^3 + B|eta|^2 + Cc|p eta| + K0  (rho = 0.5, 0.6), method of r12_const P
#  J: junction majorant of F_1 (pt2_lib.JunctionOdd) on the torus (0.6, 1/20), crude bound on (0.95, 1/5) -> pt2_junction_1.pkl
#  O: outer constants for X in [2.95, 3]: cov_outer_consts (beta = 0.35, 0.5) and K2, K3 of Lemma G2.1 (method g2_ampbound)
#  G: check of the Stirling remainder bound eG against acb lgamma
import sys, time, pickle
sys.path.insert(0, '.')
from flint import acb, arb, ctx
from pt2_lib import MidMuOdd, JunctionOdd, lng, lnghat, eG
from g2_Mstar import crude_sup, fourier_bound, dft2, STATS
ctx.prec = 160
pi = arb.pi()
def U(x): return float(x.upper())

def partM(log):
    T7 = MidMuOdd()
    for rho in (0.6,):
        Rp = arb(rho) + arb(1)/4; Re_ = arb(1)/5; re_ = arb(1)/6; t0 = time.time()
        B = crude_sup(T7.theta, Rp, Re_, 32, 64)
        S, T, low, gm, lead, lip = fourier_bound(T7.theta, arb(rho), re_, Rp, Re_, B, 128, 128, 8)
        Mst = (S + 2*T)/arb(rho)**8
        log(f"M n=1 rho={rho}: B(|p|={float(Rp.mid())},|eta|=1/5) <= {U(B):.4g};  sum_(j>=8)|c| = {U(S):.4g}, T <= {U(T):.3g}, max_(j<8)|c| = {U(low):.3g}  =>  M*_1 <= {U(Mst):.6g}  [grid max |theta|/rho^8 = {U(gm/arb(rho)**8):.5g}; {time.time()-t0:.0f}s]")
        for cap in (2.6, 2.3, 2.1):
            STATS['cells'] = 0
            try:
                G = crude_sup(T7.G, arb(rho), re_, 64, 64, cap=cap)
                log(f"      G_1(rho={rho}) = sup|1/((1-2eta) rho_-)| <= {U(G):.6g}  (cap {cap}, cells {STATS['cells']})")
            except ValueError as e: log(f"      G cap {cap}: {e}")

def partP(log):
    T7 = MidMuOdd()
    for rho in (0.5, 0.6):
        t0 = time.time()
        Rp = arb(rho) + arb(1)/4; Re_ = arb(1)/5; re_ = arb(1)/6
        B = crude_sup(T7.r, Rp, Re_, 32, 64, cap=100)
        N1, N2 = 160, 224
        vals = [[T7.r(acb(rho)*acb(0, 2*pi*l/N1).exp(), acb(re_)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
        C = dft2(vals, N1, N2)
        q1 = arb(rho)/Rp; q2 = re_/Re_
        T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
        a = lambda j, k: abs(C[j][k])
        A_ = sum((a(j, 0) for j in range(3, N1)), arb(0))/arb(rho)**3
        Cc = sum((a(j, 1) for j in range(1, N1)), arb(0))/(arb(rho)*re_)
        Bc = sum((a(j, k) for j in range(N1) for k in range(2, N2)), arb(0))/re_**2
        K0 = a(0, 0) + a(1, 0) + a(2, 0) + a(0, 1) + 2*T
        lead = {jk: (C[jk[0]][jk[1]]/(arb(rho)**jk[0]*re_**jk[1])) for jk in ((3, 0), (5, 0), (1, 1), (0, 2), (2, 1))}
        log(f"P n=1 rho={rho}: B_r <= {U(B):.4g}, T <= {U(T):.3g};  low |a00|,|a10|,|a20|,|a01| = {U(a(0,0)):.2g}, {U(a(1,0)):.2g}, {U(a(2,0)):.2g}, {U(a(0,1)):.2g};  |r| <= A|p|^3 + B|eta|^2 + Cc|p eta| + K0 with")
        log(f"      A = {U(A_):.6g},  B = {U(Bc):.6g},  Cc = {U(Cc):.6g},  K0 = {U(K0):.3g}   [{time.time()-t0:.0f}s]")
        log("      leading coefficients a_jk: " + ", ".join(f"{jk}: {complex(float(v.real.mid()), float(v.imag.mid())):.5f}" for jk, v in lead.items()))

def partJ(log):
    Rp, Re_ = arb(0.95), arb(1)/5
    rp, re_ = arb(0.6), arb(1)/20
    N1, N2 = 96, 32
    Jn = JunctionOdd(); t0 = time.time()
    B = crude_sup(Jn.F, Rp, Re_, 32, 64, cap=1e4)
    vals = [[Jn.F(acb(rp)*acb(0, 2*pi*l/N1).exp(), acb(re_)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
    C = dft2(vals, N1, N2)
    q1 = rp/Rp; q2 = re_/Re_
    T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
    coef = [[U(abs(C[a][b])) for b in range(N2)] for a in range(N1)]
    pickle.dump({'coef': coef, 'T': U(T), 'rp': 0.6, 're': 0.05}, open('./pt2_junction_1.pkl', 'wb'))
    big = sorted(((coef[a][b]/(0.6**a*0.05**b), (a, b)) for a in range(12) for b in range(8) if coef[a][b] > 1e-25), key=lambda x: (x[1][1], x[1][0]))[:14]
    log(f"J n=1: B(|p|=0.95,|eta|=1/5) <= {U(B):.4g};  T <= {U(T):.3g};  J0 check |c00|,|c10|,|c01| = {coef[0][0]:.2g}, {coef[1][0]:.2g}, {coef[0][1]:.2g};  rescaled |a_ab| (>1e-25): " + ", ".join(f"{ab}:{v:.4g}" for v, ab in big) + f"   [{time.time()-t0:.0f}s]")

def partO(log):
    sv = sys.argv; sys.argv = ['x']
    import cov_outer_consts as CO
    sys.argv = sv
    X = acb(arb(2.975, 0.025))
    CO.XB[1] = X
    for beta in (0.35, 0.5):
        CO.beta = beta
        s = CO.run(1).replace('OUTC n=1', 'OUTC n=1').replace(f'beta={beta}', f'beta={beta}')
        log(s)
        open(f'./pt2_outer_consts_{beta:g}.log', 'w').write(s + '\n')
    # K2, K3 (Lemma G2.1 for X in [2.95, 3]): sup over |zeta| = 0.45 of |w A_2| and |A_3/zeta^4| (max principle), method g2_ampbound
    from g2_outer import OuterTheta
    OT = OuterTheta()
    def g2(z, X):
        w = (1 - z*z)/(2*z); Lt = ((1-z)/(1+z)).log() + 2*z
        return OT.Bval(2, z, X) + w*OT.lam(2, X)*Lt
    def g3(z, X):
        w = (1 - z*z)/(2*z); Lt = ((1-z)/(1+z)).log() + 2*z + 2*z**3/3
        return (OT.Bval(3, z, X)/w**2 + OT.lam(3, X)*Lt)/z**4
    R = arb(45)/100; res = []
    for gf in (g2, g3):
        B = arb(0); N = 512
        for i in range(N):
            ph = (2*i+1)*pi/N; r = R*pi/N
            c = acb(R)*acb(0, ph).exp(); rr = float((r + c.real.rad() + c.imag.rad()).upper())*(1+1e-9)
            Z = acb(arb(c.real.mid(), rr), arb(c.imag.mid(), rr))
            v = abs(gf(Z, X)).upper()
            if v > B: B = arb(v)
        res.append(B)
    K3 = res[1]*arb(0.602)**4
    log(f"K n=1 X in [2.95,3]: a_2 = sup|w A_2| <= {U(res[0]):.5g};  a_3 = sup|A_3/zeta^4| <= {U(res[1]):.5g};  K2 = a_2 <= {U(res[0]):.4g},  K3 = a_3 0.602^4 <= {U(K3):.4g}")

def partG(log):
    mx = 0.0
    for re in (-0.5, 0.0, 0.5, 1.0, 1.5, 3, 10, 30):
        for im in (0, 5, 20, 39.9, 40, 60, 100, 1000):
            s = acb(re, im); a = abs(s)
            if a < 40: continue
            v = abs(lng(s) - lnghat(s)); b = eG(a.lower())
            mx = max(mx, float((v/b).upper()))
    log(f"G: max |ln g - ln ghat| / eG(|s|) over 40 test points (Re s in [-1/2, 30], |s| >= 40) = {mx:.4g}  (< 1 required)")

if __name__ == '__main__':
    part = sys.argv[1]
    f = open(f'./pt2_const_{part}.log', 'a')
    def log(s): print(s, flush=True); f.write(s + '\n'); f.flush()
    {'M': partM, 'P': partP, 'J': partJ, 'O': partO, 'G': partG}[part](log)
