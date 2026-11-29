# r12_const.py -- RIGOROUS (arb) constants for R1/R2 of formal_W_G2.md, section 7.
#  usage: python r12_const.py M|P|O   (parts can be run separately; results appended to r12_const_<part>.log)
#  Part M: M*(rho), G_n(rho) of Lemma M.3' on the polydiscs |p|<=rho, |eta|<=1/6, rho in {0.6, 0.75, 1}
#          (method of formal_W_G2.md 1.2: crude max-principle bound B on a larger torus, DFT + aliasing tail,
#           grid max + Lipschitz correction).
#  Part P: middle-zone profile remainder r = ln mu_mid - [(2n+1) eta - p] on the polydisc (rho, 1/6):
#          |r| <= A|p|^3 + B|eta|^2 + Cc |p||eta| + K0     (rigorous majorant from the DFT coefficients)
#          and Lambda_mid = sup |mu_mid| (max principle, adaptive ball cells).
#  Part O: outer-zone profile: G_k = sup |ln mu_out - 2 ln zeta| / |eps| on {|zeta - z_k| <= r_k} x {|eps| <= 1/20},
#          X in [8.8, 9] (n=4) or [0.95, 1] (n=0)  (Schwarz in eps: the function vanishes at eps = 0);
#          Lambda_out,k = sup |mu_out| on the same polydiscs.
import sys, time
sys.path.insert(0, '.')
from r12_common import MidMu, outer_lnmu_minus
from g2_Mstar import fourier_bound, dft2, arc_ball
from g2_outer import OuterTheta
from flint import acb, arb, ctx
ctx.prec = 160
pi = arb.pi()

STAT = dict(cells=0)
def adapt_rel(fun, A, a, b, c_, d, depth=0, tol=0.02, floor=1e-6, maxdepth=14):
    """rigorous upper bound of fun(a-arc, c-arc) where A(a,b,c,d) builds the cell balls; refine until the enclosure is tight"""
    STAT['cells'] += 1
    try: v = abs(fun(*A(a, b, c_, d)))
    except Exception: v = None
    if v is not None and v.upper().is_finite() and v.rad() <= tol*max(float(v.mid()), floor): return v.upper()
    if depth >= maxdepth: raise ValueError('refinement failed')
    m1 = (a+b)/2; m2 = (c_+d)/2
    return max(adapt_rel(fun, A, x0, x1, y0, y1, depth+1, tol, floor, maxdepth) for (x0, x1) in ((a, m1), (m1, b)) for (y0, y1) in ((c_, m2), (m2, d)))
def torus_sup(fun, z1, R1, R2, N1, N2, **kw):
    """sup |fun| over the torus |x - z1| = R1, |y| = R2 (rigorous upper bound)"""
    A = lambda a, b, c_, d: (acb(complex(z1)) + arc_ball(arb(R1), a, b), arc_ball(arb(R2), c_, d))
    B = arb(0)
    for i in range(N1):
        for j in range(N2):
            v = adapt_rel(fun, A, 2*pi*i/N1, 2*pi*(i+1)/N1, 2*pi*j/N2, 2*pi*(j+1)/N2, **kw)
            if v > B: B = arb(v)
    return B
def U(x): return float(x.upper())

def partM(log):
    # M*(rho) and the refined split  |theta_7| <= |p|^8 (M80 + M81 |eta| + M9 |p|) + 2T   (a_{8,0} = 0 exactly, formal_W_G2 1.3)
    for n in PART_N:
        T7 = MidMu(n)
        for rho in (0.5, 0.6, 0.75, 1.0):
            t0 = time.time(); STAT['cells'] = 0
            Rp = rho + 0.25; Re_ = arb(1)/5; re_ = arb(1)/6
            B = torus_sup(T7.theta, 0, Rp, Re_, 48, 64, tol=0.5, floor=2.0)
            N1 = 192 if rho >= 0.75 else 128; N2 = 224
            S, T, low, gm, lead, lip = fourier_bound(T7.theta, arb(rho), re_, arb(Rp), Re_, B, N1, N2, 8)
            Mc = (S + 2*T)/arb(rho)**8; Ml = (gm + lip)/arb(rho)**8
            vals = [[T7.theta(acb(rho)*acb(0, 2*pi*l/N1).exp(), re_*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
            C = dft2(vals, N1, N2)
            a = lambda j, k: abs(C[j][k])
            M80 = a(8, 0)/arb(rho)**8
            M81 = sum((a(8, k) for k in range(1, N2)), arb(0))/(arb(rho)**8*re_)
            M9 = sum((a(j, k) for j in range(9, N1) for k in range(N2)), arb(0))/arb(rho)**9
            low = sum((a(j, k) for j in range(8) for k in range(N2)), arb(0))
            log(f"M n={n} rho={rho}: B(|p|={Rp},|eta|=1/5) <= {U(B):.4g} (cells {STAT['cells']});  T <= {U(T):.3g};  sum_(j<8)|c| = {U(low):.3g}")
            log(f"      M* <= {U(Mc):.6g} (coef sum),  M* <= {U(Ml):.6g} (grid+Lipschitz);  grid max |theta|/rho^8 = {U(gm/arb(rho)**8):.6g}   [{time.time()-t0:.0f}s]")
            log(f"      split: M80 <= {U(M80):.4g}, M81 <= {U(M81):.6g}, M9 <= {U(M9):.6g}, 2T+low <= {U(2*T+low):.3g}")
            STAT['cells'] = 0
            G = torus_sup(T7.G, 0, rho, re_, 48, 48, tol=0.5, floor=1.0, maxdepth=8)
            log(f"      G_n(rho) <= {U(G):.6g}  (cells {STAT['cells']})")

def partP(log):
    for n in PART_N:
        T7 = MidMu(n)
        for rho in ((0.5, 0.6, 0.75) if n == 4 else (0.5, 0.6)):
            t0 = time.time(); STAT['cells'] = 0
            Rp = rho + 0.25; Re_ = arb(1)/5; re_ = arb(1)/6
            B = torus_sup(T7.r, 0, Rp, Re_, 48, 64, tol=0.5, floor=2.0)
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
            log(f"P n={n} rho={rho}: B_r <= {U(B):.4g}, T <= {U(T):.3g};  |r| <= A|p|^3 + B|eta|^2 + Cc|p eta| + K0 with")
            log(f"      A = {U(A_):.6g},  B = {U(Bc):.6g},  Cc = {U(Cc):.6g},  K0 = {U(K0):.3g}   [{time.time()-t0:.0f}s]")
            log("      leading coefficients a_jk: " + ", ".join(f"{jk}: {complex(float(v.real.mid()), float(v.imag.mid())):.5f}" for jk, v in lead.items()))
            L = (arb(rho) + (2*n+1)*re_ + A_*arb(rho)**3 + Bc*re_**2 + Cc*arb(rho)*re_ + K0).exp()
            log(f"      Lambda_mid = sup|mu_mid| <= exp(rho + (2n+1)/6 + A rho^3 + B/36 + Cc rho/6 + K0) = {U(L):.6g}")

DISCS = [(0.10, 0.13, 0.18), (0.33, 0.17, 0.22), (0.58, 0.32, 0.38), (0.86, 0.36, 0.42), (0.82-0.33j, 0.22, 0.27)]
def partO(log):
    OT = OuterTheta()
    for (name, X0, rX) in (('n=4', 8.9, 0.1), ('n=0', 0.975, 0.025)):
        Xb = acb(arb(X0, rX))
        Gmax = arb(0); Lmax = arb(0)
        for k, (zc, r, R) in enumerate(DISCS):
            t0 = time.time(); STAT['cells'] = 0
            g = lambda z, e: outer_lnmu_minus(OT, z, e, Xb)
            Sg = torus_sup(g, zc, r, arb(1)/20, 64, 16, tol=0.1, floor=1e-2, maxdepth=10)
            Gk = Sg*20
            STAT2 = STAT['cells']; STAT['cells'] = 0
            # second order: ln mu_out - 2 ln zeta - eps*g0,  g0 = (X+w)/(2q) - w^2/(1+w^2)  (w = (1-zeta^2)/(2 zeta), q = (1+zeta^2)/(2 zeta))
            def g2(z, e):
                w = (1 - z*z)/(2*z); q = (1 + z*z)/(2*z)
                return outer_lnmu_minus(OT, z, e, Xb) - e*((Xb + w)/(2*q) - w*w/(1 + w*w))
            S2 = torus_sup(g2, zc, r, arb(1)/20, 64, 16, tol=0.1, floor=1e-3, maxdepth=10)
            G2k = S2*400
            log(f"O {name} disc {k+1}: G2_k = sup|ln mu_out - 2 ln zeta - eps g0|/|eps|^2 <= {U(G2k):.6g} (cells {STAT['cells']})")
            STAT['cells'] = 0
            G2max = max(G2max, G2k) if k else G2k
            Lk = ((abs(arb(abs(complex(zc))) + r))**2*(Gk/20).exp())
            log(f"O {name} disc {k+1} (z={zc}, r={r}): G_k = sup|ln mu_out - 2 ln zeta|/|eps| <= {U(Gk):.6g} (cells {STAT2});  sup|mu_out| <= (|z_k|+r_k)^2 e^{G_k/20} = {U(Lk):.6g}   [{time.time()-t0:.0f}s]")
            Gmax = max(Gmax, Gk); Lmax = max(Lmax, Lk)
        log(f"O {name}: G_out = max_k G_k <= {U(Gmax):.6g};  G2_out = max_k G2_k <= {U(G2max):.6g};  Lambda_out <= {U(Lmax):.6g}")

def partR(log):
    # real ray s = 1, 3, 5, 7, ...: the points s = 3, 5 lie outside |eta| <= 1/6.  At fixed eta0, p -> theta_7(p, eta0) is entire
    # with a zero of order 8 at p = 0: 1-D DFT on |p| = 1/2 with crude bound B on |p| = 3/4 (max principle + Cauchy tail) gives
    #   |theta_7(p, eta0)| <= M_eta0 |p|^8  (|p| <= 1/2),   G_eta0 = sup_{|p|<=1/2} |1/((1-eta0) rho_-)|.
    rho = arb(1)/2; Rp = arb(3)/4; Nf = 128
    for n in PART_N:
        T7 = MidMu(n)
        for e0 in (arb(1)/3, arb(1)/5):
            STAT['cells'] = 0
            A = lambda a, b, c_, d: (arc_ball(Rp, a, b), acb(e0))
            B = arb(0)
            for i in range(128):
                v = adapt_rel(T7.theta, A, 2*pi*i/128, 2*pi*(i+1)/128, arb(0), arb(0), tol=0.5, floor=1.0, maxdepth=10)
                if v > B: B = arb(v)
            vals = [T7.theta(rho*acb(0, 2*pi*l/Nf).exp(), acb(e0)) for l in range(Nf)]
            q = rho/Rp; T = B*q**Nf/(1 - q)
            S = arb(0); low = arb(0)
            for j in range(Nf):
                cj = sum((vals[l]*acb(0, -2*pi*j*l/Nf).exp() for l in range(Nf)), acb(0))/Nf
                if j >= 8: S += abs(cj)
                else: low = max(low, abs(cj))
            M = (S + 2*T)/rho**8
            STAT['cells'] = 0
            A2 = lambda a, b, c_, d: (arc_ball(rho, a, b), acb(e0))
            G = arb(0)
            for i in range(128):
                v = adapt_rel(T7.G, A2, 2*pi*i/128, 2*pi*(i+1)/128, arb(0), arb(0), tol=0.02, floor=1e-3, maxdepth=10)
                if v > G: G = arb(v)
            log(f"R n={n} eta0={float(e0.mid()):.4f}: M_eta0 <= {U(M):.6g},  G_eta0 <= {U(G):.6g}   [B(|p|=3/4) <= {U(B):.3g}, T <= {U(T):.2g}, max_(j<8)|c_j| = {U(low):.2g}]")

def partJ(log):
    # junction majorant: F_n = d/ds[ln Y3(X7) - ln Y7] on the torus (rho_p, rho_eta) = (0.6, 1/20), crude bound on (0.95, 1/5)
    import pickle
    from g2_junction import Junction
    from g2_Mstar import crude_sup
    Rp, Re_ = arb(0.95), arb(1)/5
    rp, re_ = arb(0.6), arb(1)/20
    N1, N2 = 96, 32
    for n in (4, 0):
        Jn = Junction(n); t0 = time.time()
        B = crude_sup(Jn.F, Rp, Re_, 32, 64, cap=1e4)
        vals = [[Jn.F(acb(rp)*acb(0, 2*pi*l/N1).exp(), acb(re_)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
        C = dft2(vals, N1, N2)
        q1 = rp/Rp; q2 = re_/Re_
        T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
        coef = [[U(abs(C[a][b])) for b in range(N2)] for a in range(N1)]
        pickle.dump({'coef': coef, 'T': U(T), 'rp': 0.6, 're': 0.05}, open(f'./r12_junction_{n}.pkl', 'wb'))
        big = sorted(((coef[a][b]/(0.6**a*0.05**b), (a, b)) for a in range(12) for b in range(8) if coef[a][b] > 1e-25), key=lambda x: (x[1][1], x[1][0]))[:12]
        log(f"J n={n}: B(|p|=0.95,|eta|=1/5) <= {U(B):.4g};  T <= {U(T):.3g};  |a_ab| (a<12,b<8, >1e-25): " + ", ".join(f"{ab}:{v:.4g}" for v, ab in big) + f"   [{time.time()-t0:.0f}s]")

PART_N = (4, 0)
if __name__ == '__main__':
    part = sys.argv[1]
    if len(sys.argv) > 2: PART_N = tuple(int(x) for x in sys.argv[2].split(','))
    f = open(f'./r12_const_{part}' + ('' if len(sys.argv) <= 2 else '_n' + sys.argv[2].replace(',', '')) + '.log', 'a')
    def log(s): print(s, flush=True); f.write(s + '\n'); f.flush()
    {'M': partM, 'P': partP, 'O': partO, 'J': partJ, 'R': partR}[part](log)
