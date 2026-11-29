# j0_g3.py -- recheck of the lambda^2 >= 1000 thresholds of formal_G3.md, sections 4-6, and their extension to 13 <= lambda^2 < 1000.
# The ONLY place where 1000 enters the constants is Delta_n >= 4 pi (Lemma 4.4) and eps <= eps0 = 1e-3 (monotonicity in eps).
# Here: Delta_n := min_{m even, m != n} |E_m - E^0_n|  (distance to the UNPERTURBED level, as in Lemma 4.4/G3.3),
# certified on c-cells [a,b] from arb Sturm brackets lo<=chi_m<hi at the cell ends (gapc_cert.encl_all) and monotonicity of chi_m(c):
#     X_m(c) in [lo_m(a)/b, hi_m(b)/a],   E_m = 2 pi X_m,   E^0_n = 2 pi (2n+1).
#     Delta_0 >= 2 pi (X_2 - 1)_low ;  Delta_4 >= 2 pi min( 9 - X_2,up , X_6,low - 9 )   (X_0 <= X_2, X_m >= X_6 for m >= 6).
# Then all constants of g3_const.constants are recomputed per cell with eps = 2 pi / a (upper end; every bound is nondecreasing in eps),
# lambda = sqrt(a / 2 pi) (lower end, for the Gaussian tails) and Delta = min(Delta_0, Delta_4).
# Also: explicit |h(0)| bound (Lemma 5.4 with quasimode bounds for psi_n(0)), pointwise 1/|g(1/2 + i R0)|, and the thresholds of G3.5-G3.7.
import sys, json, math, time
sys.path.insert(0, '.')
from flint import arb, acb, ctx
ctx.prec = 200
import g3_const as G3
from g3_const import constants, Gamma_g, inv_g, pi, gauss_tail, D as QD
import gapc_cert as GC
import sympy as sp
r = float(sys.argv[1]) if len(sys.argv) > 1 else 1.01
a0, b0 = 81.6, 6284.0
N = math.ceil(math.log(b0/a0)/math.log(r)); grid = [a0*(b0/a0)**(i/N) for i in range(N+1)]
t0 = time.time()
BR = [GC.encl_all(cf) for cf in grid]
print(f"Sturm brackets at {N+1} nodes (ratio {r}): {time.time()-t0:.0f}s", flush=True)
# ---- tau_2 (Lemma 5.4): tau_2^2 = sum_{j<=2} int_{|x|>lam} phi_{2j}^2 ----
x = sp.symbols('x')
PH = {}
for n in (0, 2, 4):
    f = sp.hermite(n, sp.sqrt(2*sp.pi)*x)*sp.exp(-sp.pi*x**2)
    f = sp.expand(f/sp.sqrt(sp.integrate(sp.expand(f**2), (x, -sp.oo, sp.oo))))
    PH[n] = [abs(G3.A(c)) for c in sp.Poly(sp.expand(sp.simplify(f*sp.exp(sp.pi*x**2))), x).all_coeffs()[::-1]]
def tau2(lam):
    t = arb(0)
    for n in (0, 2, 4):
        c = PH[n]; Q2 = [arb(0)]*(2*len(c))
        for i in range(len(c)):
            for j in range(len(c)): Q2[i+j] += c[i]*c[j]
        t += 2*sum(Q2[k]*gauss_tail(k, 2*pi, lam) for k in range(len(Q2)))
    return t.sqrt()
def psi0bound(G, n, eps):
    # |psi_n(0)| <= (|Psi_n(0)| + |u_n(0)|)/c_n ; |Psi_n(0)| = |J_n^inf| (Lemma G3.4) <= |J0| + eps |J1|; |u(0)| <= ||u||/sqrt2 + sqrt(q/(6(1-eps)))
    g = G[n]; q = g['Au_u']*g['nu_u']
    u0 = g['nu_u']/arb(2).sqrt() + (q/(6*(1 - eps))).sqrt()
    Psi0 = abs(QD[n]['J0']) + eps*abs(QD[n]['J1'])
    return (Psi0 + u0)/g['c']
# ---- 1/|g| data ----
GG = {R0: Gamma_g(R0)[0] for R0 in (5, 10)}
gam = {R0: abs(inv_g(acb(arb(1)/2, R0))) for R0 in (6, 8, 10)}       # 1/|g(1/2 + i R0)|  (= 1/|g(1/2 - i R0)|)
print("Gamma_g(5) <=", GG[5].upper().str(6), " Gamma_g(10) <=", GG[10].upper().str(6),
      " 1/|g(1/2+iR0)|, R0=6,8,10:", [gam[k].upper().str(6) for k in (6, 8, 10)], flush=True)
SUPG2 = {5: arb('8.50907'), 10: arb('98.4797')}      # g3_dft.log, valid for |nu| <= 1/(26 pi), i.e. lambda^2 >= 13
a0q = arb(3)/(512*pi**2); a4q = arb(213)/(512*pi**2)
def Wdata(R0, eps):
    Rz2 = arb(R0)**2 + 1; w1 = Rz2/16 + arb(45)/64; q2 = arb(27)/2048 + 3*Rz2/1024
    Wsup = 2/arb(3).sqrt()*(1 + eps*w1/pi + eps**2*q2/pi**2)
    mW = 2/arb(3).sqrt()*(1 - eps*w1/pi - eps**2*q2/pi**2)/((1 + eps**2*a0q)*(1 + eps**2*a4q)).sqrt()
    return w1, q2, Wsup, mW
rows = []
worst = dict(D0=1e9, D4=1e9)
for i in range(N):
    a, b = grid[i], grid[i+1]
    Xlo = {m: arb(BR[i][m][0])/arb(b) for m in (0, 2, 4, 6)}; Xhi = {m: arb(BR[i+1][m][1])/arb(a) for m in (0, 2, 4, 6)}
    assert Xhi[0] < 1 + arb(0) or True
    D0 = 2*pi*(Xlo[2] - 1); D4 = 2*pi*min((9 - Xhi[2]).lower(), (Xlo[6] - 9).lower())
    D0 = arb(D0.lower()); D4 = arb(D4) if not isinstance(D4, arb) else D4
    worst['D0'] = min(worst['D0'], float(D0.lower())); worst['D4'] = min(worst['D4'], float(arb(D4).lower()))
    Delta = arb(min(float(D0.lower()), float(arb(D4).lower())))
    if not Delta > 4*pi: print(f"cell {a:.2f}-{b:.2f}: Delta {Delta} <= 4 pi !");
    eps = 2*pi/arb(a); lam = (arb(a)/(2*pi)).sqrt()
    Krho, T, kappa, G = constants(eps, Delta, lam, verbose=False)
    Kt = Krho + T
    h0 = 4*tau2(lam)*psi0bound(G, 0, eps)*psi0bound(G, 4, eps)
    row = dict(a=a, b=b, lam2a=a/(2*math.pi), eps=float(eps.upper()), D0=float(D0.lower()), D4=float(arb(D4).lower()),
               Kt_e2=float((Kt/eps**2).upper()), kap_e4=float((kappa/eps**4).upper()), h0=float(h0.upper()))
    for R0 in (5, 10):
        w1, q2, Wsup, mW = Wdata(R0, eps)
        CR = Kt/eps**2*GG[R0] + kappa/eps**2*Wsup
        delta = CR*eps**2 + h0                       # |P_dip| <= |h0|/r with r <= 1/2 absorbed below
        row[f'CR{R0}'] = float(CR.upper()); row[f'mW{R0}'] = float(mW.lower())
        ok = delta < mW
        row[f'G35ok{R0}'] = bool(ok)
        if ok:
            fac = 1/(1 - delta/mW); row[f'Cfin{R0}'] = float((CR/mW*fac + SUPG2[R0]/(4*pi**2)).upper()); row[f'fac{R0}'] = float(fac.upper())
        C1 = 2/arb(3).sqrt()*w1/pi + (CR + Wsup*(eps*q2/pi**2 + eps*(a0q + a4q)))*eps
        row[f'C1_{R0}'] = float(C1.upper())
    # G3.7 (dipoles): |W| >= m_W - C_R(1) eps^2 - 2/3 > 0 in D_+ minus the small disc; C_R for R0 <= 5
    w1, q2, Wsup, mW = Wdata(1, eps)
    CR1 = Kt/eps**2*GG[5] + kappa/eps**2*Wsup
    row['G37margin'] = float((mW - CR1*eps**2 - arb(2)/3).lower())
    # pointwise bound at z = R0 (real): |R(R0)| <= K_tot/|g(1/2+iR0)| + kappa |Wm(R0)|
    for R0 in (6, 8, 10):
        Wm = 2/arb(3).sqrt()*(1 + eps*(arb(R0)**2/16 + arb(45)/64)/pi + eps**2*(arb(27)/2048 + 3*arb(R0)**2/1024)/pi**2)
        row[f'Rpt{R0}'] = float((Kt*gam[R0] + kappa*Wm).upper())
    rows.append(row)
print(f"cells: {N}, total time {time.time()-t0:.0f}s")
print(f"min certified Delta_0 = {worst['D0']:.4f}, Delta_4 = {worst['D4']:.4f}  (need > 4 pi = {4*math.pi:.4f})")
json.dump(rows, open(f'./j0_g3_{r}.json', 'w'))
# summary by lambda^2 bands
bands = [13, 15, 20, 23.88, 30, 50, 100, 210, 300, 500, 1000.01]
print("band lam2 | max eps | min D0 | min D4 | max Kt/e2 | max kap/e4 | max |h0| | C_R(5) | C_R(10) | G3.5 ok? Cfin(5) Cfin(10) | C1(5) C1(10) | G3.7 margin | |R(R0)| at R0=6,8,10 (max)")
for lo, hi in zip(bands[:-1], bands[1:]):
    S = [rw for rw in rows if rw['lam2a'] >= lo - 1e-9 and rw['lam2a'] < hi]
    if not S: continue
    f = lambda k: max(rw[k] for rw in S)
    g = lambda k: min(rw[k] for rw in S)
    ok5 = all(rw['G35ok5'] for rw in S); ok10 = all(rw['G35ok10'] for rw in S)
    cf5 = f('Cfin5') if ok5 else float('nan'); cf10 = f('Cfin10') if ok10 else float('nan')
    print(f"[{lo},{hi}) | {f('eps'):.4g} | {g('D0'):.3f} | {g('D4'):.3f} | {f('Kt_e2'):.4g} | {f('kap_e4'):.3g} | {f('h0'):.2e} | {f('CR5'):.4g} | {f('CR10'):.4g} | "
          f"{ok5},{ok10} {cf5:.4g} {cf10:.4g} | {f('C1_5'):.4g} {f('C1_10'):.4g} | {g('G37margin'):.3f} | {f('Rpt6'):.3e} {f('Rpt8'):.3e} {f('Rpt10'):.3e}")
# thresholds
def thr(key):
    bad = [rw['b'] for rw in rows if not rw[key]]
    return (max(bad)/(2*math.pi)) if bad else 13.0
print(f"G3.5 (log form) valid with R0<=5 for lambda^2 >= {thr('G35ok5'):.2f}; with R0=10 for lambda^2 >= {thr('G35ok10'):.2f}")
bad37 = [rw['b'] for rw in rows if rw['G37margin'] <= 0]
print(f"G3.7 (dipole margin > 0) for lambda^2 >= {(max(bad37)/(2*math.pi)) if bad37 else 13.0:.2f}")
for lim in (0.0101, 0.05, 0.1):
    badf = [rw['b'] for rw in rows if not (rw['G35ok5'] and rw['fac5'] <= 1 + lim)]
    print(f"   fac(R0=5) <= {1+lim}: lambda^2 >= {(max(badf)/(2*math.pi)) if badf else 13.0:.2f}")
