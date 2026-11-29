# g3_const.py -- RIGOROUS (arb) constants of Theorem G3 (formal_G3.md, sections 2-4).
#   W(z) = P_dip(z) + Wm(z,eps) + R(z),  P_dip = -h(0)/(2(1/4+z^2)),
#   |R(z)| <= K_tot * Gamma_g(R0) + kappa * sup|Wm|      (z in {|Re z|<=R0, |Im z|<=1}),
#   K_tot = sup_{-1/2<=Re s<=3/2} |M(rho_h)(s) + T(s)|  <= kR * eps^2  (graph-norm Mellin functional, Lemma G3.2).
# Usage: python3 g3_const.py            -> theorem constants (eps <= 1e-3, Delta >= 4 pi, Lemma 4.4)
#        python3 g3_const.py num        -> same bound evaluated with the ACTUAL eps and gap Delta at lam^2 = 13, 20, 30
import sys, sympy as sp
from flint import arb, acb, ctx
ctx.prec = 200
pi = arb.pi(); sq2 = arb(2).sqrt()
def A(v, rad=1e-45):                  # sympy exact -> arb ball
    return arb(sp.N(v, 60).__str__()) + arb(0, rad)
# ---------- exact quasimode data (same as g3_quasi.py) ----------
x = sp.symbols('x'); spi = sp.pi
def phi(n):
    f = sp.hermite(n, sp.sqrt(2*spi)*x)*sp.exp(-spi*x**2)
    return sp.expand(f/sp.sqrt(sp.integrate(sp.expand(f**2), (x, -sp.oo, sp.oo))))
NB = [0, 2, 4, 6, 8]; ph = {n: phi(n) for n in NB}; E0s = {n: 2*spi*(2*n+1) for n in NB}
Bop = lambda f: sp.diff(x**2*sp.diff(f, x), x)
ip = lambda f, g: sp.simplify(sp.integrate(sp.expand(f*g), (x, -sp.oo, sp.oo)))
D = {}
for n in (0, 4):
    Bphi = Bop(ph[n]); E1 = ip(Bphi, ph[n])
    p1 = sp.expand(sum(-ip(Bphi, ph[m])/(E0s[m]-E0s[n])*ph[m] for m in NB if m != n))
    r2 = sp.expand(Bop(p1) - E1*p1)
    poly0 = sp.Poly(sp.expand(sp.simplify(ph[n]*sp.exp(spi*x**2))), x)
    poly1 = sp.Poly(sp.expand(sp.simplify(p1*sp.exp(spi*x**2))), x)
    D[n] = dict(E0=A(E0s[n]), E1=A(E1), rho2=A(sp.sqrt(ip(r2, r2))), n1=A(ip(p1, p1)),
                J0=A(sp.integrate(ph[n], (x, -sp.oo, sp.oo))), J1=A(sp.integrate(p1, (x, -sp.oo, sp.oo))),
                c0=[abs(A(c)) for c in poly0.all_coeffs()[::-1]], c1=[abs(A(c)) for c in poly1.all_coeffs()[::-1]])
def gauss_tail(m, beta, lam):         # int_lam^oo x^m e^{-beta x^2} dx <= lam^{m-1} e^{-beta lam^2}/(2 beta - (m-1)/lam^2)
    den = 2*beta - arb(m-1)/lam**2
    assert den > 0
    return lam**(m-1)*(-beta*lam**2).exp()/den
def tails(n, eps, lam):
    # |Psi_n(x)| <= Q(x) e^{-pi x^2}, Q = sum (|a_k| + eps|b_k|) x^k
    c = [D[n]['c0'][k] + (abs(eps)*D[n]['c1'][k] if k < len(D[n]['c1']) else 0) if k < len(D[n]['c0']) else abs(eps)*D[n]['c1'][k] for k in range(max(len(D[n]['c0']), len(D[n]['c1'])))]
    t = 2*sum(c[k]*gauss_tail(k, pi, lam) for k in range(len(c)))                       # int_{|x|>lam} |Psi|
    tl = sum(c[k]*gauss_tail(k+arb(1)/2, pi, lam) for k in range(len(c))) if False else \
         sum(c[k]*gauss_tail_half(k, lam) for k in range(len(c)))                         # int_lam^oo |Psi| x^{1/2}
    Q2 = [arb(0)]*(2*len(c))
    for i in range(len(c)):
        for j in range(len(c)): Q2[i+j] += c[i]*c[j]
    tau = 2*sum(Q2[k]*gauss_tail(k, 2*pi, lam) for k in range(len(Q2)))                  # int_{|x|>lam} Psi^2
    return t, tl, tau
def gauss_tail_half(k, lam):          # int_lam^oo x^{k+1/2} e^{-pi x^2} <= int x^{k+1} e^{-pi x^2}/lam^{1/2}
    return gauss_tail(k+1, pi, lam)/lam.sqrt()
def e_tail():                         # e_t = int_1^oo |1-2 pi x^2| e^{-pi x^2} x^{1/2} dx  <= 2pi int x^{5/2}e^{-pi x^2} (x>=1)
    return 2*pi*gauss_tail(3, pi, arb(1))   # x^{5/2} <= x^3 on [1,oo)
ET = e_tail()
def Nfun(nu, Au, q, eps):
    # Lemma G3.2: |M(u)(s)| <= N(u) for -1/2 <= Re s <= 3/2, any Im s
    up1 = (q/(2*(1-eps))).sqrt()                                   # ||u'||_(0,1)
    Vu01 = min_arb(4*pi**2*nu/sq2, (Au + 2*pi*nu)/sq2)               # ||V u||_(0,1)
    upp = (Au/sq2 + Vu01 + 2*eps*up1)/(1-eps)                        # ||u''||_(0,1)
    u0 = nu/sq2 + (q/(6*(1-eps))).sqrt()                             # |u(0)|
    Vh = (Au + 2*pi*nu)/sq2                                          # ||V u||_(0,lam)
    return arb(2)/3*upp + u0*(2*pi + ET) + Vh/(4*sq2*pi**2)
def min_arb(a, b): return a if a.upper() < b.upper() else b
def constants(eps, Delta, lam, verbose=True):
    """eps: arb (may be an interval [0,eps0]); Delta: lower bound for the even gap; lam: lower bound for lambda (tails)."""
    G = {}
    for n in (0, 4):
        d = D[n]; Dp = Delta - abs(eps)*abs(d['E1'])                  # gap from E = E0 + eps E1
        e2 = eps**2
        nu_u = e2*d['rho2']/Dp; Au_u = (1 + d['E0']/Dp)*e2*d['rho2']; q_u = Au_u*nu_u
        Nn = (1 + e2*d['n1']).sqrt()
        nu_f = Nn; Au_f = d['E0']*Nn + e2*d['rho2']; q_f = Au_f*nu_f
        t, tl, tau = tails(n, eps, lam)
        G[n] = dict(nu_u=nu_u, Au_u=Au_u, N_u=Nfun(nu_u, Au_u, q_u, eps), N_f=Nfun(nu_f, Au_f, q_f, eps),
                    U=((nu_u**2 + q_u)/2).sqrt(), J=abs(d['J0']) + abs(eps)*abs(d['J1']) + t, t=t, tl=tl, tau=tau,
                    c=(1 - tau - nu_u**2).sqrt(), Nn=Nn, Dp=Dp)
    g0, g4 = G[0], G[4]; cc = g0['c']*g4['c']
    Krho = (g0['J']*g4['N_u'] + g0['U']*(g4['N_f'] + g4['N_u']) + g4['J']*g0['N_u'] + g4['U']*(g0['N_f'] + g0['N_u']))/cc
    T = (g0['t']*(g4['N_f'] + g4['tl']) + g4['t']*(g0['N_f'] + g0['tl']) + g0['J']*g4['tl'] + g4['J']*g0['tl'])/cc
    kappa = 1/((1 - g0['tau'] - g0['nu_u']**2)*(1 - g4['tau'] - g4['nu_u']**2)).sqrt() - 1
    if verbose:
        for n in (0, 4):
            g = G[n]
            print(f"  n={n}: ||u||<={g['nu_u'].upper().str(5)}  ||Au||<={g['Au_u'].upper().str(5)}  N(u)<={g['N_u'].upper().str(5)}  N(f)<={g['N_f'].upper().str(5)}"
                  f"  |U|<={g['U'].upper().str(5)}  |J|<={g['J'].upper().str(6)}  c>={g['c'].lower().str(8)}  tails t,tl,tau<={g['t'].upper().str(3)},{g['tl'].upper().str(3)},{g['tau'].upper().str(3)}")
        print(f"  K_rho <= {Krho.upper().str(6)},  T <= {T.upper().str(3)},  kappa <= {kappa.upper().str(4)}")
    return Krho, T, kappa, G
# ---------- sup of 1/|g| on boundary of Rect(R0) and on the circle |s-1| = 1/4 ----------
def inv_g(s):    # 1/g(s) = pi^{s/2} / ((s-1) Gamma(s/2+1))
    return (acb(pi)**(s/2))*((s/2 + 1).rgamma())/(s - 1)
def seg_sup(a, b, n0=64, tol=1.002):
    # rigorous sup of |inv_g| over the segment [a,b] (acb endpoints) by adaptive balls
    best_low = arb(0); out = arb(0); stack = [(arb(k)/n0, arb(k+1)/n0) for k in range(n0)]
    while stack:
        t0, t1 = stack.pop()
        tm = (t0 + t1)/2; r = (t1 - t0)/2
        c = a + (b - a)*acb(tm); rad = float(((b - a)*acb(r)).abs_upper()) * 1.0000001
        ball = acb(arb(c.real.mid(), rad), arb(c.imag.mid(), rad))
        v = abs(inv_g(ball)); lowv = abs(inv_g(acb(c.real.mid(), c.imag.mid()))).lower()
        if lowv > best_low: best_low = lowv
        if v.upper() <= best_low*tol + arb('1e-30') or r < arb('1e-7'):
            if v.upper() > out: out = arb(v.upper())
        else:
            stack += [(t0, tm), (tm, t1)]
    return out, best_low
def circ_sup(r=arb(1)/2, n0=256):
    out = arb(0); low = arb(0)
    for k in range(n0):
        a0 = 2*pi*k/n0; a1 = 2*pi*(k+1)/n0; ph = (a0 + a1)/2
        c = 1 + acb(r)*acb(0, ph).exp(); rad = float((r*(a1 - a0)/2).upper())*1.01 + 1e-30
        ball = acb(arb(c.real.mid(), rad), arb(c.imag.mid(), rad))
        v = abs(inv_g(ball)).upper(); out = max(out, arb(v)) if v > out else out
        low = max(low, abs(inv_g(acb(c.real.mid(), c.imag.mid()))).lower())
    return out, low
def Gamma_g(R0):
    R0 = arb(R0); h = arb(1)/2; th = arb(3)/2
    segs = [(acb(-h, -R0), acb(-h, R0)), (acb(th, -R0), acb(th, R0)), (acb(-h, R0), acb(th, R0)), (acb(-h, -R0), acb(th, -R0))]
    up = arb(0); lo = arb(0)
    for a, b in segs:
        u, l = seg_sup(a, b, n0=max(64, int(8*float(R0.mid())))); up = max(up, u) if u > up else up; lo = max(lo, l) if l > lo else lo
    cu, cl = circ_sup()
    return (up if up > cu else cu), (lo if lo > cl else cl), cu
if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'thm'
    print(f"e_t <= {ET.upper().str(5)}")
    print("Gamma_g(R0) = max( sup_{boundary Rect(R0)} 1/|g| , sup_{|s-1|=1/2} 1/|g| ):")
    GG = {}
    for R0 in (1, 2, 5, 10, 20):
        up, lo, cu = Gamma_g(R0); GG[R0] = up
        print(f"  R0={R0:>3}: Gamma_g <= {up.upper().str(6)}   (attained >= {lo.str(6)});  circle part <= {cu.upper().str(5)}", flush=True)
    if mode == 'thm':
        eps0 = arb('1e-3'); eps = eps0; lam = (1/eps0).sqrt()   # all bounds below are nondecreasing in eps (K/eps^2 too), so eps = eps0 covers [0, eps0]
        print(f"\nTHEOREM constants: eps in [0, 1e-3] (lambda^2 >= 1000), Delta >= 4 pi (Lemma 4.4):")
        Krho, T, kappa, G = constants(eps, 4*pi, lam)
        kR = (Krho + T)/eps0**2
        print(f"  => K_tot/eps^2 <= {((Krho).upper()/eps0**2).str(6)} (+ T/eps0^2 <= {(T.upper()/eps0**2).str(3)}),   kappa/eps^4 <= {(kappa.upper()/eps0**4).str(4)}")
        for R0 in (1, 2, 5, 10, 20):
            Rz2 = arb(R0)**2 + 1; w1 = Rz2/16 + arb(45)/64; q2 = arb(27)/2048 + 3*Rz2/1024
            Wsup = 2/arb(3).sqrt()*(1 + eps0*w1/pi + eps0**2*q2/pi**2)
            CR = (Krho + T)/eps0**2*GG[R0] + kappa/eps0**2*Wsup
            print(f"  R0={R0:>3}: |R(z)| <= C_R eps^2 with C_R <= {CR.upper().str(6)}", flush=True)
    else:
        sys.path.insert(0, '.'); from thm_prolate import Prolate
        import mpmath as mp
        for lam2 in (13, 20, 30):
            P = Prolate(lam2, dps=40)
            E0v = {0: 2*mp.pi, 2: 18*mp.pi}
            Dn = {j: min(abs(P.E(i) - E0v[j]) for i in range(8) if i != j//1 and not (i == j//1)) for j in (0, 2)}
            Dact = min(min(abs(P.E(i) - E0v[0]) for i in range(1, 8)), min(abs(P.E(i) - E0v[2]) for i in range(8) if i != 2))
            eps = arb(1)/lam2; lam = arb(lam2).sqrt()
            print(f"\nlam^2={lam2}: eps={float(1/lam2):.5f}, actual gap Delta = {mp.nstr(Dact, 6)} (vs 4pi = 12.566, 8pi = 25.13)")
            Krho, T, kappa, G = constants(eps, arb(mp.nstr(Dact, 15)) - arb('1e-10'), lam)
            print(f"  K_tot/eps^2 <= {((Krho + T)/eps**2).upper().str(6)},   kappa <= {kappa.upper().str(4)}")
