# pg3_const.py -- RIGOROUS (arb) constants of Theorem G3^(1) (formal_partner_G3.md, sec. 2-4).
#   Wc(z) := sqrt(d) W^(d)(z) = (1/2)[M(s)/gamma_1(s) + M(1-s)/gamma_1(1-s)],  M(s) = int_0^lam psi_1 x^{s-1} dx,
#   Wc = Wm(z,eps) + R(z),  Wm = W0 (1 + eps w1(z)) / N1,  w1 = (z^2/16 - 3/32)/pi,  N1 = sqrt(1 + eps^2 15/(512 pi^2)),
#   |R(z)| <= kappa sup|Wm| + (N(u) + t_l)/c_1 * Gamma_1(R0),   Gamma_1(R0) = sup_{-1/2<=Re s<=3/2, |Im s|<=R0} 1/|gamma_1(s)|.
# Usage: python3 pg3_const.py         -> Gamma_1, theorem constants (eps<=1e-3, Delta_1>=19.49) and per-cell constants on [13,1000]
import sys, json, math
import sympy as sp
from flint import arb, acb, ctx
ctx.prec = 200
pi = arb.pi(); sq2 = arb(2).sqrt(); sq3 = arb(3).sqrt()
def A(v, rad=1e-45): return arb(sp.N(v, 60).__str__()) + arb(0, rad)
# exact data from pg3_quasi.py
E0 = 6*pi; E1 = arb(-7)/4; RHO = 5*arb(471).sqrt()/(32*pi); N1SQ = arb(15)/(512*pi**2)
W0 = arb(2)**(arb(1)/4)*pi.sqrt()
x = sp.symbols('x'); spi = sp.pi
phi1 = 2*2**sp.Rational(1, 4)*sp.sqrt(spi)*x
p1 = -2**sp.Rational(1, 4)*x*(16*spi**2*x**4 - 40*spi*x**2 + 15)/(32*sp.sqrt(spi))
C0 = [abs(A(c)) for c in sp.Poly(sp.expand(phi1), x).all_coeffs()[::-1]]
C1 = [abs(A(c)) for c in sp.Poly(sp.expand(p1), x).all_coeffs()[::-1]]
def gauss_tail(m, beta, lam):         # int_lam^oo x^m e^{-beta x^2} dx <= lam^{m-1} e^{-beta lam^2}/(2 beta - (m-1)/lam^2)
    den = 2*beta - arb(m-1)/lam**2; assert den > 0
    return lam**(m-1)*(-beta*lam**2).exp()/den
def tails(eps, lam):
    L = max(len(C0), len(C1))
    c = [(C0[k] if k < len(C0) else arb(0)) + abs(eps)*(C1[k] if k < len(C1) else arb(0)) for k in range(L)]
    tl = sum(c[k]*gauss_tail(k+1, pi, lam)/lam.sqrt() for k in range(L))          # int_lam^oo |Psi| x^{1/2}  (x^{k+1/2} <= x^{k+1}/lam^{1/2})
    Q2 = [arb(0)]*(2*L)
    for i in range(L):
        for j in range(L): Q2[i+j] += c[i]*c[j]
    tau = 2*sum(Q2[k]*gauss_tail(k, 2*pi, lam) for k in range(2*L))               # int_{|x|>lam} Psi^2
    return tl, tau
def min_arb(a, b): return a if a.upper() < b.upper() else b
def Nodd(a, b, q, eps):
    """Lemma G3.2^(1): |int_0^lam u x^{s-1} dx| <= N for odd real u in C^2[-lam,lam], -1/2 <= Re s <= 3/2, any Im s;
       a >= ||u||, b >= ||A u||, q >= q[u] (norms on (-lam,lam))."""
    U1 = (q/(2*(1-eps))).sqrt()                                        # ||u'||_(0,1)
    Vu01 = min_arb(4*pi**2*a/sq2, (b + 2*pi*a)/sq2)                    # ||V u||_(0,1)
    U2 = (b/sq2 + Vu01 + 2*eps*U1)/(1-eps)                             # ||u''||_(0,1)
    return 2*U1 + sq3*U2 + (b + 2*pi*a)/(8*pi**2)
def constants(eps, Delta, lam):
    """eps: upper bound of eps; Delta: lower bound of the odd gap Delta_1; lam: lower bound of lambda."""
    e2 = eps**2; Dp = Delta                       # |E_m - (E0 + eps E1)| >= Delta + eps|E1| >= Delta  (E1 < 0, E_m >= E_3 > E0)
    a = e2*RHO/Dp; b = (1 + E0/Dp)*e2*RHO; q = a*b
    Nu = Nodd(a, b, q, eps)
    tl, tau = tails(eps, lam)
    N1 = (1 + e2*N1SQ).sqrt()
    c1 = (1 - tau - a**2).sqrt()                  # c_1^2 = N1^2 - tau - ||u||^2 >= 1 - tau - a^2
    assert c1 > eps*N1SQ.sqrt()                   # => c_1 > 0 under <psi_1,phi_1> > 0
    kappa = 1/c1 - 1                              # N1/c1 - 1 <= 1/sqrt(1 - tau - a^2) - 1  (N/sqrt(N^2-t) decreasing in N)
    return dict(a=a, b=b, q=q, Nu=Nu, tl=tl, tau=tau, c1=c1, kappa=kappa, N1=N1, K=(Nu + tl)/c1)
def Wm_sup(R0, eps):
    Rz2 = arb(R0)**2 + 1
    return W0*(1 + eps*(Rz2/16 + arb(3)/32)/pi)
def Wm_inf(eps):          # Re z^2 >= -1 on |Im z| <= 1  =>  Re(1 + eps w1) >= 1 - 5 eps/(32 pi);  N1 <= sqrt(1+eps^2 N1SQ)
    return W0*(1 - 5*eps/(32*pi))/(1 + eps**2*N1SQ).sqrt()
# ---------- Gamma_1(R0): sup of 1/|gamma_1| on the boundary of Rect(R0) (maximum principle, 1/gamma_1 entire) ----------
def inv_g1(s): return (acb(pi)**((s+1)/2))*(((s+1)/2).rgamma())
def seg_sup(f, a, b, n0=64, tol=1.002):
    best_low = arb(0); out = arb(0); stack = [(arb(k)/n0, arb(k+1)/n0) for k in range(n0)]
    while stack:
        t0, t1 = stack.pop(); tm = (t0 + t1)/2; r = (t1 - t0)/2
        c = a + (b - a)*acb(tm); rad = float(((b - a)*acb(r)).abs_upper())*1.0000001
        ball = acb(arb(c.real.mid(), rad), arb(c.imag.mid(), rad))
        v = abs(f(ball)); lowv = abs(f(acb(c.real.mid(), c.imag.mid()))).lower()
        if lowv > best_low: best_low = lowv
        if v.upper() <= best_low*tol + arb('1e-30') or r < arb('1e-7'):
            if v.upper() > out: out = arb(v.upper())
        else: stack += [(t0, tm), (tm, t1)]
    return out, best_low
def Gamma1(R0):
    R0 = arb(R0); h = arb(1)/2; th = arb(3)/2
    segs = [(acb(-h, -R0), acb(-h, R0)), (acb(th, -R0), acb(th, R0)), (acb(-h, R0), acb(th, R0)), (acb(-h, -R0), acb(th, -R0))]
    up = arb(0); lo = arb(0)
    for a, b in segs:
        u, l = seg_sup(inv_g1, a, b)
        if u > up: up = u
        if l > lo: lo = l
    return up, lo
def CR(R0, eps, Delta, lam, G1):
    k = constants(eps, Delta, lam)
    return (k['K']*G1 + k['kappa']*Wm_sup(R0, eps))/eps**2, k
if __name__ == '__main__':
    GG = {}
    for R0 in (2, 4, 6):
        up, lo = Gamma1(R0); GG[R0] = up
        print(f"Gamma_1(R0={R0}) <= {up.upper().str(6)}  (attained >= {lo.str(6)})", flush=True)
    print("pointwise 1/|gamma_1(1/2 + i t)|, t = 0,2,4,6:", [abs(inv_g1(acb(0.5, t))).str(5) for t in (0, 2, 4, 6)])
    # theorem regime eps <= 1e-3: Lemma A.4 Delta_1 >= 8 pi - 178.4 eps^{1/2}
    eps0 = arb('1e-3'); D_A4 = 8*pi - (4*14*pi + pi**2/4)*eps0.sqrt(); lam = (1/eps0).sqrt()
    print(f"\nTHEOREM regime eps <= 1e-3: Delta_1 >= {D_A4.lower().str(6)} (Lemma A.4)")
    C, k = CR(6, eps0, arb(D_A4.lower()), lam, GG[6])
    print(f"  ||u||/eps^2 <= {(k['a']/eps0**2).upper().str(5)}, ||Au||/eps^2 <= {(k['b']/eps0**2).upper().str(5)}, N(u)/eps^2 <= {(k['Nu']/eps0**2).upper().str(5)},"
          f" t_l <= {k['tl'].upper().str(3)}, tau <= {k['tau'].upper().str(3)}, kappa/eps^4 <= {(k['kappa']/eps0**4).upper().str(4)}")
    for R0 in (2, 4, 6):
        C, _ = CR(R0, eps0, arb(D_A4.lower()), lam, GG[R0]); print(f"  R0={R0}: C_R <= {C.upper().str(6)}")
    # per-cell on [13, 1000] with the certified gap (pg3_gap.json)
    cells = json.load(open('./pg3_gap.json'))
    rows = []
    for cl in cells:
        a, b = cl['a'], cl['b']
        if b < 2*math.pi*13: continue
        eps = 2*pi/arb(max(a, 2*math.pi*13)) if a >= 2*math.pi*13 else arb(1)/13
        lam = (arb(max(a, 2*math.pi*13))/(2*pi)).sqrt() if a >= 2*math.pi*13 else arb(13).sqrt()
        row = dict(lam2a=max(a, 2*math.pi*13)/(2*math.pi), lam2b=b/(2*math.pi), eps=float(eps.upper()), D1=cl['D1'])
        for R0 in (2, 4, 6):
            C, k = CR(R0, eps, arb(cl['D1']), lam, GG[R0])
            row[f'CR{R0}'] = float(C.upper()); row[f'mW'] = float(Wm_inf(eps).lower())
        row['Nu_e2'] = float((k['Nu']/eps**2).upper()); row['kap_e4'] = float((k['kappa']/eps**4).upper()); row['tl'] = float(k['tl'].upper())
        rows.append(row)
    json.dump(dict(rows=rows, Gamma1={R0: float(GG[R0].upper()) for R0 in GG}, CRthm={}), open('./pg3_const.json', 'w'))
    bands = [13, 15, 20, 30, 50, 100, 300, 1000.01]
    print("\nband lam^2 | max eps | min Delta_1 | N(u)/eps^2 | kappa/eps^4 | t_l | C_R(2) | C_R(4) | C_R(6)")
    for lo, hi in zip(bands[:-1], bands[1:]):
        S = [r for r in rows if r['lam2b'] > lo and r['lam2a'] < hi]
        f = lambda key: max(r[key] for r in S)
        print(f"[{lo},{hi}) | {f('eps'):.4g} | {min(r['D1'] for r in S):.3f} | {f('Nu_e2'):.4g} | {f('kap_e4'):.3g} | {f('tl'):.2e} | {f('CR2'):.5g} | {f('CR4'):.5g} | {f('CR6'):.5g}")
