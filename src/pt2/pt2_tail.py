# pt2_tail.py -- Lemma T^(1) (asymptotic tail) for the partner mode n = 1: copy of cov_tail.py (formal_cover.md, Lemma T) with
#  n = 1 data from pt2_core (C[1], K2K3[1], pt2_outer_consts, pt2_junction_1.pkl), h = 3/2, Theorem E^(1) (K_E = 5650, c >= 300),
#  the Stirling remainder eG of the gauge g (pt2_lib) at the junction, and no real ray.  (formal_partner2.md, section 4)
# Original header of cov_tail.py:
# cov_tail.py -- Lemma T (asymptotic tail): explicit bound E_n(c) <= B_n(c) for ALL c >= C2 (formal_cover.md, section 4).
#  Every term of B_n is written as  kappa * (C2/c)^alpha * (ln c/ln C2)^beta * D(c)/D(C2)  with alpha > 0, beta >= 0,
#  alpha ln C2 >= beta and D decreasing; hence each term is <= its value at C2 for all c >= C2 (checked below).
#  Rigorous: arb ball arithmetic for all numbers at c = C2; the decreasing factors D are evaluated at C2.
#  usage: python cov_tail.py C2  [writes cov_tail.log]
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, ctx
import pt2_core
from pt2_lib import eG
import r12_chain as R
from r12_chain import C
from r12_common import MidMu
from cov_core import mcfix
load_outc = pt2_core.CC.load_outc
ctx.prec = 160
C2 = arb(sys.argv[1]) if len(sys.argv) > 1 else arb(10)**20
L2 = C2.log(); nu2 = 1/C2
PI = arb.pi()
def up(x): return arb(x.upper())
TERMS = []
def term(name, val, alpha, beta):
    assert alpha > 0 and beta >= 0 and alpha*float(L2.lower()) >= beta, (name, alpha, beta)
    TERMS.append((name, up(val), alpha, beta)); return up(val)

def run(n, R0, Mout):
    TERMS.clear()
    h = arb(2*n + 1)/2; X0 = 2*n + 1; p = 8 + h
    mc = mcfix(C[n]['mid'][0.5], 0.5); Ms = arb(mc['M']); G = arb(mc['G']); A = arb(mc['A']); B = arb(mc['B']); Cc = arb(mc['Cc'])
    assert n == 1
    KE = arb(5650)                                  # Theorem E^(1): |dX| <= KE c^-8 (c >= 300)
    oc = load_outc(0.35)[n]
    J = pickle.load(open('./pt2_junction_1.pkl', 'rb'))
    f = J['coef']; TJ = arb(J['T'])
    f0 = [arb(f[0][b]) for b in range(len(f[0]))]                                   # a = 0 column
    Phi1 = sum((arb(f[a][b]) for a in range(1, len(f)) for b in range(1, len(f[0]))), arb(0))
    Phi2 = sum((arb(f[a][0]) for a in range(2, len(f))), arb(0))
    c = C2; L = L2; nu = nu2
    RJ = 2*(2*c*L).sqrt(); rho1 = 1 + arb(6.5)/RJ; Rb = RJ*rho1; pb = Rb/c
    gam = 1 - A*pb**2                                           # gamma(c) >= gam for c >= C2
    th = Ms*pb**8 + G*KE*c**-8/R0; db = th/(1 - th)
    Nb = RJ/2 + arb(1.25)
    Mo = arb(Mout)
    out = {}
    # ---------- outer chain from the junction (k_s = N): T+ = 0, sums, tail lemma
    zmin = RJ*(1 - 100/(8*L)).sqrt()                            # Re s_{N+1} >= sqrt(R_J^2 - 100 c)
    Xu = arb(X0)
    vt = Xu*c/RJ**2
    ell = (-oc['kap0']*zmin/c*(1 - vt) + nu*oc['kap1']/2 + 1/(2*RJ**2*(1 - 1/RJ)) + nu**2/3*arb(1.3)/(1 - arb(0.35)**2)**1.5
           + (8*oc['K1']/3 + 16*oc['K3'])/(RJ - 2)**3 + 8*oc['K2']/(RJ - 2)**2 + 16*Mo/RJ**4/(1 - 16*Mo/RJ**4))
    assert ell < 0 and vt < 1, 'T+ = 0 fails'       # c*ell = -kap0 zmin(1-vt) + O(1/L): stays negative for c >= C2
    Dp = 16*Mo/(1 - 16*Mo/RJ**4)
    Ust = 4*Mo/c**4*arb(1.0001)                                  # U* <= 2 d_J/(1 - mbar) <= 4 d_J, d_J <= M/c^4 (|s_{J+1}| >= 2c)
    W0 = term('W0 (outer, U_N^out numerator)', Dp*(1/RJ**4 + 1/(6*zmin**3)), 1.5, 0) + term('U* ', Ust, 4, 0)
    Sout = term('S_out', Dp*((1/(2*RJ**2) + 1/(6*zmin**3))/2 + (1 + 0.5/RJ)/(2*RJ**3)), 1, 0) + term('(J-N) U*', Ust*(c + 10), 3, 0)
    assert Sout < 0.5
    # tail lemma (r12_chain.outer_chain) at Re w = t >= 1 + nu, |Im w| <= xi = 5/sqrt(c):  mbar decreasing in c
    t_ = 1 + nu; xi = 5/c.sqrt(); slJ = 2*c; K2a, K3a = R.K2K3[n]
    zb = 1/(t_ + (1 + t_*t_ - xi*xi).sqrt()); tm = t_ - nu
    a1 = (1 + Xu)/(4*(tm*tm + 0.75).sqrt()) + 1/(4*tm) + (tm*tm + 0.25).sqrt()/(2*(tm*tm + 0.75))
    lnmb = 1/(slJ - 1) + 2*zb.log() + 2*nu*a1 + nu**2/3 + 2*nu*K2a/(t_ - nu) + 2*nu**2*K3a/(t_ - nu)**4
    mbar = up(lnmb.exp()*(1 + 16*Mo/slJ**4*2))
    assert mbar < 0.18
    Dt = 16*Mo*arb(1.0001)*(1/(16*c**4) + 1/(48*c**3))
    Ltail = term('L_tail', Dt/(1 - mbar - mbar*Ust)/(1 - Ust), 3, 0)
    Uout = W0/(1 - Sout)
    Lout = Sout/(1 - 2*Sout) + Ltail
    # ---------- junction
    xN = Rb/(arb(0.6)*c); yN = 20/RJ
    phib = sum((f0[b]*yN**b for b in range(2, len(f0))), arb(0)) + Phi1*20/(arb(0.6)*c) + Phi2*xN**2 + 2*TJ*(xN**2 + yN**2)
    Lam = L + 7
    eGJ = eG(RJ/2)                                  # Stirling remainder of the gauge, |s_N|, |s_N+1| >= R_J/2
    dD = term('dD = 2 sup phi2 + dX terms + 2 eG', 2*phib + 2*KE*c**-8*Lam + 2*eGJ, 1, 1)
    UN = dD.exp()*(Uout + dD)
    # ---------- spread |D(s_N) - D(40)|
    sp_inf = sum((f0[b]*40/(arb(2)**b*(b - 1)) for b in range(2, len(f0))), arb(0)) + 2*TJ*10 + eG(40) + eGJ
    arc = term('spread: arc', Rb*(PI/2 + arb(0.01))*phib, 0.5, 1.5)
    rad = term('spread: radial c-dependent', Phi1*20/(arb(0.6)*c)*Rb + (Phi2 + 2*TJ)*Rb**3/(3*arb(0.36)*c**2), 0.5, 1.5)
    dxs = term('spread: dX terms', 2*KE*c**-8*Lam, 8, 1)
    spread = sp_inf + arc + rad + dxs
    # ---------- middle chain, complex rays sigma in [R0, 10 sqrt c]
    K0c = X0/(2*arb(R0)) + B*(PI/(4*R0) + arb(1)/(4*R0**2))
    epsK = Nb*db + nu*(A*pb**2*10*c.sqrt() + Cc)*Nb
    eK = (K0c + epsK).exp()
    epsT = (2*(h/(2*c)).sqrt() + nu).exp()
    Ih = PI.sqrt()*((h - 1)/2).gamma()/(2*(h/2).gamma()) if n in (1, 4) else None
    if n in (1, 4):
        Z4 = arb(R0)**-h + Ih*arb(R0)**(1 - h)/2
        Z = (h/2).exp()*epsT*Z4                                   # decreasing in c
        Zc = Z; zpow = 0
    else:
        Tt = (c/(4*gam)).sqrt() + 1
        Z = arb(0.25).exp()*epsT*(arb(0.8165) + (2*Tt + 1.5).sqrt())   # = c^(1/4) x decreasing
        zpow = 0.25
    br = 2**(p/2 - 1)*(2**(p - 1)*(2**p*((p + 1)/2).gamma()*gam**(-(p + 1)/2)/2 + 2**p*(p/(2*arb(math.e)*gam))**(p/2)*c**-0.5
                                     + arb(1.5)**p*(c**(-(p + 1)/2) + (PI/gam).sqrt()/2*c**(-p/2)))
                        + arb(100)**(p/2)*(c**-0.5 + (PI/gam).sqrt()/2))
    A1a = (Ms*(1 + arb(2)/R0)**8*br*c**((p + 1)/2 - 8) + G*KE*c**-8/R0*Nb*Rb**h)/(1 - th)
    exp_main = float(((p + 1)/2 - 8).mid())
    ZA = term('Z_* A1a', Z*A1a, -(exp_main + zpow), 0)
    A1b = term('A1b = N^2 dbar', Nb**2*db, 3, 5)
    # e^{F(N)} Z_*:  R(N)^h e^{-gam nu N^2},  nu N^2 >= 2L - sigma^2/(4c); max over sigma at the endpoints (log-convexity)
    if n in (1, 4):
        m1 = (arb(R0)**2/(4*c)).exp()*Z4
        s10 = 10*c.sqrt(); m2 = (25*gam).exp()*(s10**-h + Ih*s10**(1 - h)/2)      # both decreasing in c
        mx = m1 if m1 > m2 else m2
        out['max_end'] = 'R0' if m1 > m2 else '10 sqrt c'
        FZ = Rb**h*c**(-2*gam)*(h/2).exp()*epsT*mx
        a_fz = 2*float(gam.lower()) - float(h.mid())/2; b_fz = float(h.mid())/2
    else:
        FZ = Rb**h*c**(-2*gam)*(25*gam).exp()*Z
        a_fz = 2*float(gam.lower()) - 0.25 - 0.25; b_fz = 0.25
    UNt = term('U_N (e^{F(N)} Z_* + N)', UN*(FZ + Nb), min(1 + a_fz, 0.5), max(1 + b_fz, 1.5))
    S = eK*(ZA + A1b + UNt)
    assert S < 0.5
    Lmid = S/(1 - 2*S)
    Ec = Lmid + Lout + spread
    out['complex'] = dict(E=up(Ec), Lmid=up(Lmid), Lout=up(Lout), spread=up(spread), sp_inf=up(sp_inf), S=up(S), eK=up(eK))
    out['terms'] = list(TERMS)
    return out

if __name__ == '__main__':
    log = open('./pt2_tail.log', 'a')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    P(f"# Lemma T at C2 = {float(C2.mid()):.3g} (ln C2 = {float(L2.mid()):.2f})")
    for n, R0, Mout in ((1, 6, 18.39), (1, 8, 18.39)):
        o = run(n, R0, Mout)
        P(f"n={n} R0={R0} Mout={Mout}: complex rays E <= {float(o['complex']['E'].upper()):.4g}  "
          f"(Lmid {float(o['complex']['Lmid'].upper()):.3g}, Lout {float(o['complex']['Lout'].upper()):.3g}, spread {float(o['complex']['spread'].upper()):.4g} "
          f"[c-independent part {float(o['complex']['sp_inf'].upper()):.4g}], S {float(o['complex']['S'].upper()):.3g}, e^K {float(o['complex']['eK'].upper()):.3g}); max over sigma at {o['max_end']}")
        for (nm, v, a, b) in o['terms']:
            P(f"     term {nm:38s} <= {float(v.upper()):.3e}   ~ c^-{a:.3g} (ln c)^{b:.3g}")
