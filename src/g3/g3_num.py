# g3_num.py -- numerical verification of Theorem G3 (formal_G3.md section 6) at lambda^2 = 13, 20, 30.
#   R_act(z) = W(z) - P_dip(z) - Wm(z,eps)   vs  eps^2 and vs the pointwise bound 1/2 K_tot (gam(s)+gam(1-s)) + kappa |Wm|
#   ln W - pred  vs  -45/(64 pi lambda^2)
#   plus: graph-norm data of u_n = Psi_n - c_n psi_n and the Mellin functional bound N(u) (Lemma G3.2), and the dipole at lambda^2 = 3, 5.
import sys, math, cmath
sys.path.insert(0, '.'); sys.path.insert(0, '.')
from flam2 import FL2
from tableD import Wz, S, S1
from thm_prolate import Prolate
import mpmath as mp
KT = {13: 90.4286, 20: 85.5210, 30: 82.7246}        # K_tot/eps^2 with the actual gap (g3_const.py num)
KAP = {13: 2.172e-6, 20: 3.588e-7, 30: 6.767e-8}
def Wm(z, e):
    w1 = z*z/16 - 45/64; q2 = 27/2048 - 3*z*z/1024
    a0 = 3/(512*math.pi**2); a4 = 213/(512*math.pi**2)
    return 2/math.sqrt(3)*(1 + e*w1/math.pi + e*e*q2/math.pi**2)/math.sqrt((1 + e*e*a0)*(1 + e*e*a4))
def invg(s):
    s = mp.mpc(s); return abs(mp.power(mp.pi, s/2)*mp.rgamma(s/2+1)/(s-1))
def gam(s):          # pointwise gamma(s'): 1/|g| outside |s-1|<1/2, circle max inside
    if abs(s-1) >= 0.5: return float(invg(s))
    return 5.4418
mode = sys.argv[1] if len(sys.argv) > 1 else 'main'
if mode == 'main':
    pts = [complex(a, b) for a in (0, 1, 2, 3.5, 5) for b in (0, 0.5, 1) if (a, b) != (0, 0.5)] + [complex(0, 0.5001), complex(0, 0.25), complex(0, 0.75), complex(0.25, 0.5), complex(0.1, 0.45), complex(10, 1), complex(10, 0)]
    c45 = -45/(64*math.pi)
    for lam2 in (13, 20, 30):
        f = FL2(lam2); e = 1/lam2; E = 4*math.pi*lam2
        print(f"\nlam^2={lam2}, eps={e:.5f}; -45/(64 pi) = {c45:.6f}")
        print("   z            |R_act|/eps^2   bound/eps^2   lam^2(lnW-pred)   lam^4(lnW-pred+45/(64 pi lam^2))   lam^2(ln W - ln Wm)")
        worst = 0
        for z in pts:
            W = Wz(f, z); wm = Wm(z, e); R = W - wm                       # |P_dip| < 1e-50 here
            s = 0.5 + 1j*z
            bnd = 0.5*KT[lam2]*(gam(s) + gam(1-s)) + KAP[lam2]*abs(wm)/e**2
            xc = z/E; pred = math.log(2/math.sqrt(3)) + math.pi*lam2*S(xc) + S1(xc)
            d = cmath.log(W) - pred
            worst = max(worst, abs(R)/e**2/bnd)
            print(f"   {z!s:<14} {abs(R)/e**2:10.4f}   {bnd:10.2f}     {d.real*lam2:+.5f}{d.imag*lam2:+.5f}i    {(d.real*lam2 - c45)*lam2:+.4f}{d.imag*lam2**2:+.4f}i      {(cmath.log(W)-cmath.log(wm)).real*lam2:+.2e}", flush=True)
        print(f"   max (|R_act| / bound) = {worst:.4f}")
elif mode == 'graph':
    # actual ||u_n||, Mellin functional values vs N(u) (Lemma G3.2), at lambda^2 = 13
    import sympy as sp
    x = sp.symbols('x'); spi = sp.pi
    exec(open('./g3_quasi.py').read().split('# main term')[0].replace('print(', 'pass; (lambda *a, **k: None)('))
    for lam2 in (13, 20):
        P = Prolate(lam2, dps=40); lam = mp.sqrt(lam2); e = mp.mpf(1)/lam2
        for n, j in ((0, 0), (4, 2)):
            Psi = sp.lambdify(x, out[n]['Psi'].subs(sp.Symbol('epsilon'), sp.Rational(1, lam2)), 'mpmath')
            cn = 2*mp.quad(lambda t: Psi(t)*P.psi(j, t), [0, 1, 2, lam])
            u2 = 2*mp.quad(lambda t: (Psi(t) - cn*P.psi(j, t))**2, [0, 1, 2, lam])
            rho2 = float(sp.N(out[n]['rho2'])); Dact = min(abs(P.E(i) - (2*mp.pi*(2*n+1))) for i in range(8) if i != j)
            print(f"lam^2={lam2} n={n}: c_n = {mp.nstr(cn, 12)},  ||u_n|| = {mp.nstr(mp.sqrt(u2), 6)},  bound eps^2 rho2/Delta = {mp.nstr(e**2*rho2/Dact, 6)}", flush=True)
            # Mellin functional M(u)(s) = int_0^lam u x^{s-1} - u(0) E(s),  E(s) = (1/2) pi^{-s/2} Gamma(s/2) (1-s)
            co = sp.Poly(sp.expand(sp.simplify(out[n]['Psi'].subs(sp.Symbol('epsilon'), sp.Rational(1, lam2))*sp.exp(spi*x**2))), x)
            cof = [(k[0], mp.mpf(sp.N(v, 40))) for k, v in co.terms()]
            def MPsi(s): return sum(v*mp.mpf(1)/2*mp.power(mp.pi, -(s+k)/2)*mp.gamma((s+k)/2) for k, v in cof) - mp.quad(lambda t: Psi(t)*t**(s-1), [lam, lam+3, mp.inf])
            u0 = Psi(0) - cn*P.psi(j, 0)
            for s in (mp.mpc(-0.5, 3), mp.mpc(-0.25, 0), mp.mpc(1.5, 7), mp.mpc(0.5, 2)):
                Es = mp.mpf(1)/2*mp.power(mp.pi, -s/2)*mp.gamma(s/2)*(1-s)
                Mu = MPsi(s) - cn*P.mellin(j, s) - u0*Es
                print(f"     s={mp.nstr(s, 3)}: |M(u_n)(s)| = {mp.nstr(abs(Mu), 5)}", flush=True)
elif mode == 'dipole':
    for lam2 in (3, 5):
        P = Prolate(lam2, dps=60); h0 = P.I(0)*P.psi(2, 0) - P.I(2)*P.psi(0, 0)
        f = FL2(lam2)
        print(f"\nlam^2={lam2}: h(0) = {mp.nstr(h0, 8)}")
        for d in (1e-2, 1e-4, 1e-6, 1e-8, -1e-8):
            z = complex(0, 0.5 + d) if d > 0 else complex(-d, 0.5)
            W = Wz(f, z); Pd = -float(h0)/(2*(0.25 + z*z))
            print(f"   z = {z}:  W = {W:.10g},  P_dip = {Pd:.6g},  W - P_dip = {W - Pd:.10g}")
        print(f"   W_reg(i/2) (from formula Wm, eps=1/lam^2) = {Wm(0.5j, 1/lam2):.6g}  [asymptotic, not expected to match closely at lam^2 <= 5]")
