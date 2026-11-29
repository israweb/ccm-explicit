# g3_dft.py -- RIGOROUS (arb) bound of the O(nu^2) remainder of the holomorphic main term, formal_G3.md section 5.
#   Wm(z,eps) = (2/sqrt3) [1 + eps w1(z)/pi + eps^2 q2(z)/pi^2] / sqrt((1+eps^2 a0)(1+eps^2 a4)),
#       w1 = z^2/16 - 45/64,  q2 = 27/2048 - 3 z^2/1024,  a0 = 3/(512 pi^2),  a4 = 213/(512 pi^2)      (g3_quasi.py)
#   pred(z,nu) = ln(2/sqrt3) + S(x)/(2 nu) + S1(x),  x = z nu/2,  nu = 1/c = eps/(2 pi)
#   G(z,nu) = ln Wm(z, 2 pi nu) - pred(z,nu) = -45 nu/32 + nu^2 G2(z,nu),   G2 holomorphic on a polydisc.
# Scheme of formal_W_G2.md section 1.2: crude bound B on the big torus (adaptive ball cells, maximum principle),
# 2-D DFT on the small torus, aliasing/tail T = B (q1^N1 + q2^N2 - q1^N1 q2^N2)/((1-q1)(1-q2)),
# sup_{|z|<=rho_z, |nu|<=rho_nu} |G2| <= sum |c_jk| + 2T.
import sys, time, math
from flint import arb, acb, ctx, acb_mat
ctx.prec = 200
pi = arb.pi(); I = acb(0, 1)
a0 = arb(3)/(512*pi**2); a4 = arb(213)/(512*pi**2)
def Wm(z, eps):
    w1 = z**2/16 - acb(45)/64; q2 = acb(27)/2048 - 3*z**2/1024
    return 2/acb(3).sqrt()*(1 + eps*w1/pi + eps**2*q2/pi**2)/((1 + eps**2*a0)*(1 + eps**2*a4)).sqrt()
KS = 40
BK = [arb.fac_ui(2*k)/(arb.fac_ui(k)**2*arb(4)**k*(2*k+1)*(2*k+2)) for k in range(KS)]
def S_over_2nu(z, nu):     # S(x)/(2 nu) = (1/nu) sum_k b_k x^{2k+2},  b_k <= 1/((2k+1)(2k+2)), with rigorous tail
    x = z*nu/2; x2 = x*x; tot = acb(0); p = x2
    for k in range(KS): tot += BK[k]*p; p *= x2
    ax = float(abs(x).upper()); assert ax < 0.9
    tail = ax**(2*KS+2)/(1 - ax**2)/((2*KS+1)*(2*KS+2))
    return tot/nu + acb(arb(0, tail), arb(0, tail))/nu
def S1(x):
    r = (1 - x*x).sqrt(); return -acb(9)/4*((1 + r)/2).log() - acb(1)/4*(1 - x*x).log()
L23 = (2/arb(3).sqrt()).log()
def G(z, nu): return (Wm(z, 2*pi*nu)).log() - L23 - S_over_2nu(z, nu) - S1(z*nu/2)
def G2(z, nu): return (G(z, nu) + 45*nu/32)/nu**2
# ---------- crude sup on a torus, adaptive cells (as in g2_Mstar.py) ----------
def arc_ball(R, a0_, a1_):
    ph = (a0_ + a1_)/2; r = R*(a1_ - a0_)/2; c = acb(R)*acb(0, ph).exp()
    rr = float((r + c.real.rad() + c.imag.rad()).upper())*(1+1e-9)
    return acb(arb(c.real.mid(), rr), arb(c.imag.mid(), rr))
STATS = dict(cells=0, maxdepth=0)
def adapt(fun, R1, R2, a, b, c_, d, cap, depth):
    STATS['cells'] += 1; STATS['maxdepth'] = max(STATS['maxdepth'], depth)
    v = abs(fun(arc_ball(R1, a, b), arc_ball(R2, c_, d))).upper()
    if v.is_finite() and v < cap: return v
    if depth >= 14: raise ValueError('adaptive refinement failed')
    m1 = (a+b)/2; m2 = (c_+d)/2
    return max(adapt(fun, R1, R2, x0, x1, y0, y1, cap, depth+1) for (x0, x1) in ((a, m1), (m1, b)) for (y0, y1) in ((c_, m2), (m2, d)))
def crude_sup(fun, R1, R2, N1c, N2c, cap):
    B = arb(0)
    for i in range(N1c):
        for j in range(N2c):
            v = adapt(fun, arb(R1), arb(R2), 2*pi*i/N1c, 2*pi*(i+1)/N1c, 2*pi*j/N2c, 2*pi*(j+1)/N2c, cap, 0)
            if v > B: B = arb(v)
    return B
def dft2(vals, N1, N2):
    w1 = [acb(0, -2*pi*k/N1).exp() for k in range(N1)]; w2 = [acb(0, -2*pi*k/N2).exp() for k in range(N2)]
    F1 = acb_mat([[w1[(j*l) % N1] for l in range(N1)] for j in range(N1)])
    F2 = acb_mat([[w2[(k*m) % N2] for k in range(N2)] for m in range(N2)])
    C = F1*acb_mat(vals)*F2*(acb(1)/(N1*N2))
    return [[C[j, k] for k in range(N2)] for j in range(N1)]
if __name__ == '__main__':
    nu0 = 1/(2*pi*13)                      # covers lambda^2 >= 13
    for R0 in (2, 5, 10):
        t0 = time.time()
        rz = (arb(R0)**2 + 1).sqrt(); rn = nu0; Rz = rz*arb(3)/2; Rn = 2*rn
        # sanity: Wm has no zero on the big polydisc -> checked implicitly (log of a ball containing 0 is not finite)
        STATS['cells'] = 0
        B = crude_sup(G2, Rz, Rn, 64, 16, cap=arb(10)**6)
        N1, N2 = 64, 40
        vals = [[G2(acb(rz)*acb(0, 2*pi*l/N1).exp(), acb(rn)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
        C = dft2(vals, N1, N2)
        Ssum = sum((abs(C[j][k]) for j in range(N1) for k in range(N2)), arb(0))
        q1 = rz/Rz; q2 = rn/Rn
        T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
        gm = max(abs(vals[l][m]).upper() for l in range(N1) for m in range(N2))
        sup = Ssum + 2*T
        # leading coefficients (normalised): G2 ~ sum a_jk z^j nu^k ; a_jk = c_jk / (rz^j rn^k)
        lead = {(j, k): (C[j][k]/(acb(rz)**j*acb(rn)**k)) for (j, k) in ((0, 0), (2, 0), (0, 1), (4, 1))}
        print(f"R0={R0}: polydisc |z|<={float(rz.mid()):.4f}, |nu|<={float(rn.mid()):.6f} (lam^2>=13); big radii x1.5, x2; cells {STATS['cells']}")
        print(f"   crude B <= {B.upper().str(5)};  DFT {N1}x{N2}: sum|c_jk| <= {Ssum.upper().str(6)},  T <= {T.upper().str(3)}")
        print(f"   => sup |G2| <= {sup.upper().str(6)}   (grid max = {gm.str(5)});  [{time.time()-t0:.0f}s]")
        print("   leading Taylor coefficients of G2 (from DFT): " + ", ".join(f"a{jk}={complex(float(v.real.mid()), float(v.imag.mid())):.6g}" for jk, v in lead.items()), flush=True)
