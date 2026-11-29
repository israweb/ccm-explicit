# g2_Mstar.py -- RIGOROUS bound for the defect constant M* of Lemma M.3 (replaces the 48x48 grid of mid_Mbound.py).
# f(p,eta) = theta_7 is holomorphic on the closed polydisc {|p|<=R_p, |eta|<=R_eta} (entire in p; |eta|<0.385), f = O(p^8).
# Step A (crude bound B): ball-arithmetic enclosure of |f| over Nc x Nc cells covering the torus |p|=R_p, |eta|=R_eta
#                          (maximum principle => B bounds |f| on the whole polydisc => Cauchy |a_jk| <= B R_p^-j R_eta^-k).
# Step B (Fourier/aliasing): sample f on the torus (rho_p, rho_eta) at N1 x N2 points (arb), 2-D DFT -> c_jk.
#   sum_{j>=8,k>=0} |a_jk| rho_p^j rho_eta^k <= sum_{8<=j<N1,k<N2} |c_jk| + 2T,   T = B (q1^N1 + q2^N2 - q1^N1 q2^N2)/((1-q1)(1-q2))
#   => |f(p,eta)| <= M* |p|^8 on {|p|<=rho_p,|eta|<=rho_eta},  M* := rho_p^-8 [ sum |c_jk| + 2T ]     (uses a_jk = 0 for j<8, Lemma M.2)
# Step C: G := sup |1/((1-eta) rho_-)| on the polydisc (rho_p, rho_eta) by cell enclosure (max principle).
import sys, time
from g2_common import *
from flint import acb, arb, ctx
ctx.prec = 160
pi = arb.pi()
def arc_ball(R, a0, a1):   # ball containing the arc {R e^{i phi}: phi in [a0, a1]} (a0, a1 arb angles)
    ph = (a0 + a1)/2; r = R*(a1 - a0)/2
    c = acb(R)*acb(0, ph).exp()
    rr = float((r + c.real.rad() + c.imag.rad()).upper())*(1+1e-9)
    return acb(arb(c.real.mid(), rr), arb(c.imag.mid(), rr))
def cell_ball(R, k, Nc): return arc_ball(R, 2*pi*k/Nc, 2*pi*(k+1)/Nc)
STATS = dict(cells=0, maxdepth=0)
def adapt(fun, R1, R2, a, b, c_, d, cap, depth):
    STATS['cells'] += 1; STATS['maxdepth'] = max(STATS['maxdepth'], depth)
    v = abs(fun(arc_ball(R1, a, b), arc_ball(R2, c_, d))).upper()
    if v.is_finite() and v < cap: return v
    if depth >= 12: raise ValueError('adaptive refinement failed')
    m1 = (a+b)/2; m2 = (c_+d)/2
    return max(adapt(fun, R1, R2, x0, x1, y0, y1, cap, depth+1) for (x0, x1) in ((a, m1), (m1, b)) for (y0, y1) in ((c_, m2), (m2, d)))
def crude_sup(fun, Rp, Re, Nc, Nce=None, cap=100):
    # rigorous upper bound of |fun| on the torus |p|=Rp, |eta|=Re; cells refined adaptively until enclosure < cap
    Nce = Nce or Nc
    B = arb(0)
    for i in range(Nc):
        for j in range(Nce):
            v = adapt(fun, arb(Rp), arb(Re), 2*pi*i/Nc, 2*pi*(i+1)/Nc, 2*pi*j/Nce, 2*pi*(j+1)/Nce, cap, 0)
            if v > B: B = arb(v)
    return B
from flint import acb_mat
def dft2(vals, N1, N2):
    # C = F1 V F2^T / (N1 N2),  F_N[j][l] = exp(-2 pi i j l / N)   (acb_mat products: rigorous, in C)
    w1 = [acb(0, -2*pi*k/N1).exp() for k in range(N1)]; w2 = [acb(0, -2*pi*k/N2).exp() for k in range(N2)]
    F1 = acb_mat([[w1[(j*l) % N1] for l in range(N1)] for j in range(N1)])
    F2 = acb_mat([[w2[(k*m) % N2] for k in range(N2)] for m in range(N2)])
    C = F1*acb_mat(vals)*F2*(acb(1)/(N1*N2))
    return [[C[j, k] for k in range(N2)] for j in range(N1)]
def fourier_bound(fun, rp, re, Rp, Re, B, N1, N2, j0):
    vals = [[fun(acb(rp)*acb(0, 2*pi*l/N1).exp(), acb(re)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
    C = dft2(vals, N1, N2)
    S = arb(0)
    for j in range(j0, N1):
        for k in range(N2): S += abs(C[j][k])
    low = max(abs(C[j][k]).upper() for j in range(j0) for k in range(N2))     # aliasing check: should be ~ T
    q1 = arb(rp)/Rp; q2 = arb(re)/Re
    T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
    gridmax = max(abs(vals[l][m]).upper() for l in range(N1) for m in range(N2))
    lead = [abs(C[j0][k]).upper() for k in range(3)]
    # derivative sums for the grid+Lipschitz bound (angles): sum (j-j0)|c_jk|, sum k|c_jk| + tails  T1 = B sum_out j q^.., T2 = B sum_out k q^..
    D1 = arb(0); D2 = arb(0)
    for j in range(j0, N1):
        for k in range(N2):
            a = abs(C[j][k]); D1 += (j-j0)*a; D2 += k*a
    S1 = lambda q, N: q**N*(N*(1-q) + q)/(1-q)**2
    T1 = B*(S1(q1, N1)/(1-q2) + q1/(1-q1)**2*q2**N2/(1-q2))
    T2 = B*(S1(q2, N2)/(1-q1) + q2/(1-q2)**2*q1**N1/(1-q1))
    lip = pi/N1*(D1 + 2*T1) + pi/N2*(D2 + 2*T2)
    return S, T, low, gridmax, lead, lip
if __name__ == '__main__':
    Rp, Re = arb(3)/4, arb(1)/5
    Nc = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 64
    N2 = int(sys.argv[3]) if len(sys.argv) > 3 else 96
    for n in (4, 0):
        T7 = Theta7(n); t0 = time.time()
        B = crude_sup(T7.theta, Rp, Re, Nc, 2*Nc)
        print(f"   [cells used: {STATS['cells']}, max depth {STATS['maxdepth']}]")
        print(f"n={n}: crude sup |theta_7| on torus |p|=3/4,|eta|=1/5 ({Nc}x{2*Nc} cells): B <= {B.upper().str(5)}   [{time.time()-t0:.0f}s]", flush=True)
        for rp in (arb(1)/2, arb(1)/4):
            re = arb(1)/6
            S, T, low, gm, lead, lip = fourier_bound(T7.theta, rp, re, Rp, Re, B, N, N2, 8)
            Mst = (S + 2*T)/rp**8; Mt = (gm + lip)/rp**8
            print(f"   rho_p={float(rp.mid())}, rho_eta=1/6, N={N}x{N2}: sum|c_jk|(j>=8) = {S.upper().str(6)},  tail T <= {T.upper().str(3)},  max_(j<8)|c_jk| = {low.str(3)} (aliasing, must be <= T)")
            print(f"   => M* <= {Mst.upper().str(6)} (coefficient sum);  M* <= {Mt.upper().str(6)} (grid max + Lipschitz)   [grid max |theta|/rho_p^8 = {(gm/rp**8).str(5)}; |c_8k|/rho_p^8, k=0,1,2: {[ (x/rp**8).str(4) for x in lead]}]", flush=True)
        G = arb(0)  # see tight bound below
        pass
    # tight bound for G (Lemma M.3, step 4) with small cap, adaptive refinement
    for n in (4, 0):
        T7 = Theta7(n)
        for cap in (4.0, 3.6) if n == 4 else (1.6,):
            STATS['cells'] = 0
            try:
                G = crude_sup(T7.G, arb(1)/2, arb(1)/6, 64, 64, cap=cap)
                print(f"n={n}: sup_(|p|<=1/2,|eta|<=1/6) |s Y7(s)/((s-1) Y7(s-2))| = sup|1/((1-eta)rho_-)| <= {G.upper().str(5)}  (cap {cap}, cells {STATS['cells']})", flush=True)
            except ValueError as e: print(f"n={n} cap={cap}: {e}")
        gm = max(abs(T7.G(acb(0.5)*acb(0, 2*pi*i/128).exp(), acb(arb(1)/6)*acb(0, 2*pi*j/128).exp())).upper() for i in range(128) for j in range(128))
        print(f"   grid max (128x128) = {gm.str(5)}", flush=True)
