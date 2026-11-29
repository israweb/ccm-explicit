# Constants of Theorems T, K, T^sharp (formal_trace.md): sums over zeros, E_tail, E_disp, lambda(t), sup E.
import sys, json, math, numpy as np, mpmath as mp
from flint import acb
sys.path.insert(0, '.'); import tr_lib as TL
d = 7
gL = json.load(open('./pt_Lzeros.json'))
for f in ('tr_Lz_a.json', 'tr_Lz_b.json'): gL += [g for g in json.load(open(f)) if g > max(gL) + 1e-6]
gL = np.array(sorted(gL)); gz = np.array([float(z.imag) for z in acb.zeta_zeros(1, 8000)])
print(f"zeros: zeta {len(gz)} to {gz[-1]:.1f}; L(chi_7) {len(gL)} to {gL[-1]:.1f}; N_chi main term at {gL[-1]:.0f}: "
      f"{gL[-1]/(2*math.pi)*math.log(7*gL[-1]/(2*math.pi*math.e)):.1f}")
# 1. sums over zeros (both signs)
Kz_num = 2*np.sum(1/(0.25 + gz**2)) ; Kz_tail = TL.tail_zeta(gz[-1])
Kc_num = 2*np.sum(1/(0.25 + gL**2)); Kc_tail = TL.tail_chi(gL[-1], 7)
mp.mp.dps = 25; chi = [0, 1, 1, -1, 1, -1, -1]
l1 = float(mp.dirichlet(1, chi, 1)/mp.dirichlet(1, chi))
print(f"K_zeta = sum 1/(1/4+g^2): {Kz_num:.8f} + tail <= {Kz_tail:.2e};  exact 2+gamma-ln 4pi = {float(2+mp.euler-mp.log(4*mp.pi)):.8f}")
print(f"K_chi  = sum 1/(1/4+g^2): {Kc_num:.8f} + tail <= {Kc_tail:.2e};  closed form ln(d/pi)-gamma+2L'/L(1) = "
      f"{math.log(7/math.pi)-float(mp.euler)+2*l1:.8f}")
print(f"kappa_7 = ln d - gamma + L'/L(1) = {math.log(7)-float(mp.euler)+l1:.14f}")
# 2. displacement coefficients:  E_disp <= cosh(t(1/2+delta_max)) * (A t + B)
def disp_coeff(lam2, m=1):
    c = 2*math.pi*lam2; T = c                   # sums over zeros with |a| <= T' <= c
    dz = math.exp(TL.lndelta(lam2, TL.DZ)); dc = math.exp(TL.lndelta(lam2, TL.D7)) if lam2 >= 1040 else None
    nz = TL.nmax_zeta(T, dz)
    def coeffs(g, dl, n, a1, both):
        sh = 2*n*dl; A = B = 0.0
        for a in g[g <= T]:
            w0 = TL.lip_weight(a, dl, 0.0, m, sh, a1); w1 = TL.lip_weight(a, dl, 1.0, m, sh, a1) - w0
            A += w1; B += w0
        # zeros above the computed list: weight <= a^{-2m}(t + 2m(a+2)/(a^2-1)) -> tail bound
        if g[-1] < T: tl = TL.tail_zeta(g[-1], m) if a1 > 10 else TL.tail_chi(g[-1], 7, m); A += 1.01*tl; B += 0.01*tl
        f = (2 if both else 1)  # list holds positive ordinates only
        return 2*dl*n*f*A, 2*dl*n*f*B
    Az, Bz = coeffs(gz, dz, nz, 14.134725, True)
    if dc is None: return dz, nz, Az, Bz, None, None, 0, 0
    nc = TL.nmax_chi(T, 7, dc); Ac, Bc = coeffs(gL, dc, nc, 4.475738, True)
    return dz, nz, Az, Bz, dc, nc, Ac, Bc
print("\n[zeta alone, Corollary F_expl]  |J_Pi'(H_lam)(t) - J_zeta(t)| <= cosh(t/2) tail_zeta(c-0.45) + cosh(t(1/2+delta)) (A t + B)")
print(" lam2     T'>=     tail_zeta     delta_zeta   n_max     A          B")
for lam2 in (100, 200, 500, 1040, 1e4, 1e5):
    dz, nz, Az, Bz, *_ = disp_coeff(lam2)
    print(f" {lam2:<8g} {2*math.pi*lam2-0.45:9.1f}  {TL.tail_zeta(2*math.pi*lam2-0.45):.3e}   {dz:.3e}   {nz:6.1f}   {Az:.3e}  {Bz:.3e}")
print("\n[pair, Theorem T, d=7]  |E| <= cosh(t/2) S(T,7) + cosh(t(1/2+delta)) (A t + B),  S = tail_zeta + tail_chi at T = c-0.45")
print(" lam2     S(T,7)       simplified S          delta_z     delta_chi   A           B")
for lam2 in (1040, 2000, 1e4, 1e5, 1e6, 1e8):
    T = 2*math.pi*lam2 - 0.45
    S = TL.tail_zeta(T) + TL.tail_chi(T, 7)
    Ssimp = (2*math.log(T/(2*math.pi)) + math.log(7) + 2)/(math.pi*T) + (4*TL.Qz(T) + 2*TL.Qc(T, 7) + 1)/T**2
    dz, nz, Az, Bz, dc, nc, Ac, Bc = disp_coeff(lam2) if lam2 <= 2e5 else (None,)*8
    if dz is None:
        print(f" {lam2:<8g} {S:.4e}   {Ssimp:.4e}   (delta < e^-2000: E_disp < 1e-800)"); continue
    print(f" {lam2:<8g} {S:.4e}   {Ssimp:.4e}   {dz:.2e}   {dc:.2e}   {Az+Ac:.2e}   {Bz+Bc:.2e}")
# 3. lambda(t) and sup E
def lam2_of_t(t, m=1, lam0=1040.0):
    return max(lam0, ((t + math.log(d) + 4)*math.exp(t/2))**(1/(2*m - 1)))
def Ebound(t, lam2, m=1):
    T = 2*math.pi*lam2 - 0.45
    S = TL.tail_zeta(T, m) + TL.tail_chi(T, 7, m)
    if lam2 <= 2e5:
        dz, nz, Az, Bz, dc, nc, Ac, Bc = disp_coeff(lam2, m)
        Ed = math.cosh(t*(0.5 + max(dz, dc)))*((Az + Ac)*t + Bz + Bc)
    else: Ed = 0.0   # delta < e^{-2000}, t <= 2 ln lam2 + O(1): E_disp < e^{-1900}
    return math.cosh(t/2)*S, Ed
print("\n[lambda(t)^2 = max(1040, (t+ln7+4) e^{t/2}) ;  m=1]")
print("   t      lam2(t)       E_tail       E_disp")
sup1 = 0
for t in [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 25, 30, 40, 60, 80, 100, 150, 200]:
    l2 = lam2_of_t(t); a, b = Ebound(t, l2); sup1 = max(sup1, a + b)
    if t in (0, 4, 8, 10, 12, 14, 16, 20, 30, 60, 100, 200): print(f"  {t:4d}  {l2:.4e}   {a:.4e}   {b:.2e}")
print(f"  sup_t E <= {sup1:.4f} on the grid; asymptotically E_tail -> 1/(4 pi^2) = {1/(4*math.pi**2):.4f} (cosh(t/2) ~ e^(t/2)/2)")
# fine grid sup
ts = np.linspace(0, 60, 6001); best = 0
for t in ts:
    l2 = lam2_of_t(t); T = 2*math.pi*l2 - 0.45
    best = max(best, math.cosh(t/2)*(TL.tail_zeta(T) + TL.tail_chi(T, 7)))
print(f"  fine grid t in [0,60]: sup E_tail = {best:.4f}")
print("\n[Phi^sharp_2: lambda_2(t)^2 = max(1040, ((t+ln7+4) e^{t/2})^{1/3})]")
for t in [10, 14, 16, 20, 30, 40, 60, 100]:
    l2 = lam2_of_t(t, 2); a, b = Ebound(t, l2, 2); l2one = lam2_of_t(t, 1)
    print(f"  t={t:4d}: lam2 = {l2:.4e} (vs m=1: {l2one:.3e}),  E_tail = {a:.3e}, E_disp = {b:.1e}")
# 4. monotonicity check of E_disp * e^{-t/2} over the delta table for t <= 2 ln lam2 + 5
print("\n[check: max over boxes lam2>=1040 of cosh(t(1/2+d))(A t+B) e^{-t/2}... at t = 2 ln lam2 + 5]")
mx = 0
for lo, hi, v in TL.D7:
    if lo < 1040 or lo > 2e5: continue
    dz, nz, Az, Bz, dc, nc, Ac, Bc = disp_coeff(lo)
    t = 2*math.log(hi) + 5
    val = math.cosh(t*(0.5 + max(dz, dc)))*((Az + Ac)*t + Bz + Bc); mx = max(mx, val)
print(f"  max E_disp over certified boxes [1040, 2e5] at t = 2 ln lam2 + 5: {mx:.3e}")
