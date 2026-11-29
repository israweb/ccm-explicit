# Operator-side check (formal_trace.md §7.2): eigenvalues of H_lambda (real zeros of F_lambda, flam2.FL2)
# and of the d=7 partner (p7_Fzeros_N.json, c_p = 2 pi N/7), windows T' in [c-0.45, c] (x0 = 1/2).
#   E_actual(t) = [J(H) - J(H^(7))](t) - {e^{t/2}R_1(e^t) - kappa e^{-t/2} - e^{t/2}h(e^{-t})}
# compared with  E_tail + E_disp  (Lemma T, Lemma M with the MEASURED displacement delta_num, since
# Theorem R is not available at these small lambda).
# Usage: python3 tr_operator.py lam2_zeta N_partner
import sys, json, math, numpy as np
sys.path.insert(0, '.'); sys.path.insert(0, '.')
import tr_lib as TL
lam2 = float(sys.argv[1]); Np = int(sys.argv[2])
exec(open('./tr_zero_side.py').read().split('# zeros')[0].replace("X = int(math.exp(16.3)) + 2", "X = int(math.exp(12.2)) + 2"))
from flam2 import FL2, fl
from flint import acb
f = FL2(lam2); c = 2*math.pi*lam2
F = lambda z: fl(f.Fr(z))
ev = []; z = 0.5; st = 0.04; prev = F(z)
while z < c + 1:
    z2 = z + st; cur = F(z2)
    if prev*cur < 0:
        a, b, fa = z, z2, prev
        for _ in range(50):
            m = (a + b)/2; fm = F(m)
            if fa*fm <= 0: b = m
            else: a, fa = m, fm
        ev.append((a + b)/2)
    z, prev = z2, cur
ev = np.array(ev)
gz = np.array([float(q.imag) for q in acb.zeta_zeros(1, 60)])
evp = np.array(json.load(open(f'./p7_Fzeros_{Np}.json')))
gL = np.array(json.load(open('./pt_Lzeros.json')))
cp = 2*math.pi*Np/7
def pickT(cc, *zs):
    best = None
    for T in np.linspace(cc - 0.45, cc, 451):
        dd = min(np.min(np.abs(q - T)) for q in zs)
        if best is None or dd > best[1]: best = (T, dd)
    return best
Tz, dz_ = pickT(c, ev, gz); Tp, dp_ = pickT(cp, evp, gL)
evT = ev[ev <= Tz]; gzT = gz[gz <= Tz]; evpT = evp[evp <= Tp]; gLT = gL[gL <= Tp]
print(f"zeta: lambda^2={lam2}, c={c:.3f}, T'={Tz:.3f}: {len(evT)} eigenvalues / {len(gzT)} zeros; "
      f"partner: N={Np}, c_p={cp:.3f}, T'={Tp:.3f}: {len(evpT)} / {len(gLT)}")
assert len(evT) == len(gzT) and len(evpT) == len(gLT)
dz = np.max(np.abs(evT - gzT)); dp = np.max(np.abs(evpT - gLT))
print(f"measured displacement: zeta {dz:.2e}, partner {dp:.2e}")
tails = TL.tail_zeta(Tz) + TL.tail_chi(Tp, 7)
nz = TL.nmax_zeta(Tz, dz); nc = TL.nmax_chi(Tp, 7, dp)
def J(g, t): return 2*np.sum(np.cos(g*t)*TL.Phi(g))
print("  t    J(H)-J(H7)      RHS(primes)     E_actual    | E_tail bound   E_disp bound   (zero-side part of E)")
for t in [0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8]:
    Dop = J(evT, t) - J(evpT, t)
    rhs = D1_arith(t)
    Ea = Dop - rhs
    Ed = 2*math.cosh(t*(0.5 + dz))*2*dz*nz*sum(TL.lip_weight(a, dz, t, 1, 2*nz*dz, 14.134725) for a in gzT) \
       + math.cosh(t*(0.5 + dp))*2*dp*nc*2*sum(TL.lip_weight(a, dp, t, 1, 2*nc*dp, 4.475738) for a in gLT)
    Et = math.cosh(t/2)*tails
    Ezs = (J(gzT, t) - J(gLT, t)) - rhs
    print(f"  {t:3.1f}  {Dop:+.9f}  {rhs:+.9f}  {Ea:+.3e}   | {Et:.3e}      {Ed:.3e}      {Ezs:+.3e}")
