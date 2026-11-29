# tr_cert.py -- rigorous (arb) certification of E*, A(lambda), B(lambda) of formal_trace.md (d = 7).
# Inputs taken as given (see paper/formal_trace_cert.md "inputs"): (i) ln delta tables DZ, D7 (arb logs rou_assemble/rou_passemble),
# (ii) zero-counting envelopes Q_zeta, Q_chi (Rosser 1941 / HSW 2022 / Bellotti-Wong / BMOR 2021), (iii) the Lemma-M structure.
import sys, math
from flint import arb, acb, ctx
sys.path.insert(0, '.'); import tr_lib as TL
ctx.prec = 200
PI = arb.pi(); TWO_PI = 2*PI; L7 = arb(7).log()
QA, QB, QC = arb('0.137'), arb('0.443'), arb('9.4925')
CA, CB, CC = arb('0.317'), arb(2), arb('6.9')
def Qz(T):  return QA*T.log() + QB*T.log().log() + QC
def dQz(T): return QA/T + QB/(T*T.log())
def Qc(T, q=7): u = (arb(q)*(T + 2)).log(); return CA*u + CB*(1 + u).log() + CC
def dQc(T, q=7): u = (arb(q)*(T + 2)).log(); return (CA + CB/(1 + u))/(T + 2)
def tail_zeta(T):
    main = (T.log() - TWO_PI.log() + 1)/(TWO_PI*T)      # (ln(T/2pi)+1)/(2 pi T)
    return 2*(main + 2*Qz(T)/(T*T) + dQz(T)/T)
def tail_chi(T, q=7):
    main = ((arb(q)*T/TWO_PI).log() + 1)/(PI*T)
    return main + 2*Qc(T, q)/(T*T) + dQc(T, q)/T
def S(T): return tail_zeta(T) + tail_chi(T)
# ---- delta tables (arb-certified logs): upper bound of ln delta over lambda^2 in [lo,hi]
def lnd(table, lo, hi):
    best = None
    for a, b, v in table:
        if a <= hi and (b == float('inf') or b >= lo): best = v if best is None else max(best, v)
    if best is None: raise ValueError((lo, hi))
    return best
SZ, SC = arb('0.072'), arb('0.415')   # certified upper bounds for sum_{a>0} a^-2 (zeta: a>=14.13 ; chi_7: a>=4.4), from tr_cert2.py
def Edisp(t0, t1, l2lo, l2hi):
    """cosh(t1(1/2+d))(A t1 + B) bound, rigorous for t in [t0,t1], lambda^2 in [l2lo,l2hi]"""
    vz = lnd(TL.DZ, l2lo, l2hi); vc = lnd(TL.D7, l2lo, l2hi)
    dz, dc = arb(vz).exp(), arb(vc).exp()
    Thi = TWO_PI*arb(l2hi)
    th_z = dz*(Thi/TWO_PI).log()/PI; th_c = 2*dc*(arb(7)*Thi/TWO_PI).log()/PI
    assert th_z < 1 and th_c < 1
    nz = max(arb(1), 2*Qz(Thi)/(1 - th_z)).upper() if True else None
    nz = arb(nz); nc = arb(max(arb(1), 2*Qc(Thi)/(1 - th_c)).upper())
    dbar = arb(max(vz, vc)).exp()
    assert (2*max(nz, nc)*dbar + dbar) < arb('0.001'), "shift condition"
    coef = 4*arb('1.0102')*(dz*nz*SZ + dc*nc*SC)
    return (arb(t1)*(arb('0.5') + dbar)).cosh()*coef*(arb(t1) + 1), float(vz), float(vc)
def Etail(t0, t1):
    """cosh(t1/2) S(T_lo): S decreasing in T, cosh increasing; T = 2 pi lam2(t) - 0.45 >= value at t0."""
    l2lo = max(arb(1040), (arb(t0) + L7 + 4)*(arb(t0)/2).exp())
    return (arb(t1)/2).cosh()*S(TWO_PI*l2lo - arb('0.45'))
def bound(t0, t1):
    l2lo = max(1040.0, float(((arb(t0) + L7 + 4)*(arb(t0)/2).exp()).lower()))
    l2hi = max(1040.0, float(((arb(t1) + L7 + 4)*(arb(t1)/2).exp()).upper()))
    ed, _, _ = Edisp(t0, t1, l2lo, l2hi)
    return Etail(t0, t1), ed
if __name__ == '__main__':
    import heapq
    target = float(sys.argv[1]) if len(sys.argv) > 1 else 0.03135
    stack = [(0.0, 60.0)]; leaves = []; best = 0.0; nev = 0
    while stack:
        a, b = stack.pop(); et, ed = bound(a, b); nev += 1; tot = float((et + ed).upper())
        if tot <= target or b - a < 2e-6:
            leaves.append((a, b, tot, float(et.upper()), float(ed.upper())))
        else:
            m = (a + b)/2; stack += [(a, m), (m, b)]
    leaves.sort(); sup = max(l[2] for l in leaves); arg = max(leaves, key=lambda l: l[2])
    print(f"leaves {len(leaves)} (evals {nev}); certified sup_(t in [0,60]) (E_tail+E_disp) <= {sup:.6f}; attained leaf [{arg[0]:.6f},{arg[1]:.6f}] tail {arg[3]:.6f} disp {arg[4]:.2e}")
    print("max E_disp over leaves:", max(l[4] for l in leaves))
    # tables of certified A, B (coefficient of t, constant; E_disp <= cosh(t(1/2+dbar)) (A t + B)) and tail S
    print("lam2        S(T=c-0.45)      ln dz      ln dchi     A=B (cert)")
    for l2 in (1040, 2000, 1e4, 1e5, 1e6, 1e8):
        T = TWO_PI*arb(l2) - arb('0.45'); ed, vz, vc = Edisp(0, 1, l2, l2)
        coef = ed/((arb('0.5') + arb(max(vz, vc)).exp()).cosh())/2
        print(f"{l2:<9g}  {float(S(T).upper()):.4e}   {vz:9.3f}  {vc:9.3f}   {coef.upper().str(3)}")
