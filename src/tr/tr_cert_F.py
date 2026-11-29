# tr_cert_F.py -- certified sup_t E_F(t) for the single operator (Remark Fexpl): lambda_F(t)^2 = max(500,(t+4)e^{t/2}).
import sys, math
from flint import arb, ctx
sys.path.insert(0, '.'); import tr_cert as C, tr_lib as TL
ctx.prec = 200
PI, TWO_PI = C.PI, C.TWO_PI
from flint import acb
NZ = 2000   # first NZ zeros of zeta from arb (certified); Stieltjes tail beyond U (N(u) = NZ exactly at U, then N <= M+Q)
zs = acb.zeta_zeros(1, NZ); S0 = arb(0)
for z in zs: S0 += 1/arb(z.imag.lower())**2
U = arb(zs[-1].imag.lower())
tailZ = -arb(NZ)/(U*U) + (U/TWO_PI).log()/(PI*U) + C.Qz(U)/(U*U) + C.dQz(U)/U
SZF = S0 + tailZ
print(f"certified sum_(a>0) a^-2 over zeta zeros: {NZ} zeros to {float(U):.1f}: {float(S0.upper()):.6f} + tail <= {float(tailZ.upper()):.2e} -> {float(SZF.upper()):.6f}")
def bound(t0, t1):
    l2lo = max(arb(500), (arb(t0) + 4)*(arb(t0)/2).exp()); l2hi = max(500.0, float(((arb(t1) + 4)*(arb(t1)/2).exp()).upper()))
    et = (arb(t1)/2).cosh()*C.tail_zeta(TWO_PI*l2lo - arb('0.45'))
    vz = TL.lndelta(float(l2lo.lower()), TL.DZ) if False else max(v for a, b, v in TL.DZ if a <= l2hi and (b == float('inf') or b >= float(l2lo.lower())))
    dz = arb(vz).exp(); Thi = TWO_PI*arb(l2hi); th = dz*(Thi/TWO_PI).log()/PI; assert th < 1
    nz = arb(max(arb(1), 2*C.Qz(Thi)/(1 - th)).upper()); assert 2*nz*dz + dz < arb('0.001')
    ed = (arb(t1)*(arb('0.5') + dz)).cosh()*4*arb('1.0102')*dz*nz*SZF*(arb(t1) + 1)
    return et, ed
target = float(sys.argv[1]) if len(sys.argv) > 1 else 0.01625; stack = [(0.0, 60.0)]; leaves = []
while stack:
    a, b = stack.pop(); et, ed = bound(a, b); tot = float((et + ed).upper())
    if tot <= target or b - a < 2e-6: leaves.append((tot, a, b, float(ed.upper())))
    else: m = (a + b)/2; stack += [(a, m), (m, b)]
sup = max(leaves); print(f"E_F: certified sup_(t in [0,60]) <= {sup[0]:.6f} at leaf [{sup[1]:.5f},{sup[2]:.5f}], leaves {len(leaves)}, max E_disp {max(l[3] for l in leaves):.2e}")
t0 = arb(60); y = t0 + 4
g = (y/2 - 1 + y.log())/(4*PI*PI*y); eta = arb('0.45')/(TWO_PI*y*(t0/2).exp())
tinf = (1 + (-t0).exp())*g/(1 - eta) + t0*(-t0/2).exp()*2/((TWO_PI*y*(1 - eta))**2)
print(f"E_F tail for t>=60: <= {tinf.upper().str(8)} (g = (y/2-1+ln y)/(4 pi^2 y), y=t+4, decreasing for y>e^2)")
