# sew_A11.py -- (paper/formal_partner_sew.md, section 2)  rigorous form of Proposition A.11 (formal_partner2 5) with the
#  exponentially small terms written out:   for z real, s = 1/2 + iz,
#     |D(s)| <= C_0 [ rho_1 (E0+Delta_1+1)^{1/2}/Delta_1 + (rho_1^2/Delta_1^2 + tau)(E_1+1)^{1/2} ] + T_inf,
#  rho_1 = (13/4) eps,  C_0 = 2 + 2/sqrt3 + 1/(sqrt2 pi)  (Lemma 4.10 / A.10, Re s = 1/2, eps <= 1/4),
#  tau = int_{|x|>lam} phi_1^2 = 4 sqrt2 pi * 2 int_lam^inf x^2 e^{-2 pi x^2} <= 8 sqrt2 pi [lam/(4 pi) + 1/(16 pi^2 lam)] e^{-c},
#  T_inf = int_lam^inf |phi_1| x^{-1/2} <= 2^{1/4} pi^{-1/2} lam^{-1/2} e^{-c/2},   E_1 <= E0/(1 - tau)  (Lemma A.3, k = 0).
#  Output: K_D^main (the term linear in eps), the exponential part X = C_0 tau (E_1+1)^{1/2} + T_inf, and X/eps (the "0.01 margin").
#  Delta_1: Lemma A.4 (19.49, eps <= 1e-3) and the certified odd gap of pg3_gap (lam^2 in [13, 1000]).
import sys, json, math
sys.path.insert(0, '.')
from flint import arb, ctx
ctx.prec = 200
pi = arb.pi(); E0 = 6*pi
C0 = 2 + 2/arb(3).sqrt() + 1/(arb(2).sqrt()*pi)
def bound(lam2, Delta):
    lam2 = arb(lam2); lam = lam2.sqrt(); eps = 1/lam2; c = 2*pi*lam2
    rho = arb(13)/4*eps
    tau = 8*arb(2).sqrt()*pi*(lam/(4*pi) + 1/(16*pi**2*lam))*(-c).exp()
    E1 = E0/(1 - tau)
    main = C0*(rho*(E0 + Delta + 1).sqrt()/Delta + rho**2/Delta**2*(E1 + 1).sqrt())
    X = C0*tau*(E1 + 1).sqrt() + arb(2)**(arb(1)/4)/pi.sqrt()/lam.sqrt()*(-c/2).exp()
    return main/eps, X, X/eps
log = open('./sew_A11.log', 'w')
def P(s): print(s); log.write(s + '\n')
P(f"C_0 = {C0.str(8)}")
# lambda^2 >= 1000 (A.4): main/eps is increasing in eps (second term), so eps = 1e-3 is the worst; X/eps decreasing in lam
km, X, Xe = bound(1000, arb('19.49'))
P(f"lam^2 >= 1000, Delta_1 >= 19.49:  K_D^main <= {float(km.upper()):.6f};  X <= {X.upper().str(5)};  X/eps <= {Xe.upper().str(5)}")
P(f"   => K_D^(1) := K_D^main + X/eps <= {float((km + Xe).upper()):.6f}  (rou_partner uses 3.55: margin {float((arb('3.55') - km - Xe).lower()):.4f})")
for L in (1040, 1e4):
    km, X, Xe = bound(L, arb('19.49')); P(f"lam^2 = {L:g}: K_D^main <= {float(km.upper()):.6f}, X/eps <= {Xe.upper().str(5)}")
# 13 <= lam^2 <= 1000 with the certified gap (per cell of pg3_const.json: eps at the upper end = lam2a, Delta = D1 of the cell)
rows = json.load(open('./pg3_const.json'))['rows']
worst = None; worstX = None
for r in rows:
    km, X, Xe = bound(r['lam2a'], arb(r['D1']))
    v = float((km + Xe).upper())
    worst = max(worst or 0, v); worstX = max(worstX or 0, float(Xe.upper()))
P(f"13 <= lam^2 <= 1000 (certified Delta_1 >= 23.757): K_D^(1) <= {worst:.6f}; max X/eps <= {worstX:.3e}")
km, X, Xe = bound(13, arb('23.7569'))
P(f"   at lam^2 = 13: K_D^main = {float(km.upper()):.5f}, X/eps = {float(Xe.upper()):.3e}")
