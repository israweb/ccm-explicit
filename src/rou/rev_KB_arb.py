# rev_KB_arb.py -- Theorem 3.7 (Theorem B): the constants K(c), K_R(c) in ball arithmetic (referee: l4_thmB.py used mpmath).
#  Same formula as repo/src/fl34/assemble.py::KB:
#     K(c)   = (2pi)^{3/2}/(2pi^2) * (Q(c)/c^2)   * ( |I_0|sqrt(A_4) + |I_4| sqrt(A_0) c^{-2} ),  S = sqrt(9/4 + c^2), sigma = -1/2
#     K_R(c) = (2pi)^2/(2pi^2)     * (Q_R(c)/c^2) * ( same ),                                  S = sqrt(1/4 + c^2), sigma = +1/2
#     Q = zeta(5/2)(S^2+7S+20)/sqrt(4 sigma+6) + G0 (zeta(3)-1)(S+4) + G1 (zeta(2)-1) lam^2,  lam^2 = c/2pi,
#     |I_n| <= ((1 + 2 sqrt(chi_n))/(sqrt2 lam))^{1/2},  chi_n = (2n+1)c/(1 - eps_n(c)).
#  With A_0, A_4 constant on a c-range, every factor is positive and non-increasing in c for c >= 20
#  (Q/c^2, G0, G1, 1/lam, chi_n/c = (2n+1)/(1-eps_n), eps_n(c) all non-increasing), hence K, K_R are non-increasing and
#  sup over [c_a, oo) (resp. [c_a, c_b)) is the value at c_a.  A_n: the upper bounds of Theorem 3.3 (table).
import math
from flint import arb, ctx
ctx.prec = 200
PI = arb.pi(); Z52 = arb(2.5).zeta(); Z3 = arb(3).zeta() - 1; Z2 = arb(2).zeta() - 1

def fact(k): return arb(math.factorial(k))
def eps(n, c):
    return sum(arb(2)**k*c**(arb(k) - arb('0.5'))*(-c).exp()/(fact(k)*PI.sqrt()*(1 - arb(2*k - 1)/(2*c))) for k in range(n + 1))
def Iph(n, c):
    lam = (c/(2*PI)).sqrt(); chi = arb(2*n + 1)*c/(1 - eps(n, c))
    return ((1 + 2*chi.sqrt())/(arb(2).sqrt()*lam)).sqrt()
def G(c):
    k = arb('0.71')/c; S = arb('0.064')/c; r = 1 + arb(18)/c**2
    return arb('2.07')*(1 + k)*(S/2).exp()*r.sqrt(), 2*PI*arb('2.482')*(1 + k)**2*(S/2).exp()*r.sqrt()
def K(c, A0, A4, real=False):
    c = arb(c); lam2 = c/(2*PI); G0, G1 = G(c)
    if real: S = (arb('0.25') + c*c).sqrt(); sq = arb(8).sqrt(); pre = (2*PI)**2/(2*PI**2)
    else:    S = (arb('2.25') + c*c).sqrt(); sq = arb(2);         pre = (2*PI)**arb(1.5)/(2*PI**2)
    Q = Z52*(S*S + 7*S + 20)/sq + G0*Z3*(S + 4) + G1*Z2*lam2
    return pre*(Q/c**2)*(Iph(0, c)*arb(A4).sqrt() + Iph(4, c)*arb(A0).sqrt()/c**2)

if __name__ == '__main__':
    out = open('./rev_KB_arb.log', 'w')
    def P(s): print(s); out.write(s + '\n')
    ranges = [('[20,40)', 20, '19.06', '2667'), ('[40,240]', 40, '19.24', '3182'),
              ('[100,oo) analytic', 100, '15.03', '2728.2'), ('[240,oo) analytic', 240, '15.00', '2533.3')]
    for name, ca, A0, A4 in ranges:
        k = K(ca, A0, A4); kr = K(ca, A0, A4, real=True)
        P(f"c in {name}: A0={A0}, A4={A4}:  K <= K({ca}) = {k.str(10)}  (upper {float(k.upper()):.6f});  "
          f"K_R <= {kr.str(10)} (upper {float(kr.upper()):.6f})")
    # monotonicity sanity check (not needed for the proof): values at larger c
    for c in (241, 300, 1000, 10**4, 10**6, 10**9):
        P(f"  c={c}: K={float(K(c, '15.00', '2533.3').upper()):.6f}  K_R={float(K(c, '15.00', '2533.3', True).upper()):.6f}")
    lim = (2*PI)**arb(1.5)/(2*PI**2)*Z52/2*(4*PI)**arb('0.25')*arb('2533.3').sqrt()
    P(f"K(oo) = {lim.str(10)}")
