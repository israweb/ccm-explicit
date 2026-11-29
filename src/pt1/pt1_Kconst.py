# pt1_Kconst.py -- explicit constants of Theorem B^(d) (partner remainder), from Lemma 14' (n=1) + Lemma 13^chi.
#  strip Pi_c = {|Re z|<=c, |Im z|<=1}:  |R^(d)| <= d^{3/4} K1(c) c^{5/4} e^{-c};   line Im z = 0:  |R^(d)| <= d^{1/4} K1R(c) c^{3/4} e^{-c}
from flint import arb, ctx
ctx.prec = 128
pi = arb.pi(); z25 = arb(5)/2; Z25 = arb.zeta(z25); Z3m1 = arb.zeta(arb(3))-1; Z2m1 = pi**2/6-1
def A1(c): return arb('149.6') if c < 40 else (arb('153.5') if c <= 240 else arb('117.4'))
def G(c): return (arb('2.20'), arb('17.2')) if c < 40 else (arb('2.13'), arb('16.3'))
def consts(cf):
    c = arb(cf); lam2 = c/(2*pi); lam = lam2.sqrt(); G0, G1 = G(cf)
    sD = (A1(cf)*c**(arb(3)/2)).sqrt()                  # sqrt(D1) <= sD * e^{-c}
    Sc = (c*c+arb(9)/4).sqrt()
    Bs = sD/(2*pi**2*lam**3)*(Z25/2*(Sc*Sc+7*Sc+20) + Z3m1*G0*(Sc+4) + Z2m1*G1*lam2)
    Sl = (c*c+arb(1)/4).sqrt()
    Bl = sD/(2*pi**2*lam**4)*(Z25/arb(8).sqrt()*(Sl*Sl+7*Sl+20) + Z3m1*G0*(Sl+4) + Z2m1*G1*lam2)
    return Bs/c**(arb(5)/4), Bl/c**(arb(3)/4)
print("   c      K1(c) [strip, x d^{3/4} c^{5/4} e^{-c}]    K1R(c) [line, x d^{1/4} c^{3/4} e^{-c}]")
for cf in (20, 26.93, 39.99, 40, 43.98, 62.83, 81.68, 125.66, 200, 240, 240.01, 1000, 1e6):
    K, KR = consts(cf); print(f"  {cf:9.2f}   {float(K.upper()):8.3f}                                  {float(KR.upper()):8.3f}")
# limits c -> inf (A1 = 117.4, Gamma terms lower order):  K1 -> (2pi)^{3/2}/(2pi^2) * zeta(5/2)/2 * sqrt(117.4)
Kinf = (2*pi)**(arb(3)/2)/(2*pi**2)*Z25/2*arb('117.4').sqrt(); KRinf = (2*pi)**2/(2*pi**2)*Z25/arb(8).sqrt()*arb('117.4').sqrt()
print(f"  limits: K1(inf) = {float(Kinf.mid()):.3f},  K1R(inf) = {float(KRinf.mid()):.3f};  with Fuchs A1=56.72: {float((Kinf*(arb('56.719')/arb('117.4')).sqrt()).mid()):.3f}, {float((KRinf*(arb('56.719')/arb('117.4')).sqrt()).mid()):.3f}")
