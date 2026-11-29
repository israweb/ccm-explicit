# Check of the outer-zone WKB for individual modes:
#   Wt_n(s) := M_n(s) / (pi^{-s/2} Gamma(s/2)),  M_n(s) = int_0^lam psi_n(x) x^{s-1} dx
#   claim: Wt_n(s) = K_n Y_n(s) (1+O(1/c)),  Y_n = exp(c Phi(w) + A(w)), w = s/(2c),
#   Phi(w) = -w asinh w + sqrt(1+w^2) - 1,  A(w) = asinh(w)/4 + (X/4) ln(w/(1+q)) - ln(w)/4 - ln(1+w^2)/4,  X = chi_n/c,
#   K_n = psi_n(lam) e^c 2^{-1/4} (8 pi c)^{-1/2}   (exact Watson normalisation)
import sys, math, os
os.environ['ONLYH'] = '1'
sys.path.insert(0, '.')
import cert2
from flint import acb, arb, arb_poly, ctx
lam2 = float(sys.argv[1]) if len(sys.argv) > 1 else 13
prec = int(max(1000, 45*lam2 + 500)); cert2.theorem(lam2, prec=prec, Mextra=max(90, int(2.6*lam2)+50)); ctx.prec = prec
G = cert2._G; vecs = G['vecs']; Ml = G['Ml']; lam = G['lam']; c = G['c']
half = arb(1)/2
Pl = [arb_poly([1]), arb_poly([0,1])]
for n in range(1, 2*Ml-1): Pl.append((arb_poly([0,2*n+1])*Pl[n] - Pl[n-1]*n)*(arb(1)/(n+1)))
def poly_of(xx):
    pol = arb_poly([0])
    for i in range(Ml): pol = pol + Pl[2*i]*(xx[i]*(arb(2*i)+half).sqrt())
    return pol
# chi from Rayleigh quotient of the Legendre matrix (as in cert2)
def chi_of(xx):
    D = lambda i: arb(2*i)*(2*i+1) + c*c*(2*arb(2*i)*(2*i+1)-1)/((4*i+3)*(4*i-1))
    O = lambda i: c*c*(arb(2*i)+1)*(2*i+2)/((4*i+3)*((arb(4*i)+1)*(arb(4*i)+5)).sqrt())
    Jx = [D(i)*xx[i] + (O(i)*xx[i+1] if i+1 < Ml else 0) + (O(i-1)*xx[i-1] if i > 0 else 0) for i in range(Ml)]
    return sum(a*b for a, b in zip(xx, Jx))/sum(a*a for a in xx)
pi = arb.pi()
def Wt(p, s):
    # M(s) = lam^{s-1/2} sum_j p[2j]/(2j+s)
    t = acb(0)
    for j in range(Ml): t += p[2*j]/(acb(2*j)+s)
    M = (acb(lam).log()*(s-half)).exp()*t
    return M/((acb(pi)**(-s/2))*(s/2).gamma())
def lnY(s, X):
    w = s/(2*c); q = (1+w*w).sqrt(); ash = (w+q).log()
    Phi = -w*ash + q - 1
    A = ash/4 + (X/4)*(w/(1+q)).log() - w.log()/4 - (1+w*w).log()/4
    return c*Phi + A
cf = float(c.mid())
print(f"lam2={lam2} c={cf:.4f}")
for name, xx, n in (("psi0", vecs[0], 0), ("psi4", vecs[1], 4)):
    p = poly_of(xx); chi = chi_of(xx); X = chi/c
    psil = p(arb(1))/lam.sqrt()
    lnK = (psil.log() + c - arb(2).log()/4 - (8*pi*c).log()/2)
    print(f" {name}: chi/c = {float(X.mid()):.8f} (2n+1={2*n+1}),  psi(lam) = {float(psil.mid()):.6e},  psi(lam)/(c^(n/2+1/4) e^-c) = {float((psil/(c**(arb(n)/2+arb(1)/4))*c.exp()).mid()):.4f}")
    print("   x      Im z   Re ln[Wt/(K Y)]   Im ln[...]   c*|.|")
    for x in (0.05, 0.1, 0.2, 0.3, 0.5, 0.7):
        for y in (0.0, 1.0):
            z = acb(2*c*x, y); s = acb(0.5) + acb(0,1)*z
            r = Wt(p, s).log() - lnK - lnY(s, X)
            re, im = float(r.real.mid()), float(r.imag.mid()); im = (im + math.pi) % (2*math.pi) - math.pi
            print(f"   {x:.2f}   {y:.1f}   {re:+.6f}        {im:+.6f}     {cf*math.hypot(re, im):.3f}")
    for sr in (5.0, 20.0, 80.0, 300.0):   # real s
        s = acb(sr); r = Wt(p, s).log() - lnK - lnY(s, X)
        print(f"   real s={sr:6.1f}:  ln ratio = {float(r.real.mid()):+.6f}")
