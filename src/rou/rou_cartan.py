# rou_cartan.py -- Lemma Z (paper/formal_rouche.md, section 2): explicit lower bound for |zeta| (resp. |L(s,chi)|, chi primitive mod q)
#  on a horizontal segment {sigma + i T' : 1/2 <= sigma <= 3/2} at some height T' in [T, T + h].
#  Ingredients (all standard, stated exactly in the paper):
#   (C) Cartan's lemma in Levin's form (Levin, Distribution of zeros of entire functions, Ch. I, Sec. 8, Thm 11):
#       f holomorphic in |z| <= 2eR, f(0) = 1, 0 < eta <= 3e/2  =>  ln|f(z)| > -H(eta) ln M_f(2eR) for |z| <= R outside
#       exceptional discs with sum of radii <= 4 eta R;  H(eta) = 2 + ln(3e/(2 eta)).
#   (E) |zeta(s0)|, |L(s0)| >= zeta(2a)/zeta(a) for Re s0 = a > 1 (Euler product).
#   (Ra) Rademacher (Math. Z. 72 (1959)), for -eta' <= sigma <= 1 + eta', 0 < eta' <= 1/2:
#        |zeta(s)| <= 3 |(1+s)/(1-s)| (|1+s|/2pi)^{(1+eta'-sigma)/2} zeta(1+eta');
#        |L(s,chi)| <= (q|1+s|/2pi)^{(1+eta'-sigma)/2} zeta(1+eta')  (chi primitive mod q > 1).
#   (FE) for sigma < 1:  |zeta(s)| <= 2 (|1-s|/2pi)^{1/2-sigma} e^{1/(6|1-s|)} |zeta(1-s)|, and the same with q|1-s| for L
#        (functional equation + Stirling with Olver's remainder |mu(z)| <= sec^2(arg z/2)/(12|z|), Re z > 0).
#  Choice: centre s0 = a + i(T + h/2), R = sqrt((a-1/2)^2 + h^2/4), eta = h/(8R)*(1-1e-9): the segment at height T' avoids the
#  exceptional discs for some T' in [T, T+h] (their t-projections have total length <= 8 eta R < h).
#  Output: ln|zeta(sigma+iT')| >= (1+H) ln(zeta(2a)/zeta(a)) - H ln Mbar(T),  Mbar = explicit majorant of |zeta| on |s - s0| <= 2eR.
import sys, math
from flint import arb, ctx
ctx.prec = 100
PI = arb.pi(); E = arb(1).exp()
z32 = arb(1.5).zeta()

def lnM(T, a, h, q=1):
    """upper bound of ln max |zeta| (q=1) or |L| (q>1) over the disc |s - s0| <= 2eR, s0 = a + i(T + h/2)"""
    R = ((arb(a) - 0.5)**2 + arb(h)**2/4).sqrt(); rho = 2*E*R
    smin = arb(a) - rho; tmax = arb(T) + arb(h)/2 + rho; tmin = arb(T) + arb(h)/2 - rho
    assert tmin > 2
    cands = [z32.log()]                                   # sigma >= 3/2
    # Rademacher piece, max at sigma = -1/2 (exponent (3/2 - sigma)/2 = 1), |1+s| <= sqrt(2.5^2 + tmax^2)
    s1 = (arb(6.25) + tmax**2).sqrt()
    if q == 1: cands.append((3*s1/tmin).log() + (s1/(2*PI)).log() + z32.log())
    else: cands.append((q*s1/(2*PI)).log() + z32.log())
    if smin < -0.5:
        m1 = ((1 - smin)**2 + tmax**2).sqrt()
        cands.append(arb(2).log() + (0.5 - smin)*(q*m1/(2*PI)).log() + 1/(6*tmin) + z32.log())
    m = cands[0]
    for c_ in cands[1:]:
        if c_ > m or not c_ < m: m = arb(max(float(m.upper()), float(c_.upper())))
    return arb(m.upper()), float(smin.mid())

def zlb(T, a, h, q=1):
    R = ((arb(a) - 0.5)**2 + arb(h)**2/4).sqrt()
    eta = arb(h)/(8*R)*(1 - arb(1e-9))
    H = 2 + (3*E/(2*eta)).log()
    lz0 = (arb(2*a).zeta()/arb(a).zeta()).log()
    lM, smin = lnM(T, a, h, q)
    # ln|zeta(s)| >= ln|zeta(s0)| - H (ln M - ln|zeta(s0)|) = (1+H) ln|zeta(s0)| - H ln M   (monotone in both)
    return arb(((1 + H)*lz0 - H*lM).lower()), float(H.mid()), smin

if __name__ == '__main__':
    # the parameters of the paper (Lemma 5.2): a = 1.033, h = 0.45, eta = (1 - 1e-9) h/(8R)
    a, h = 1.033, 0.45
    R = ((arb(a) - 0.5)**2 + arb(h)**2/4).sqrt()
    print(f"paper parameters a={a}, h={h}:  R = {R.str(8)},  2eR = {(2*E*R).str(8)},  eta = (1-1e-9) h/(8R) = {(arb(h)/(8*R)*(1-arb(1e-9))).str(8)}")
    v, H, smin = zlb(600, a, h); B = H*(0.5 - smin)
    print(f"H = {H:.6f}, sigma_min = {smin:.5f}, slope B = H (1/2 - sigma_min) = {B:.6f}")
    for T in (600, 1e3, 1e4, 1e6, 1e9, 1e12, 1e20, 1e40):
        v, _, _ = zlb(T, a, h); print(f"  T={T:.0e}: ln|zeta| >= {float(v.lower()):.4f};  -ln zlb - B ln(T/2pi) = {-float(v.lower()) - B*math.log(T/(2*math.pi)):.4f}")
    for q in (3, 7, 11, 19, 23):
        v, H, smin = zlb(600, a, h, q=q)
        print(f"  q={q}: T=600: -ln zlb - B ln(qT/2pi) = {-float(v.lower()) - B*math.log(q*600/(2*math.pi)):.4f}")
