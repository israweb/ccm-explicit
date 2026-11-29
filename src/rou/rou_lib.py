# rou_lib.py -- common pieces for the explicit Rouche theorem in growing windows (paper/formal_rouche.md).
#  (1) OuterX: the closed-form outer chain of cov_core.Outer (Lemma O + tail lemma), but on a box (c in [cl,cu], x = Im w in [xlo,xhi])
#      with the exact Im w = x (sigma = 2 c x) instead of the decoupled check sigma_b/(2 c_l) <= beta.  Gives form (b):
#        | ln Wt_n(s) - ln K_n - ln Y3_n(s) | <= L_out   for all s = a + i sigma, a in [-1/2, 3/2], sigma = 2 c x.
#  (2) Y3 pieces in cancellation-free form (A1 closed form; nu A2, nu^2 A3 through 1/s, u = w + q, L = ln(w/(1+q))).
#  (3) Y7_n at fixed points (s = 1, 40).
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, ctx, arb_poly
import cov_core as CC
import r12_chain as R
from r12_outer import sq1p
import sympy as sp
ctx.prec = 128
PI = arb.pi()
D = './'

def up(x): return arb(x.upper())
def lo(x): return arb(x.lower())

# ------------------------------------------------------------------ (1) outer chain on a (c, x)-box
class OuterX(CC.Outer):
    def chain_x(self, cl, cu, xlo, xhi, Xu, Mout):
        """outer chain from s_0 = a + i sigma, a in [-1/2,3/2], sigma in [2 cl xlo, 2 cu xhi], Im w = x in [xlo, xhi].
           returns (U_0, L_out, T+) or None.  Copy of cov_core.Outer.chain with k_s = 0, re_lo = -1/2 and xi = xhi."""
        oc = self.oc; nu_h = 1/cl
        assert xhi <= oc['beta'] + 1e-15, 'Im w beyond beta'
        sa = 2*cl*arb(xlo); sb = 2*cu*arb(xhi)
        re_lo = arb(-0.5); k_s = 0
        z1 = re_lo + 2
        r1 = (z1*z1 + sa*sa).sqrt()
        if r1 < 40: return None
        if Xu*cu/(r1*r1) > 1.5: return None
        th1 = 16*Mout/r1**4; Dp = 16*Mout/(1 - th1)
        vJ = ((2*cu*(1 + 2*nu_h) - re_lo + 8)/2).upper().ceil()
        J = k_s + max(0, int(vJ.unique_fmpz())) + 1
        xJ = re_lo + 2*(J - k_s) + 2
        t = xJ/(2*cu); xi = arb(xhi)
        assert t > 1 + nu_h and xi <= 0.5
        sl = (xJ*xJ + sa*sa).sqrt()
        th = 16*Mout/sl**4; d = th/(1 - th)
        K2, K3 = self.K2K3
        zb = 1/(t + (1 + t*t - xi*xi).sqrt())
        tm = t - nu_h; a1 = (1 + Xu)/(4*(tm*tm + 0.75).sqrt()) + 1/(4*tm) + (tm*tm + 0.25).sqrt()/(2*(tm*tm + 0.75))
        lnmb = 1/(sl - 1) + 2*zb.log() + 2*nu_h*a1 + nu_h**2/3 + 2*nu_h*K2/(t - nu_h) + 2*nu_h**2*K3/(t - nu_h)**4
        mbar = lnmb.exp()*(1 + d)
        if not mbar < 0.5: return None
        disc = (1 - mbar)**2 - 4*mbar*d
        Ust = up(2*d/((1 - mbar) + disc.sqrt()))
        Dt = 16*Mout/(1 - th)*(1/sl**4 + 1/(6*sl**3))
        Ltail = up(Dt/(1 - mbar - mbar*Ust)/(1 - Ust))
        Tp = arb(0); i = k_s
        while i < J:
            xx = re_lo + 2*(i - k_s) + 2
            l, vt = self.ell(lo(xx), up(xx + 2), sa, sb, cl, cu, Xu, Mout)
            if l < 0 and vt <= 1: break
            if l > 0: Tp += l
            i += 1
            if i - k_s > 200000: return None
        eT = Tp.exp()
        I = 1/(3*z1**3)
        I2 = PI/(4*sa**3)
        if I2 < I: I = I2
        sd = Dp*(1/r1**4 + I/2)
        smd = Dp*((1/(2*r1*r1) + I/2)/2 + (1 + 0.5/r1)/(2*r1**3))
        S = eT*(smd + (J - k_s)*Ust)
        if not S < 0.5: return None
        W0 = eT*(sd + Ust)
        U0 = up(W0/(1 - S))
        L = up(S/(1 - 2*S) + Ltail)
        return U0, L, float(Tp.upper())

def outer_for(n, beta=0.5):
    oc = CC.load_outc(beta)[n]
    return OuterX(n, oc)

# ------------------------------------------------------------------ (2) Y3 pieces
_u, _X = sp.symbols('u X')
def _polyX(expr):
    P = sp.Poly(sp.expand(sp.sympify(expr)), _u)
    out = []
    for k in range(P.degree() + 1):
        ck = sp.Poly(P.coeff_monomial(_u**k), _X)
        out.append([arb(int(sp.Rational(c).p))/int(sp.Rational(c).q) for c in reversed(ck.all_coeffs())])
    return out
def _pe(cf, x):
    r = acb(0)
    for c in reversed(cf): r = r*x + c
    return r
def _peu(cf, u, X):
    return _pe([_pe(c, X) if c else acb(0) for c in cf], u)
_A = {}
for j in (2, 3):
    dd = pickle.load(open(D + f'rou_A{j}.pkl', 'rb'))
    num = sp.expand(sp.sympify(dd['num'])/_u)            # numerator / u
    _A[j] = _polyX(num)
NUM2, NUM3 = _A[2], _A[3]

def nuA23(w, sinv, nu, X):
    """nu A2(w) + nu^2 A3(w), cancellation-free: 1/s = nu/(2w) given as sinv (acb), L = ln(w/(1+q))."""
    q = sq1p(w); u = w + q; v = u*u + 1
    L = (w/(1 + q)).log()
    t2 = _peu(NUM2, u, X)*sinv/(48*v**3) + nu*(X*X + 5)/32*L
    t3 = _peu(NUM3, u, X)*sinv*sinv/(384*u*v**6) + nu*nu*3*X*(X*X + 7)/256*L
    return t2 + t3

def A1(w, X):
    q = sq1p(w); u = w + q
    return u.log()/4 + (X - 1)/4*w.log() - X/4*(1 + q).log() - (1 + w*w).log()/4

def A1_noln(w, X):
    """A1 without the term (X-1)/4 ln w"""
    q = sq1p(w); u = w + q
    return u.log()/4 - X/4*(1 + q).log() - (1 + w*w).log()/4

def nulnnu(nu_ball, f):
    """enclosure of nu*ln(f*nu) for nu in the (positive) ball, f*nu_max < 1/e (monotone decreasing |.| -> use endpoints)"""
    a = float(nu_ball.lower()); b = float(nu_ball.upper())
    assert f*b < math.exp(-1)
    vals = []
    for v in (a, b):
        if v <= 0: vals.append(arb(0))
        else: vals.append(arb(v)*(arb(f)*arb(v)).log())
    lo_ = min(float(x.lower()) for x in vals); hi_ = max(float(x.upper()) for x in vals)
    hi_ = max(hi_, 0.0)
    return arb((lo_ + hi_)/2, (hi_ - lo_)/2*1.0000001 + 1e-300)

# ------------------------------------------------------------------ (3) Y7 at fixed s
FM = pickle.load(open(D + 'mid_formal.pkl', 'rb'))
def fa(fr): return arb(fr.numerator)/fr.denominator
def lnY7(n, s, nu):
    P = FM[n]['P']; Ps = acb(0)
    for co in reversed(P): Ps = Ps*s + fa(co)
    tot = Ps.log(); nua = acb(1)
    for a in range(1, len(FM[n]['N'])):
        nua = nua*nu
        Na = acb(0)
        for co in reversed(FM[n]['N'][a]): Na = Na*s + fa(co)
        tot += nua*Na/Ps**a
    return tot

def Xball(n, c): return R.Xball(n, c)
def dX_bound(n, c_lo): return R.dX_bound(n, c_lo)

def zeta_arb(x): return arb(x).zeta()
