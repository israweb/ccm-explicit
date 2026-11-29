# g2_common.py -- exact (p,eta)-representation of the middle-zone defect theta_7 (Lemma M.3) and arb evaluators.
#   p = nu*s, eta = 1/s.  rho_pm = Y7(s+-2)/Y7(s) = (Pt_pm(eta)/Pt(eta)) * exp( sum_a p^a [ Dpm_a(eta) + eta^{a+1}( Rt_pm_a/Pt_pm^a - Rt_a/Pt^a ) ] )
#   theta_7 = [rho_+ - (1-eta) rho_- + p(1-eta) - eta X_7(p eta)] / ((1-eta) rho_-)
import pickle
from fractions import Fraction as F
from flint import acb, arb, ctx
import sys
sys.path.insert(0, '.')
FM = pickle.load(open('./mid_formal.pkl', 'rb'))
K = len(FM[4]['N']) - 1

def trim(r):
    r = list(r)
    while len(r) > 1 and r[-1] == 0: r.pop()
    return r
def padd(a, b):
    n = max(len(a), len(b)); r = [F(0)]*n
    for i, x in enumerate(a): r[i] += x
    for i, x in enumerate(b): r[i] += x
    return trim(r)
def pmul(a, b):
    r = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] += x*y
    return trim(r)
def psc(a, k): return trim([k*x for x in a])
def pshift(a, h):
    r = [F(0)]; base = [F(1)]
    for x in a:
        r = padd(r, psc(base, x)); base = pmul(base, [F(h), F(1)])
    return r
def ppow(a, k):
    r = [F(1)]
    for _ in range(k): r = pmul(r, a)
    return r
def pdivmod(a, b):
    a = trim(a[:]); q = [F(0)]*max(1, len(a)-len(b)+1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        k = a[-1]/b[-1]; d = len(a)-len(b); q[d] = k
        a = padd(a, psc([F(0)]*d+b, -k))
        if len(a) < len(b): break
    return trim(q), a
def rev(a, deg):   # eta^deg * a(1/eta), a of degree <= deg
    a = list(a) + [F(0)]*(deg+1-len(a))
    return trim(a[:deg+1][::-1])

def build(n):
    P = [F(x) for x in FM[n]['P']]; dP = len(P)-1
    Pt = rev(P, dP); Ptp = rev(pshift(P, 2), dP); Ptm = rev(pshift(P, -2), dP)
    data = dict(n=n, Pt=Pt, Ptp=Ptp, Ptm=Ptm, terms=[], kap=[F(x) for x in FM[n]['kap']])
    for a in range(1, K+1):
        Na = [F(x) for x in FM[n]['N'][a]]
        Pa = ppow(P, a)
        Q, R = pdivmod(Na, Pa)            # L_a = Q + R/P^a
        # polynomial-part differences: Q(s+-2)-Q(s) = sum_b d_b s^b, b<=a  ->  p^a eta^{a-b}
        D = {}
        for sg in (1, -1):
            d = padd(pshift(Q, 2*sg), psc(Q, -1))
            assert len(d)-1 <= a, (n, a, len(d))
            D[sg] = [F(0)]*(a+1)
            for b, x in enumerate(d): D[sg][a-b] += x      # coefficient of eta^{a-b}
        dR = a*dP - 1 if dP > 0 else 0
        if dP > 0 and any(R):
            assert len(R)-1 <= dR
            Rt = rev(R, dR); Rtp = rev(pshift(R, 2), dR); Rtm = rev(pshift(R, -2), dR)
        else:
            Rt = Rtp = Rtm = [F(0)]
        data['terms'].append(dict(a=a, Dp=D[1], Dm=D[-1], Rt=Rt, Rtp=Rtp, Rtm=Rtm))
    return data

def to_arb(poly): return [arb(x.numerator)/x.denominator for x in poly]
def horner(coefs, x):
    r = acb(0)
    for co in reversed(coefs): r = r*x + co
    return r
from flint import acb_poly
def peval(coefs, x):
    # centred evaluation (tight enclosure for balls): f(m + d) = [f o (m + X)](d)
    if x.rad() == 0 or len(coefs) <= 1: return horner(coefs, x)
    m = acb(x.real.mid(), x.imag.mid())
    return acb_poly(coefs)(acb_poly([m, 1]))(x - m)

class Theta7:
    def __init__(self, n):
        d = build(n); self.n = n
        self.Pt, self.Ptp, self.Ptm = to_arb(d['Pt']), to_arb(d['Ptp']), to_arb(d['Ptm'])
        self.T = [dict(a=t['a'], Dp=to_arb(t['Dp']), Dm=to_arb(t['Dm']), Rt=to_arb(t['Rt']), Rtp=to_arb(t['Rtp']), Rtm=to_arb(t['Rtm'])) for t in d['terms']]
        self.kap = to_arb(d['kap'])
        self.dP = len(d['Pt'])-1
    def rho(self, p, eta):
        horner = peval
        Pt = horner(self.Pt, eta); Ptp = horner(self.Ptp, eta); Ptm = horner(self.Ptm, eta)
        cp = [acb(0)]; cm = [acb(0)]
        for t in self.T:
            a = t['a']
            ep = horner(t['Dp'], eta); em = horner(t['Dm'], eta)
            if self.dP > 0:
                ea1 = eta**(a+1); Rt = horner(t['Rt'], eta)/Pt**a
                ep += ea1*(horner(t['Rtp'], eta)/Ptp**a - Rt)
                em += ea1*(horner(t['Rtm'], eta)/Ptm**a - Rt)
            cp.append(ep); cm.append(em)
        lp = peval(cp, p); lm = peval(cm, p)          # polynomials in p, centred evaluation
        return (Ptp/Pt)*lp.exp(), (Ptm/Pt)*lm.exp()
    def X7(self, p, eta):
        nu = p*eta; r = acb(2*self.n+1); nua = acb(1)
        for a in range(1, len(self.kap)):
            nua = nua*nu; r -= self.kap[a]*nua
        return r
    def theta(self, p, eta):
        rp, rm = self.rho(p, eta)
        return (rp - (1-eta)*rm + p*(1-eta) - eta*self.X7(p, eta))/((1-eta)*rm)
    def G(self, p, eta):            # Y7(s)/((s-1)Y7(s-2)) * s  = 1/((1-eta) rho_-)
        rp, rm = self.rho(p, eta)
        return 1/((1-eta)*rm)
