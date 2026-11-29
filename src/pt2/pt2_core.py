# pt2_core.py -- closed-form rigorous cover (cov_core.Mid) for the partner mode n = 1 (formal_partner2.md, section 3).
#  Registers n = 1 in r12_chain / cov_core without touching the zeta files:
#   C[1]: X0 = 3, middle constants (M*, G from pt1_Mstar.log / pt1_G.log / pt2_const_M.log; A, B, Cc, K0 from pt2_const_P.log);
#   K2K3[1] (pt2_const_O.log), outer constants Lemma O (pt2_outer_consts_<beta>.log), junction majorant pt2_junction_1.pkl,
#   dX_bound / Xball from Theorem E^(1), middle profile MidMuOdd (gauge identity, pt2_lib).
#  MidOdd.junction adds the Stirling remainder G = ln g - ln ghat:  dD += 2 eG(r_min),  spread += eG(|s_N|) + eG(40).
import sys, re, math, pickle
sys.path.insert(0, '.')
from flint import arb, acb, arb_poly
import r12_chain as R
import cov_core as CC
from pt2_lib import MidMuOdd, eG, dX_bound1, FM1, fa
D = './'

def load_consts1():
    mid = {0.5: dict(M=0.029228, G=1.8489)}                       # pt1_Mstar.log: M*_1 <= 0.0292272;  pt1_G.log: G_1 <= 1.8488
    txt = open(D + 'pt2_const_P.log').read()
    for m in re.finditer(r"P n=1 rho=([\d.]+):.*?\n\s+A = ([\d.e+-]+),\s+B = ([\d.e+-]+),\s+Cc = ([\d.e+-]+),\s+K0 = ([\d.e+-]+)", txt):
        rho = float(m.group(1)); mid.setdefault(rho, {}).update(A=float(m.group(2)), B=float(m.group(3)), Cc=float(m.group(4)), K0=float(m.group(5)))
    try:
        txt = open(D + 'pt2_const_M.log').read()
        for m in re.finditer(r"M n=1 rho=([\d.]+):.*?M\*_1 <= ([\d.e+-]+)", txt):
            mid.setdefault(float(m.group(1)), {})['M'] = float(m.group(2))
        Gs = [float(x) for x in re.findall(r"G_1\(rho=0.6\) = .*? <= ([\d.e+-]+)", txt)]
        if Gs: mid[0.6]['G'] = min(Gs)
    except FileNotFoundError: pass
    mid = {k: v for k, v in mid.items() if all(x in v for x in ('M', 'G', 'A', 'B', 'Cc', 'K0'))}
    R.C[1] = dict(X0=3, mid=mid, G2=None, Mout=None)
    m = re.search(r"K2 = a_2 <= ([\d.e+-]+),\s+K3 = a_3 0.602\^4 <= ([\d.e+-]+)", open(D + 'pt2_const_O.log').read())
    R.K2K3[1] = (float(m.group(1)), float(m.group(2)))
load_consts1()

_dX = R.dX_bound
def dX_bound(n, c_lo): return dX_bound1(c_lo) if n == 1 else _dX(n, c_lo)
R.dX_bound = dX_bound; CC.dX_bound = dX_bound
_Xb = R.Xball
def Xball(n, c):
    if n != 1: return _Xb(n, c)
    nu = 1/c; X = arb(3); nua = arb(1)
    for a in range(1, len(FM1['kap'])):
        nua = nua*nu; X -= fa(FM1['kap'][a])*nua
    dX, _ = dX_bound1(float(c.lower()))
    return acb(arb(X.mid(), float(X.rad()) + dX*1.0000001))
R.Xball = Xball; CC.Xball = Xball
_lo = CC.load_outc
def load_outc(beta):
    d = _lo(beta)
    for line in open(D + f'pt2_outer_consts_{beta:g}.log'):
        m = re.match(r"OUTC n=1 beta=[\d.]+: K1 <= ([\d.e+-]+), K2 <= ([\d.e+-]+), K3 <= ([\d.e+-]+), kap0 >= ([\d.e+-]+), kap1 <= ([\d.e+-]+), min Re q\^-3 >= ([\d.e+-]+)", line)
        if m:
            v = [float(m.group(i)) for i in range(1, 7)]; assert v[5] > 0
            d[1] = dict(K1=arb(v[0]), K2=arb(v[1]), K3=arb(v[2]), kap0=arb(v[3]), kap1=arb(v[4]), beta=beta)
    return d
CC.load_outc = load_outc
_Phi2 = CC.Phi2
class Phi2Odd(_Phi2):
    def __init__(self):
        J = pickle.load(open(D + 'pt2_junction_1.pkl', 'rb'))
        self.rp, self.re, self.T = J['rp'], J['re'], J['T']
        coef = J['coef']; nb = len(coef[0])
        self.polys = [arb_poly([arb(coef[a][b]) for a in range(len(coef))]) for b in range(nb)]
        P0 = [self.polys[0][k] for k in range(self.polys[0].length())]; P0[0] = arb(0); P0[1] = arb(0)   # Lemma J0 (pt2_const_J.log)
        self.polys[0] = arb_poly(P0)
        P1 = [self.polys[1][k] for k in range(self.polys[1].length())]; P1[0] = arb(0); self.polys[1] = arb_poly(P1)
CC.Phi2 = lambda n: Phi2Odd() if n == 1 else _Phi2(n)
_MM = CC.MidMu
CC.MidMu = lambda n: MidMuOdd() if n == 1 else _MM(n)

class MidOdd(CC.Mid):
    def __init__(self, Mout, beta):
        super().__init__(1, Mout, beta)
    def junction(self, N, re0, sig, cl, cb, Xb, dXa, Uo):
        UN, spread = super().junction(N, re0, sig, cl, cb, Xb, dXa, Uo)
        r1 = abs(acb(re0 + 2*N, sig)).lower(); r2 = abs(acb(re0 + 2*N + 2, sig)).lower()
        rmin = r1 if r1 < r2 else r2
        assert rmin > 4          # eG valid for |s| > 2, Re s >= -1/2
        UN = CC.up((1 + UN)*(2*eG(rmin)).exp() - 1)
        spread = CC.up(spread + eG(r1) + eG(40))
        return UN, spread
    def ray(self, ca, cbv, sa_, sb_, **kw):
        assert dX_bound1(ca)[1], 'Theorem E^(1) needs c >= 60'
        assert ca >= 62.5, 'M_out^(1) needs X in [2.95, 3], c >= 62.5'
        kw.setdefault('rhos', tuple(sorted(R.C[1]['mid'])))
        return super().ray(ca, cbv, sa_, sb_, **kw)

if __name__ == '__main__':
    import time
    lam2 = float(sys.argv[1]); Mout = float(sys.argv[2]) if len(sys.argv) > 2 else 18.39
    beta = float(sys.argv[3]) if len(sys.argv) > 3 else 0.35
    print('C[1] =', R.C[1], ' K2K3 =', R.K2K3[1])
    M = MidOdd(Mout, beta); ca = 2*math.pi*lam2; cbv = ca*1.05
    for sg in (6, 8, 10, 15, 20, 40, 80, 150, 300):
        if sg*1.04 > min(10*math.sqrt(ca), 0.999*ca): break
        t0 = time.time(); r = M.ray(ca, cbv, sg, sg*1.04)
        print(sg, r, f'{time.time()-t0:.2f}s', flush=True)
