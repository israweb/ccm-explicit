# rev_rou_delta.py -- revision of Theorem 5.4(3): delta(lam) as a certified step function.
#  On each step [lam1^2, lam2^2] (ratio 1.02) we use the POINTWISE bound  -ln eps_Pi >= Ve(lam) >= Ve(lam1)
#  (Ve = pi Th(1/2) lam^2 - 2 ln lam^2 - 1.5, certified by rev_rou_box.py) and Lemma Delta for f(s) = (s-1) zeta(s),
#  m = |f(b)| >= (zeta(4)/zeta(2)) |b-1| = (pi^2/15)|b-1| (exact constant LZ4 in rou_assemble), t_e in [10, c2]
#  (rou_assemble.delta_bound; r1 in {2,2.5,3,4,5,6}, rho2 = f (r + r1), f in {1.5,...,8}).
#  Tail c >= 1e12: crude bound valid for all t_e <= c,  ln delta <= ln r1 + N(c)/nbar(c),
#     N(c) = ln|s*-1|max + (k-1) ln Mf(c) - k ln m(10) - Ve(c),  nbar(c) = (ln Mf(c) - ln m(10))/ln(rho2/(r+r1)),
#  N/nbar is decreasing in c for c >= 1e12 (|N| grows linearly, nbar logarithmically); evaluated at c = 1e12.
import sys, math, pickle
sys.path.insert(0, '.')
from flint import arb, ctx
import rou_assemble as RA
ctx.prec = 120
PI = arb.pi(); TWO_PI = 2*math.pi; TH12 = RA.phi(arb('0.5'))
D = './'
def Ve(l2): l2 = arb(l2); return float((PI*TH12*l2 - 2*l2.log() - arb('1.5')).lower())

if __name__ == '__main__':
    log = open(D + 'rev_rou_delta.log', 'w')
    def P(s): print(s, flush=True); log.write(s + '\n'); log.flush()
    steps = []; l1 = 100.0; LMAX = 1e12/TWO_PI
    while l1 < LMAX:
        l2 = min(l1*1.02, LMAX)
        dl = RA.delta_bound(Ve(l1), l2*TWO_PI)
        steps.append((l1, l2, dl[0])); l1 = l2
    mono = all(steps[i+1][2] <= steps[i][2] for i in range(len(steps) - 1))
    P(f"{len(steps)} steps on [100, {LMAX:.5g}], ratio 1.02; ln delta non-increasing along steps: {mono}")
    # tail
    r = 1.5; best = None; c = 1e12
    for r1 in (2.0, 2.5, 3.0):
        k = (r1 + r)/(r1 - r)
        for fac in (1.5, 2.0, 2.718281828, 3.5):
            rho2 = fac*(r + r1)
            lnMf = RA.lnMf_disc(c, rho2); lnm = RA.LZ4 + arb(101).sqrt().log()
            nbar = (lnMf - lnm)/(arb(rho2)/(r + r1)).log()
            N = (arb(0.25) + arb(c)**2).sqrt().log() + (k - 1)*lnMf - k*lnm - arb(Ve(c/TWO_PI))
            v = math.log(r1) + float((N/nbar).upper())
            if best is None or v < best[0]: best = (v, r1, rho2)
    P(f"tail lam^2 >= {LMAX:.5g}: ln delta <= {best[0]:.6g} (r1={best[1]}, rho2={best[2]:.2f})")
    pts = [100, 200, 500, 1000, 1e4, 1e5, 1e10]
    for X in pts:
        Y = max(s[2] for s in steps if s[1] > X)
        P(f"lam^2 >= {X:g}: ln delta <= {Y:.6g}")
    P(f"lam^2 in [100,105]: ln delta <= {max(s[2] for s in steps if s[0] < 105):.6g}")
    pickle.dump(dict(steps=steps, tail=best), open(D + 'rev_rou_delta.pkl', 'wb'))
    # closed form check: ln delta <= -0.21 lam^2 / ln lam^2 for lam^2 >= 1000 (steps: right end; tail: c = 1e12 ... 1e100)
    kap = min(-s[2]*math.log(s[1])/s[1] for s in steps if s[0] >= 1000*0.98)
    P(f"finite steps, lam^2 >= 1000: min (-ln delta) ln lam^2 / lam^2 = {kap:.5f}")
    r1, rho2 = 2.0, 9.51; k = (r1 + r)/(r1 - r)
    for e in range(12, 101, 4):
        c = 10.0**e
        lnMf = RA.lnMf_disc(c, rho2); lnm = RA.LZ4 + arb(101).sqrt().log()
        nbar = (lnMf - lnm)/(arb(rho2)/(r + r1)).log()
        N = (arb(0.25) + arb(c)**2).sqrt().log() + (k - 1)*lnMf - k*lnm - arb(Ve(c/TWO_PI))
        v = math.log(r1) + float((N/nbar).upper()); l2 = c/TWO_PI
        P(f"  tail c=1e{e}: (-ln delta) ln lam^2/lam^2 >= {-v*math.log(l2)/l2:.5f}")
