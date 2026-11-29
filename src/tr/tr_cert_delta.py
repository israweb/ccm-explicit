# tr_cert_delta.py -- delta_chi(lambda, d) for general prime d = 3 (mod 4): Lemma Delta (arb, as rou_passemble.delta_L) fed with
# the margin eps(lambda,d) >= eps(lambda,7) - 15.49 ln(d/7)_+ - 0.6   (d-dependence inequality of formal_partner_sew s.5.2: checked for d=3,11,19,23,10^6+3, NOT proved).
import sys, math, re
from flint import arb, ctx
ctx.prec = 100
PI = arb.pi(); LZ4 = (arb(4).zeta()/arb(2).zeta()).log()
def lnMf_L(t, rho2, d, b_re=2.0):
    z32 = arb(1.5).zeta().log()
    bm1 = (arb(b_re - 1)**2 + arb(t)**2).sqrt() + rho2; bp1 = (arb(b_re + 1)**2 + arb(t)**2).sqrt() + rho2
    smin = arb(b_re) - rho2
    c2 = max(arb(0), (d*bp1/(2*PI)).log())
    c3 = arb(2).log() + arb(1)/9 + max(arb(0), (0.5 - smin)*(d*bm1/(2*PI)).log()) if smin < -0.5 else arb(-1e9)
    return z32 + arb(max(0.0, float(c2.upper()), float(c3.upper())))
def delta_L(lneps_neg, cmax, d):
    best = None; r = 1.5
    for r1 in (2.0, 2.5, 3.0, 4.0, 5.0):
        k = (r1 + r)/(r1 - r)
        for fac in (1.5, 2.0, 2.718281828, 3.5, 5.0):
            rho2 = fac*(r + r1); worst = None; t1 = 0.0
            while t1 < cmax:
                t2 = min(cmax, max(16.0, t1*2))
                lnMf = lnMf_L(t2, rho2, d); lnm = LZ4
                n = (lnMf - lnm)/(arb(rho2)/(r + r1)).log()
                num = -arb(lneps_neg) + (k - 1)*lnMf - k*lnm
                val = float('inf') if not num < 0 else math.log(r1) + float((num/n).upper())
                worst = val if worst is None or val > worst else worst
                t1 = t2
            if best is None or worst < best[0]: best = (worst, r1, rho2)
    return best
def rows(d):
    cur = None; R = []
    for ln in open('./rou_passemble.log'):
        m = re.match(r'=== d = (\d+)', ln)
        if m: cur = int(m.group(1)); continue
        mm = re.search(r'(-?[\d.]+) \(r1=', ln); f = ln.split()
        if cur == d and mm and len(f) > 8: R.append((float(f[0]), float(f[1]), float(f[6]), float(mm.group(1))))
    return R
R7 = rows(7)
def delta_general(d, shift_on=True, picks=None):
    out = []
    for (lo, hi, eps7, ld7) in R7:
        if picks and not any(lo <= p <= hi for p in picks): continue
        shift = (15.49*max(0.0, math.log(d/7)) + 0.6) if shift_on else 0.0
        cmax = 2*math.pi*hi if hi != float('inf') else 2*math.pi*lo*10
        out.append((lo, hi, delta_L(eps7*(1 - 1e-3) - shift, cmax, d)[0]))   # 1e-3 relative slack: log prints eps to 4 digits
    return out
if __name__ == '__main__':
    picks = [1040, 2000, 1e4, 1e5, 1e6]
    import itertools
    print("lam2_box        ln delta_chi(lam,d) [general-d bound] vs arb log value (if d in list)")
    for d in (3, 7, 11, 19, 23, 31, 103, 1000003, 10**9 + 7 if False else 1000000007):
        if d % 4 != 3: continue
        log = {(r[0], r[1]): r[3] for r in rows(d)}
        g = delta_general(d, picks=picks)
        for lo, hi, v in g:
            ref = log.get((lo, hi))
            print(f"d={d:<10d} [{lo:g},{hi:g}]  general {v:10.3f}   log {ref}")
