# tr_cert_d.py -- certified sup E_tail(t; d) (arb branch-and-bound on [0,60] + majorant t>=60) for general d, lambda(t)^2 = max(L0, (t+ln d+4)e^{t/2}),
# L0 = max(1040, 70.2 + 7.75 ln(d/7)).  E_disp not included (needs zero-free region / a_1 of L(s,chi_d)); delta_chi(d) in tr_cert_delta.py.
import sys, math
from flint import arb, ctx
sys.path.insert(0, '.'); import tr_cert as C
ctx.prec = 200
PI, TWO_PI = C.PI, C.TWO_PI
def run(d, target_rel=1.00003):
    q = arb(d); Lq = q.log(); L0 = max(1040.0, 70.2 + 7.75*math.log(max(d, 7)/7))
    def Et(t0, t1):
        l2 = max(arb(L0), (arb(t0) + Lq + 4)*(arb(t0)/2).exp())
        T = TWO_PI*l2 - arb('0.45')
        return (arb(t1)/2).cosh()*(C.tail_zeta(T) + C.tail_chi(T, d))
    # float guess of sup
    best = 0.0
    for k in range(0, 6001):
        t = 0.01*k; best = max(best, float(Et(t, t).upper()))
    target = best*target_rel; stack = [(0.0, 60.0)]; sup = 0.0
    while stack:
        a, b = stack.pop(); v = float(Et(a, b).upper())
        if v <= target or b - a < 1e-6: sup = max(sup, v)
        else: m = (a + b)/2; stack += [(a, m), (m, b)]
    t0 = arb(60); y = t0 + Lq + 4
    g = (t0 + 2*y.log() + Lq + 2)/(4*PI*PI*y)
    eta = arb('0.45')/(TWO_PI*y*(t0/2).exp())
    tailinf = float(((1 + (-t0).exp())*g/(1 - eta) + t0*(-t0/2).exp()*2/((TWO_PI*y*(1 - eta))**2)).upper())
    return L0, best, sup, tailinf
if __name__ == '__main__':
    print("d            L0^2     sup_[0,60] E_tail (float)  certified (arb)   sup_{t>=60} E_tail <=")
    for d in (3, 7, 11, 19, 23, 31, 103, 1000003, 1000000007):
        L0, b, s, ti = run(d); print(f"{d:<12d} {L0:8.2f}   {b:.6f}   {s:.6f}   {ti:.6f}")
