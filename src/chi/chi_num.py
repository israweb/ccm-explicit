# Certified enclosures of chi_n(c), n=0,4, by Sturm bisection on the infinite Legendre Jacobi matrix
# (same matrix and tail lemma as cert2.py, written for general c), and comparison with X7 and the theorem bounds.
import sys, math
from flint import arb, ctx
ctx.prec = 400
KAP = {4: [(43,4),(207,16),(2715,64),(197577,1024),(4339005,4096),(216721017,32768),(5961939375,131072)],
       0: [(3,4),(3,16),(15,64),(453,1024),(4425,4096),(104613,32768),(1442595,131072)]}
def X7(n, c):
    nu = 1/arb(c); return (2*n+1) - sum(arb(p)/arb(q)*nu**(a+1) for a,(p,q) in enumerate(KAP[n]))
def make(c):
    c = arb(c); Ml = int(float(c.mid())/2) + 120; K2 = Ml + 60
    D = [arb(2*i)*(2*i+1) + c*c*(2*arb(2*i)*(2*i+1)-1)/((4*i+3)*(4*i-1)) for i in range(K2+1)]
    O = [c*c*(arb(2*i)+1)*(2*i+2)/((4*i+3)*((arb(4*i)+1)*(arb(4*i)+5)).sqrt()) for i in range(K2+1)]
    def sturm(mu):   # number of even eigenvalues chi_{2k} < mu  (cert2 tail lemma)
        neg = 0; p = D[0]-mu
        for i in range(K2):
            if p < 0: neg += 1
            elif not (p > 0): return None
            p = D[i+1]-mu - O[i]*O[i]/p
        k = arb(2*(K2+1))
        if not (p > O[K2]) or not (k*(k+1) - c*c/((2*k-1)**2-4) > mu): raise RuntimeError("tail")
        return neg
    return sturm
def enclose(n, c, its=110):
    sturm = make(c); idx = n//2; x7 = X7(n, c)*c
    lo, hi = x7 - 1, x7 + 1
    assert sturm(lo) == idx and sturm(hi) == idx+1
    for _ in range(its):
        mid = (lo+hi)/2; s = sturm(mid)
        if s is None: break
        if s <= idx: lo = mid
        else: hi = mid
    return lo, hi
if __name__ == "__main__":
    cs = [40, 60, 81.68, 100, 125.66, 150, 188.5, 200, 300, 400, 500, 700, 1000]
    Cb = {0: (4.4497, 666.9), 4: (3521.1, 9.0766e6)}   # c0 = 40 (n=0), 150 (n=4)
    for n in (0, 4):
        print(f"n={n}:   c   |  c^8*(chi/c - X7)  |  certified width of c^8*dX  | bound c^8*min(C4 c^-4, C8 c^-8) (c>=c0)")
        for c in cs:
            lo, hi = enclose(n, c)
            d_lo = (lo/c - X7(n,c))*arb(c)**8; d_hi = (hi/c - X7(n,c))*arb(c)**8
            c0 = 40 if n == 0 else 150
            b = min(Cb[n][0]*c**4, Cb[n][1]) if c >= c0 else float('nan')
            print(f"  {c:8.2f} | {float(d_lo.mid()):+.6e} | [{float(d_lo.lower()):+.6e}, {float(d_hi.upper()):+.6e}] | {b:.3e}")
        sys.stdout.flush()
