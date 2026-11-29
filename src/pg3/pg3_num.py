# pg3_num.py -- numerical check of Theorem G3^(1) / Corollary G3.5^(1) at lambda^2 = 13, 20, 30 (d = 7), formal_partner_G3.md sec. 6.
import sys, math, json
sys.path.insert(0, '.')
import mpmath as mp
from flint import arb, acb, ctx
from pt1_mode import Odd
mp.mp.dps = 30
W0 = 2**0.25*math.sqrt(math.pi); a1 = 15/(512*math.pi**2)
def Wm(z, eps): return W0*(1 + eps*(z*z/16 - 3/32)/math.pi)/math.sqrt(1 + eps**2*a1)
def S(x): x = mp.mpc(x); return 2*(x*mp.asin(x) + mp.sqrt(1 - x*x) - 1)
def S1d(x): x = mp.mpc(x); return -0.75*mp.log((1 + mp.sqrt(1 - x*x))/2) - 0.25*mp.log(1 - x*x)
def pred(z, lam2): x = z/(4*math.pi*lam2); return math.log(W0) + math.pi*lam2*S(x) + S1d(x)
def invg1(s): s = mp.mpc(s); return mp.pi**((s + 1)/2)/mp.gamma((s + 1)/2)
gapc = json.load(open('./pg3_gap.json'))
ZS = [0, 1+1j, 2+0.5j, 3.5+1j, 5+1j, 6+1j, 6-1j, 6, 0.5j, 1j, 4-0.7j]
d = 7
res = {}
for lam2 in (13, 20, 30):
    O = Odd(lam2); c = 2*math.pi*lam2; eps = 1/lam2
    ctx.prec = 200
    import pg3_const as PC
    D1 = min(cl['D1'] for cl in gapc if cl['a'] <= c <= cl['b'])
    k = PC.constants(arb(1)/lam2, arb(D1), arb(lam2).sqrt())
    K = float(k['K'].upper()); kap = float(k['kappa'].upper())
    ctx.prec = O.prec
    print(f"lambda^2={lam2}: X_1 = chi_1/c = {float(O.X.mid()):.10f};  certified Delta_1 >= {D1:.3f};  N(u)+t_l over c_1 <= {K:.4e} = {K/eps**2:.4f} eps^2;  kappa <= {kap:.2e}")
    print("   z        | |R_act|/eps^2 | pointwise bound/eps^2 | ratio   | lam^2 (lnW - pred)        | lam^4 (lnW - pred + 3/(32 pi lam^2))")
    for z in ZS:
        z = complex(z)
        Wd = complex(O.W(acb(z.real, z.imag), d=d))          # W^(7)
        Wc = math.sqrt(d)*Wd
        R = Wc - Wm(z, eps)
        s = 0.5 + 1j*z
        bnd = float(K*0.5*(abs(invg1(s)) + abs(invg1(1 - s))) + kap*abs(Wm(z, eps)))
        L = complex(mp.log(Wc) - pred(z, lam2))
        L2 = L + 3/(32*math.pi*lam2)
        res[(lam2, str(z))] = (abs(R)/eps**2, bnd/eps**2, L*lam2, L2*lam2**2)
        print(f"   {str(z):9s}| {abs(R)/eps**2:.5f}      | {bnd/eps**2:.3f}               | {abs(R)/bnd:.2e} | {L.real*lam2:+.6f}{L.imag*lam2:+.6f}i | {L2.real*lam2**2:+.6f}{L2.imag*lam2**2:+.6f}i", flush=True)
print(f"\nlimits: -3/(32 pi) = {-3/(32*math.pi):.6f};   -9/(128 pi^2) = {-9/(128*math.pi**2):.6f}")
# d-independence spot check
O = Odd(13)
for dd in (3, 7, 11):
    print(f"d={dd}: sqrt(d) W^(d)(1+i) =", complex(math.sqrt(dd)*complex(O.W(acb(1, 1), d=dd))))
