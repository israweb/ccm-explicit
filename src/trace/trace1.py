# Trace functional of our operator vs the proof's function: J(t) = sum over real zeros z>0 of F_lam: 2 cos(t z)/(1/4+z^2)
# compared with (G(x) - ln 2pi)/sqrt(x) = sum_gamma 2cos(gamma t)/(1/4+gamma^2) + small,  x = e^t.
import math, mpmath as mp
from flam2 import FL2, fl
from flint import arb
lam2 = 13; f = FL2(lam2); edge = 4*math.pi*lam2
F = lambda z: fl(f.Fr(z))
zs = []; z = 0.5; step = 0.05; prev = F(z)
while z < edge*0.98:
    z2 = z + step; cur = F(z2)
    if prev*cur < 0:
        a, b, fa = z, z2, prev
        for _ in range(60):
            m = (a+b)/2; fm = F(m)
            if fa*fm <= 0: b = m
            else: a, fa = m, fm
        zs.append((a+b)/2)
    z, prev = z2, cur
gam = [float(mp.zetazero(n).imag) for n in range(1, len(zs)+40) if float(mp.zetazero(n).imag) < edge*0.98]
print(f"real zeros of F_lam below 0.98*edge: {len(zs)}, zeta zeros there: {len(gam)}; max |z_k - gamma_k| = {max(abs(a-b) for a,b in zip(zs,gam)):.2e}")
def vonM(n):
    for p in range(2, int(n**0.5)+1):
        if n % p == 0:
            m = n
            while m % p == 0: m //= p
            return math.log(p) if m == 1 else 0.0
    return math.log(n) if n > 1 else 0.0
def G(x): return sum(vonM(n)*(x/n-1) for n in range(2, int(x)+1)) - x*math.log(x) + (1+0.5772156649015329)*x
L = math.log(lam2)
for t in [0.5*L, L, 1.5*L, 2*L, 3*L, 4*L]:
    x = math.exp(t)
    J = sum(2*math.cos(t*z)/(0.25+z*z) for z in zs)
    Jz = sum(2*math.cos(t*g)/(0.25+g*g) for g in gam)
    P = (G(x) - math.log(2*math.pi))/math.sqrt(x)
    print(f"t = {t/L:.1f}L (x = {x:.0f}): operator trace {J:+.6f}, same with zeta zeros {Jz:+.6f}, primes side {P:+.6f}; trunc tail bound ~ {2*sum(1/(g*g) for g in [edge+k for k in range(1)])*edge*math.log(edge)/(2*math.pi):.4f}")
