# thm_poisson2.py -- same as thm_poisson.py, with Euler-Maclaurin summation in nsum (smooth terms) for higher accuracy.
import mpmath as mp
import thm_poisson as T
mp.mp.dps = 30
def RG_direct(s):
    lam = T.lam
    def term(N):
        a, b = lam/(N+1), lam/N
        return N*(b**s - a**s)/s - (N*(N+1)*(2*N+1)/(2*lam**2))*(b**(s+2) - a**(s+2))/(s+2)
    return mp.nsum(term, [T.L2, mp.inf], method='euler-maclaurin')
for s in (mp.mpc(2, 0.7), mp.mpc(0.5, 3), mp.mpc(0.5, 0), mp.mpc(1.2, -2), mp.mpc(0.2, 1)):
    rg = RG_direct(s); t0 = -T.h0*T.lam**(-s)/(2*s); Gs = T.G(s)
    out = []
    for sh in (1, 2): out.append(abs(rg - (t0 + T.J(s, sh) + Gs)))
    print("s=%-12s |R_G|=%.4e   residual with v^(-s-1): %.2e   with v^(-s-2): %.2e" % (mp.nstr(s, 3), abs(rg), out[0], out[1]))
