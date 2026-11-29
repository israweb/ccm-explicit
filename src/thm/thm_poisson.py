# thm_poisson.py -- toy test of the Poisson representation of R_G (Lemma 5.1) and of the Euler-Maclaurin
# representation (Lemma 4.4).  Toy h(x) = 1 - 3x^2/lam^2 on [-lam,lam] (int h = 0, h(0)=1, h(lam)=-2), lam^2 = 3.
# R_G(s) := int_0^{1/lam} u^{s-1} sum_{n>=1} h(nu) du.
# Claim:  R_G(s) = -h(0) lam^{-s}/(2s) + J(s) + G(s),
#   J(s) = (h(lam)/pi) int_lam^oo v^{-s-1} saw(2 pi lam v) dv,  G(s) = int_lam^oo v^{-s} sum_m g(mv) dv,
#   hhat(y) = h(lam) sin(2 pi lam y)/(pi y) + g(y).
import mpmath as mp
mp.mp.dps = 30
L2 = 3; lam = mp.sqrt(L2); h0 = mp.mpf(1); hl = mp.mpf(-2)
def S_direct(u):
    N = int(mp.floor(lam/u)); return N - u**2*N*(N+1)*(2*N+1)/(2*lam**2)
def RG_direct(s):
    def term(N):
        a, b = lam/(N+1), lam/N
        return N*(b**s - a**s)/s - (mp.mpf(N)*(N+1)*(2*N+1)/(2*lam**2))*(b**(s+2) - a**(s+2))/(s+2)
    return mp.nsum(term, [L2, mp.inf])
def hhat(y): return 2*mp.quad(lambda x: (1 - 3*x**2/lam**2)*mp.cos(2*mp.pi*x*y), [0, lam])
def g(y): return -3*mp.cos(2*mp.pi*lam*y)/(mp.pi**2*lam*y**2) + 3*mp.sin(2*mp.pi*lam*y)/(2*mp.pi**3*lam**2*y**3)
for y in (lam, 2.3*lam, 7.1*lam):
    print("check g: y=%.3f  hhat - jump - g = %.2e" % (y, abs(hhat(y) - hl*mp.sin(2*mp.pi*lam*y)/(mp.pi*y) - g(y))))
def J(s, shift):   # shift=1: correct weight v^{-s-1}; shift=2: weight v^{-s-2} as in rem1.py
    a = -s - shift
    def per(m):
        I1 = ((m+1)**(a+1) - m**(a+1))/(a+1); I2 = ((m+1)**(a+2) - m**(a+2))/(a+2)
        return mp.pi*((m + mp.mpf(1)/2)*I1 - I2)
    # v = (m+x)/lam:  v^{a} dv = lam^{-a-1} (m+x)^a dx
    return (hl/mp.pi)*lam**(-a-1)*mp.nsum(per, [L2, mp.inf])
def Ew(X, a, beta):   # int_X^oo w^{-a} e^{i beta w} dw
    p = -1j*beta; return p**(a-1)*mp.gammainc(1-a, p*X)
def G(s):
    b = 2*mp.pi*lam
    def tail(X):   # int_X^oo w^{-s} g(w) dw
        c2 = (Ew(X, s+2, b) + Ew(X, s+2, -b))/2; s3 = (Ew(X, s+3, b) - Ew(X, s+3, -b))/(2j)
        return -3*c2/(mp.pi**2*lam) + 3*s3/(2*mp.pi**3*lam**2)
    return mp.nsum(lambda m: m**(s-1)*tail(m*lam), [1, mp.inf])
X = 2*lam; a = mp.mpc(2.5, 0.7)
print("check Ew vs quadosc: %.2e" % abs(Ew(X, a, 3.0) - mp.quadosc(lambda w: w**(-a)*mp.exp(3j*w), [X, mp.inf], omega=3.0)))
for s in (mp.mpc(2, 0.7), mp.mpc(0.5, 3), mp.mpc(0.5, 0), mp.mpc(1.2, -2)):
    rg = RG_direct(s); t0 = -h0*lam**(-s)/(2*s); Gs = G(s)
    for sh in (1, 2):
        rhs = t0 + J(s, sh) + Gs
        print("s=%-14s weight v^(-s-%d): |R_G - (h0 term + J + G)| = %.2e   (|R_G| = %.3e)" % (mp.nstr(s, 3), sh, abs(rg - rhs), abs(rg)))
# Euler-Maclaurin, K=3 (h'''=0 so exact): S(u) = -h(0)/2 + sum_{k=1}^3 (-1)^k/k! Bt_k(lam/u) u^{k-1} h^{(k-1)}(lam)
def Bt(k, t): return mp.bernpoly(k, t - mp.floor(t))
hd = [hl, -6*lam/lam**2, -6/lam**2]
for u in (0.3/lam, 0.77/lam, 0.051/lam):
    em = -h0/2 + sum((-1)**k/mp.factorial(k)*Bt(k, lam/u)*u**(k-1)*hd[k-1] for k in (1, 2, 3))
    print("Euler-Maclaurin u=%.4f: S_direct=%.12f  EM=%.12f" % (u, S_direct(u), em))
