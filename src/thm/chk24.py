# (A) Exact three-term relation for the Mellin transform of a prolate function on [0, lam]:
#     [s(s-1) - chi] M(s) - lam^2 (s-1)(s-2) M(s-2) + 4 pi^2 lam^2 M(s+2) = 0,   M(s) = int_0^lam psi(x) x^{s-1} dx
#     (integration by parts; boundary terms vanish because of the factor lam^2 - x^2). Equivalent to Gemini 20's equation for
#     Wt(s) = M(s) / (pi^{-s/2} Gamma(s/2)):  [s(s-1) - chi] Wt(s) + 2 pi lam^2 [ s Wt(s+2) - (s-1) Wt(s-2) ] = 0.
# (B) Signs of F_lam(omega_n): C_n = (-1)^n sqrt(2/L) F_lam(omega_n) alternate below the first zero.
import mpmath as mp, math
mp.mp.dps = 40
def prolate(lam2, idx, K=60):
    c = 2*mp.pi*lam2
    A = mp.zeros(K)
    for i in range(K):
        k = mp.mpf(2*i)
        A[i, i] = k*(k+1) + c*c*(2*k*(k+1)-1)/((2*k+3)*(2*k-1))
        if i+1 < K:
            o = c*c*(k+1)*(k+2)/((2*k+3)*mp.sqrt((2*k+1)*(2*k+5))); A[i, i+1] = o; A[i+1, i] = o
    E, Q = mp.eigsy(A)
    v = [Q[i, idx] for i in range(K)]; chi = E[idx]
    psi = lambda t: sum(v[i]*mp.sqrt(2*i+mp.mpf(1)/2)*mp.legendre(2*i, t) for i in range(K))
    return chi, psi
for lam2, idx in ((2, 0), (2, 2), (3, 2)):
    lam = mp.sqrt(lam2); chi, psi = prolate(lam2, idx)
    M = lambda s: lam**s*mp.quad(lambda t: psi(t)*t**(s-1), mp.linspace(0, 1, 9))
    for s in (mp.mpc(3.5, 2.0), mp.mpc(4.0, -7.0)):
        m0, mm, mpl = M(s), M(s-2), M(s+2)
        res = (s*(s-1) - chi)*m0 - lam2*(s-1)*(s-2)*mm + 4*mp.pi**2*lam2*mpl
        print(f"(A) lam2={lam2} mode n={2*idx} chi={mp.nstr(chi,12)} s={mp.nstr(s,4)}: |residual|/|chi M(s)| = {mp.nstr(abs(res)/abs(chi*m0),3)}")
from flam2 import FL2, fl
f = FL2(13); L = fl(f.L)
print("(B) lam2=13, omega_n = 2 pi n / ln 13; sign of F(omega_n), n = 0..12:", "".join('+' if fl(f.Fr(2*math.pi*n/L)) > 0 else '-' for n in range(13)), " (gamma_1 = 14.13 -> n <= 5 positive; gamma_2 = 21.02, gamma_3 = 25.01, gamma_4 = 30.42)")
print("    omega_n:", [round(2*math.pi*n/L, 2) for n in range(13)])
