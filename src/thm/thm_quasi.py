# thm_quasi.py -- numerical checks of Part I lemmas: eigenvalue window (Lemma 2.2), quasimode bound (Lemma 2.4),
# mu_n -> 1 (Lemma 2.6), Agmon bound (Lemma 2.5), boundary value bound (Lemma 4.2), 1-lambda_n <= 3 tau (Lemma 4.3),
# identity h(0) = (mu0-mu4) psi0(0) psi4(0), Slepian identity d ln(lambda_n)/dc = 2 Psi_n(1)^2/c, Fuchs asymptotics.
import mpmath as mp, sys, time
from thm_prolate import Prolate, hermite_phi
def tail2(n, lam):   # int_{|x|>lam} phi_n^2
    return 2*mp.quad(lambda x: hermite_phi(n, x)**2, [lam, lam+3, mp.inf])
RN = {0: mp.sqrt(33)/4, 4: mp.sqrt(3553)/4}     # ||(x^2 phi_n')'||_{L2(R)}  (thm_limit.py)
for lam2 in [float(a) for a in sys.argv[1:]] or [3, 5, 8, 13]:
    t0 = time.time(); c = 2*mp.pi*lam2; dps = int(float(2*c)/2.3) + 40
    P = Prolate(lam2, dps=dps); lam = P.lam; eps = 1/P.lam2
    print(f"=== lam^2={lam2}  c={mp.nstr(c,6)}  eps={mp.nstr(eps,4)}  (dps {dps}, {time.time()-t0:.0f}s)")
    for j in range(4):
        n = 2*j; E0 = 2*mp.pi*(2*n+1); CK = 8*mp.pi*(4*j+1) + mp.pi**2/4
        print(f"  E_{n}: {mp.nstr(P.E(j),12)}  dev={mp.nstr(P.E(j)-E0,6)}  -eps(n^2+n+3/2)/2={mp.nstr(-eps*(n*n+n+1.5)/2,6)}  bound C_K eps^1/2={mp.nstr(CK*mp.sqrt(eps),4)}")
    mp.mp.dps = 30
    for j, n in ((0, 0), (2, 4)):
        E = P.E(j); E0 = 2*mp.pi*(2*n+1)
        Delta = min(abs(P.E(i) - E0) for i in range(6) if i != j)
        tau = tail2(n, lam); r = eps*RN[n]
        d2 = mp.quad(lambda x: (P.psi(j, x) - hermite_phi(n, x))**2, mp.linspace(-lam, lam, 9))
        d = mp.sqrt(d2); B = r/Delta + tau + (r/Delta)**2
        mu = P.mu(j)
        print(f"  n={n}: ||psi-phi||={mp.nstr(d,5)}  bound(L2.4)={mp.nstr(B,5)}  ratio={mp.nstr(d/B,3)}   Delta={mp.nstr(Delta,5)}")
        print(f"        |mu-1|={mp.nstr(abs(mu-1),5)}  bound 2||psi-phi||+sqrt(tau)={mp.nstr(2*d+mp.sqrt(tau),4)}")
        a = 1; X0 = mp.sqrt(E + a*a + 1)/(2*mp.pi)
        ag = mp.quad(lambda x: mp.exp(2*a*abs(x))*P.psi(j, x)**2, mp.linspace(-lam, lam, 9))
        agb = (E + a*a + 1)*mp.exp(2*a*mp.sqrt(1 + X0**2))
        pl = abs(P.psi(j, lam)); plb = (1 + 2*lam*(4*mp.pi**2*lam**2 + E))*mp.exp(-a*(lam-1))*mp.sqrt(ag)
        print(f"        Agmon a=1: ||e^|x| psi||^2={mp.nstr(ag,5)} <= {mp.nstr(agb,5)};   |psi(lam)|={mp.nstr(pl,5)} <= {mp.nstr(plb,4)}")
    mp.mp.dps = dps
    taus = [tail2(2*i, lam) for i in range(3)]
    for j, n in ((0, 0), (2, 4)):
        lamn = P.mu(j)**2; t3 = 3*mp.sqrt(sum(taus[:j+1]))
        fuchs = 4*mp.sqrt(mp.pi)*8**n*c**(n+mp.mpf(1)/2)*mp.exp(-2*c)/mp.factorial(n)
        print(f"  n={n}: 1-lambda_n={mp.nstr(1-lamn,5)}  <= 3tau_k={mp.nstr(t3,4)};  Fuchs asympt={mp.nstr(fuchs,5)} ratio={mp.nstr((1-lamn)/fuchs,6)}")
    h0 = P.h(0); h0b = (P.mu(0) - P.mu(2))*P.psi(0, 0)*P.psi(2, 0)
    print(f"  h(0)={mp.nstr(h0,8)}  (mu0-mu4)psi0(0)psi4(0)={mp.nstr(h0b,8)}")
    # Slepian identity, finite difference in c (lam2 -> lam2(1 +- d))
    dl = mp.mpf(10)**(-12)
    Pp = Prolate(mp.mpf(lam2)*(1+dl), dps=dps); Pm = Prolate(mp.mpf(lam2)*(1-dl), dps=dps)
    for j, n in ((0, 0), (2, 4)):
        lp, lm = Pp.mu(j)**2, Pm.mu(j)**2
        dlog = (mp.log(1-lm) - mp.log(1-lp))  # not needed; use lambda itself
        der = (lp - lm)/(2*c*dl)/(P.mu(j)**2)
        rhs = 2*P.Psi1(j)**2/c
        k = j; gem = 2**(3*k+1)*mp.pi**0.25/mp.sqrt(mp.factorial(2*k))*c**(k+0.75)*mp.exp(-c)
        print(f"  n={n}: dln(lambda)/dc={mp.nstr(der,8)}  2Psi(1)^2/c={mp.nstr(rhs,8)};  |Psi(1)|={mp.nstr(abs(P.Psi1(j)),6)} vs Gemini26 asympt {mp.nstr(gem,6)} ratio {mp.nstr(abs(P.Psi1(j))/gem,5)}")
    print(f"  time {time.time()-t0:.0f}s", flush=True)
