# mid_Mbound.py -- constant M = sup |theta_K(p,eta)| on the torus |p|=rho_p, |eta|=rho_eta (max principle => on polydisc),
# theta_K = defect (3.1) of Y_K with X = X_K, written in the variables p = nu*s, eta = 1/s (s = 1/eta, nu = p*eta).
# Schwarz in p (zero of order K+1=8 at p=0):  |theta_K| <= M (|p|/rho_p)^8  on the polydisc.
import pickle, mpmath as mp, sys
mp.mp.dps = 50
FM = pickle.load(open('./mid_formal.pkl', 'rb')); K = len(FM[4]['N'])-1
def pv(a, x):
    r = mp.mpf(0)
    for co in reversed(a): r = r*x + mp.mpf(co.numerator)/co.denominator
    return r
def theta(n, p, eta):
    s = 1/eta; nu = p*eta
    P = FM[n]['P']; N = FM[n]['N']
    lnY = lambda t: mp.log(pv(P, t)) + sum(nu**a*pv(N[a], t)/pv(P, t)**a for a in range(1, K+1))
    XK = (2*n+1) - sum(mp.mpf(k.numerator)/k.denominator*nu**a for a, k in enumerate(FM[n]['kap']) if a > 0)
    rp = mp.exp(lnY(s+2) - lnY(s)); rm = mp.exp(lnY(s-2) - lnY(s))
    Rc = s*rp - (s-1)*rm + nu*s*(s-1) - XK
    return Rc/((s-1)*rm)
rho_eta = mp.mpf(sys.argv[1]) if len(sys.argv) > 1 else mp.mpf(1)/6
for rho_p in (mp.mpf(1)/4, mp.mpf(1)/2):
    for n in (4, 0):
        M = 0; Nt = 48
        for i in range(Nt):
            for j in range(Nt):
                p = rho_p*mp.expj(2*mp.pi*(i+0.5)/Nt); eta = rho_eta*mp.expj(2*mp.pi*(j+0.25)/Nt)
                M = max(M, abs(theta(n, p, eta)))
        # vanishing order check: |theta|/|p|^8 for p -> 0
        ords = [mp.nstr(abs(theta(n, t*mp.expj(0.3), rho_eta*mp.expj(1.1)))/t**8, 5) for t in (mp.mpf('1e-2'), mp.mpf('1e-3'), mp.mpf('1e-4'))]
        print(f"rho_eta={mp.nstr(rho_eta,4)} rho_p={mp.nstr(rho_p,3)} n={n}: M ~ {mp.nstr(M,5)} (48x48 torus grid);  |theta|/|p|^8 at p=1e-2,1e-3,1e-4: {ords}")
