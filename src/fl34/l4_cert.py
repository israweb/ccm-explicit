"""Rigorous (Arb ball arithmetic) constants for the beta-family bound
   1 - lambda_n(c) <= A_n c^{n+1/2} e^{-2c},  c >= c0,  n = 0, 1, 4.
Trial family: g_beta(u) = cosh(beta u)/cosh(beta), beta_k = b_k c.  See the paper, App. C.7 ("The analytic Slepian bound"), Lemmas C.17-C.21.
Usage: python3 l4_cert.py [c0 ...]"""
import sys, itertools
from math import comb
from flint import arb, acb, arb_mat, ctx
ctx.prec = 200
FAM = {0: [arb(3)/10], 1: [arb(3)/20, arb(8)/5], 4: [arb(1)/7, arb(6)/5, arb(7)/5]}
def Ohat(n):
    bs = FAM[n]; K = len(bs); odd = (n == 1); d = K-1 if not odd else 0
    O = [[None]*(d+1) for _ in range(d+1)]
    for m in range(d+1):
        for l in range(m, d+1):
            mu, k = m, l-m
            def f(u, analytic, mu=mu, k=k):
                den = acb(1)
                for b in bs: den *= 1 + (b*b-1)*u*u
                if odd:
                    num = acb(1)
                else:
                    num = acb(0)
                    for j in range(k//2+1):
                        num += comb(k, 2*j)*(-1)**j*(1-u*u)**j*u**(2*K-2-2*mu-2*j)
                return num/den
            v = acb.integral(f, 0, 1, rel_tol=arb(2)**-120).real
            O[m][l] = O[l][m] = v
    return O, d, K, odd
def Mmat(d, c, odd):
    M = arb_mat(d+1, d+1)
    for m in range(d+1):
        for l in range(d+1):
            k = m+l
            if odd: M[m, l] = arb(k+1.5).gamma()/arb(2)**(k+1.5) - (arb(3)/(2*c))*arb(k+2.5).gamma()/arb(2)**(k+2.5)
            else:   M[m, l] = arb(k+0.5).gamma()/arb(2)**(k+0.5) - (1/c)*arb(k+1.5).gamma()/arb(2)**(k+1.5)
    return M
def lam_extreme_sym(A, which):
    # rigorous eigenvalue enclosure for small symmetric arb_mat via characteristic polynomial roots? use Gershgorin after
    # numerical diagonalisation: here only needed for lambda_min lower bounds of 1x1..3x3 PD matrices -> use Sylvester + bisection
    import mpmath as mp
    n = A.nrows(); mp.mp.dps = 50
    Am = mp.matrix([[mp.mpf(A[i, j].mid().str(40, radius=False)) for j in range(n)] for i in range(n)])
    ev = sorted([mp.re(x) for x in mp.eig(Am)[0]])
    return ev[0] if which == 'min' else ev[-1]
def is_pd(A):
    # Sylvester criterion with balls (all leading minors > 0 rigorously)
    n = A.nrows()
    for k in range(1, n+1):
        S = arb_mat(k, k, [A[i, j] for i in range(k) for j in range(k)])
        if not (S.det() > 0): return False
    return True
def lam_min_lower(A):
    # certified lower bound t with A - t I positive definite
    t = arb(lam_extreme_sym(A, 'min')) * arb('0.999')
    n = A.nrows(); I = arb_mat(n, n)
    for i in range(n): I[i, i] = t
    assert is_pd(A - I), "lam_min certification failed"
    return t
def constants(n, c0):
    c0 = arb(c0)
    O, d, K, odd = Ohat(n)
    bs = FAM[n]
    B = arb(1)
    for b in bs: B *= 1+b
    M0 = Mmat(d, c0, odd)
    pref = 2*arb(2).sqrt() if odd else 4*arb(2).sqrt()
    if d == 0:
        Lam = O[0][0]/M0[0, 0]
        LamInf = O[0][0]/Mmat(0, arb('1e30'), odd)[0, 0]
    else:
        Minv = M0.inv()
        w = [c0**(m-d)*O[m][m].sqrt() for m in range(d+1)]
        Lam = None
        for s in itertools.product([1, -1], repeat=d):
            v = [w[0]] + [w[m+1]*s[m] for m in range(d)]
            q = sum((v[i]*Minv[i, j]*v[j] for i in range(d+1) for j in range(d+1)), arb(0))
            Lam = q if Lam is None else Lam.union(q) if False else (q if q > Lam else Lam) if (q > Lam or q < Lam) else Lam.union(q)
        LamInf = O[d][d]*Mmat(d, arb('1e30'), odd).inv()[d, d]
    # ---- exponentially small remainders (section 5 of the paper) ----
    bmin, bmax = bs[0], bs[-1]
    Ca = arb(0)
    for k, bk in enumerate(bs):
        num = sum(((1+bk)**(2*m) for m in range(d+1)), arb(0)).sqrt()
        den = arb(1)
        for j, bj in enumerate(bs):
            if j != k: den *= abs(bj-bk)
        Ca = max(Ca, num/den) if True else Ca
    Ofull = arb_mat(d+1, d+1, [O[i][j] for i in range(d+1) for j in range(d+1)])
    lamO = lam_min_lower(Ofull)
    lamM = lam_min_lower(M0)
    if odd: eps1 = 4*K*K*Ca*Ca*bmax*bmax*(1/(2*bmin*bmin) + arb.pi()/(4*bmin))*(-4*bmin*c0).exp()/lamO
    else:   eps1 = 2*K*K*Ca*Ca*(bmax/bmin)**2*(-4*bmin*c0).exp()/lamO
    # eps2 = 36 K^2 C_a^2 B^2 c^(2+2d) (Phi_c/kappa_c) e^{-4 b_1 c}/lam_M,  Phi_c/kappa_c = sqrt(2) c^(1/2) (even), c^(3/2)/(3 sqrt 2) (odd)
    # (revision 27.11.2026: the odd case previously used the even ratio, which is smaller by the factor 6/c)
    if odd: eps2 = 6*arb(2).sqrt()*K*K*Ca*Ca*B*B*c0**(2*d+arb(7)/2)*(-4*bmin*c0).exp()/lamM
    else:   eps2 = 36*arb(2).sqrt()*K*K*Ca*Ca*B*B*c0**(2*d+arb(5)/2)*(-4*bmin*c0).exp()/lamM
    tail = (d+1)*c0**(2*d+1)*(-c0).exp()/lamM
    theta = (1+eps1.sqrt())**2/(1-tail-2*eps2.sqrt()) - 1
    A = pref*B*B*Lam*(1+theta)
    return dict(n=n, O=O, Lam=Lam, LamInf=LamInf, A=A, Ainf=pref*B*B*LamInf, theta=theta, eps1=eps1, eps2=eps2, tail=tail, lamO=lamO, lamM=lamM, Ca=Ca, B=B)
if __name__ == '__main__':
    for c0 in (sys.argv[1:] or ['240']):
        for n in (0, 1, 4):
            r = constants(n, c0)
            print(f"c0={c0} n={n}: A_n <= {r['A'].str(10)}  (asympt. c->inf w/o CS: {r['Ainf'].str(8)});  theta={r['theta'].str(3)}; eps1={r['eps1'].str(3)} eps2={r['eps2'].str(3)} tail={r['tail'].str(3)}")
            print("      Ohat diag:", [r['O'][m][m].str(12) for m in range(len(r['O']))], " lam_min(Ohat)>=", r['lamO'].str(5), " lam_min(M_c0)>=", r['lamM'].str(5), " C_a=", r['Ca'].str(6), " B=", r['B'].str(8), flush=True)
