"""Non-rigorous high-precision check (mpmath) of every inequality in the chain of the paper, App. C.7
("The analytic Slepian bound"),
for the beta-family in the paper normalisation g_beta(u)=cosh(beta u)/cosh(beta):
  (i)   Out(gamma) <= (4/pi) c^{1-2K} [c^2 for odd] gamma^T Ohat gamma            (outside majorant)
  (ii)  In(gamma)  >= (1/pi) e^{2c} c^{-2K} B^{-2} kappa_c alpha^T M_c alpha        (inside minorant)
  (iii) exact max_{V} Out/In  vs  A_n (l4_cert.py)  and the grid certificate (c<=240).
gamma-basis: P(x) = sum_m gamma_m (x/c)^m,  alpha_m = gamma_m c^{-m}."""
import mpmath as mp, sys, json
sys.path.insert(0, '.')
mp.mp.dps = 30
FAM = {0: ['3/10'], 1: ['3/20', '8/5'], 4: ['1/7', '6/5', '7/5']}
def sig(z): return mp.sinh(z)/z if z != 0 else mp.mpf(1)
def setup(n, c):
    bs = [mp.mpf(mp.fraction(*map(int, b.split('/')))) for b in FAM[n]]
    K = len(bs); odd = (n == 1); d = 0 if odd else K-1
    be = [b*c for b in bs]
    A = []
    for m in range(d+1):
        row = []
        for k in range(K):
            den = mp.mpf(1)
            for j in range(K):
                if j != k: den *= (bs[j]-bs[k])
            row.append((1+bs[k])**m/(c**(K-1)*den))
        A.append(row)
    return bs, be, K, odd, d, A
def Gin(be, a, rho, c):   # e^{-c} sum a_k G_{beta_k}(rho)
    return sum(ak*(sig(bk+rho)+sig(bk-rho))*mp.exp(-c)/mp.cosh(bk) for ak, bk in zip(a, be))
def Wout(be, a, r):
    return sum(ak*(bk*mp.tanh(bk)-1j*r)/(bk*bk+r*r) for ak, bk in zip(a, be))
def mats(n, c):
    c = mp.mpf(c); bs, be, K, odd, d, A = setup(n, c); D = d+1
    phi2 = (lambda w: w*w) if odd else (lambda w: 1)
    In = mp.matrix(D, D); Out = mp.matrix(D, D)
    for i in range(D):
        for j in range(i, D):
            fin = lambda w: Gin(be, A[i], mp.sqrt(c*c-w*w), c)*Gin(be, A[j], mp.sqrt(c*c-w*w), c)*phi2(w)
            In[i, j] = In[j, i] = mp.quad(fin, mp.linspace(0, c, 9))/mp.pi
            wt = lambda r: phi2(mp.sqrt(r*r+c*c))*r/mp.sqrt(r*r+c*c)
            fa = lambda r: 2*mp.re(Wout(be, A[i], r)*mp.conj(Wout(be, A[j], r)))*wt(r)
            fo = lambda r: 2*mp.re(mp.exp(2j*r)*Wout(be, A[i], r)*Wout(be, A[j], r))*wt(r)
            Ia = mp.quad(fa, [0, c/10, c, 10*c, mp.inf]); Io = mp.quadosc(fo, [0, mp.inf], omega=2)
            Out[i, j] = Out[j, i] = (Ia+Io)/mp.pi
    return bs, K, odd, d, In, Out
def ohat(bs, d, odd):
    K = len(bs)
    def W(s):
        p = mp.mpf(1)
        for b in bs: p *= (b*b+s*s)
        return s*(mp.sqrt(1+s*s) if odd else 1/mp.sqrt(1+s*s))/p
    O = mp.matrix(d+1, d+1)
    for m in range(d+1):
        for l in range(d+1):
            O[m, l] = mp.quad(lambda s: mp.re((1-1j*s)**m*(1+1j*s)**l)*W(s), [0, 1, 10, 100, mp.inf])
    return O
def Mc(d, c, odd):
    M = mp.matrix(d+1, d+1)
    for m in range(d+1):
        for l in range(d+1):
            k = m+l
            M[m, l] = (mp.gamma(k+1.5)/2**(k+1.5) - (1.5/c)*mp.gamma(k+2.5)/2**(k+2.5)) if odd else (mp.gamma(k+0.5)/2**(k+0.5) - (1/c)*mp.gamma(k+1.5)/2**(k+1.5))
    return M
def lmax(A, B):  # max generalized eigenvalue A v = l B v
    return max(mp.re(x) for x in mp.eig(mp.inverse(B)*A)[0])
def lmin_sym(A): return min(mp.re(x) for x in mp.eig(A)[0])
if __name__ == '__main__':
    Acert = {0: 14.99897603, 1: 117.3992805, 4: 2533.257092}
    grid = {}
    for fn in ('grid_0.jsonl', 'grid_1.jsonl'):
        for L in open('./'+fn):
            r = json.loads(L); grid[(r['n'], r['c'])] = mp.mpf(r['e2c_ub'])
    for n in [int(x) for x in sys.argv[1].split(',')]:
        for c in [mp.mpf(x) for x in sys.argv[2:]]:
            bs, K, odd, d, In, Out = mats(n, c)
            B = mp.mpf(1)
            for b in bs: B *= 1+b
            O = ohat(bs, d, odd); Dg = mp.diag([c**(-m) for m in range(d+1)])
            Omaj = (4/mp.pi)*c**(1-2*K)*(c*c if odd else 1)*O
            kap = c*mp.sqrt(2*c) if odd else mp.sqrt(c/2)
            Imin = (1/mp.pi)*c**(-2*K)/B**2*kap*(Dg*Mc(d, c, odd)*Dg)     # times e^{2c}; In is e^{-2c}-scaled
            chk1 = lmin_sym(Omaj-Out)/lmax(Omaj, mp.eye(d+1))            # >= -tiny  <=> (i)
            chk2 = lmax(Imin, In)                                          # <= 1      <=> (ii)
            lam = lmax(Out, In)                                            # e^{2c} max Out/In
            const = lam/c**(n+0.5); g = grid.get((n, float(c)))
            print(f"n={n} c={mp.nstr(c,6)}: (i) lmin(Omaj-Out)/|Omaj|={mp.nstr(chk1,3)}  (ii) max In_min/In={mp.nstr(chk2,6)}  "
                  f"e^2c*delta/c^(n+1/2)={mp.nstr(const,7)}  A_cert={Acert[n]}  ratio={mp.nstr(const/Acert[n],4)}"
                  + (f"  grid/c^(n+1/2)={mp.nstr(g/c**(n+0.5),7)}" if g else ''), flush=True)
