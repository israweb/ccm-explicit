# Direct numerical (non-rigorous) evaluation of the min-max bound for the beta-family at given c,
# compared with the certified grid values B_n(c) (grid_*.jsonl).  Uses mpmath (dps 40).
import mpmath as mp, json, sys
mp.mp.dps = 30
FAM = {0: [mp.mpf(3)/10], 1: [mp.mpf(3)/20, mp.mpf(8)/5], 4: [mp.mpf(1)/7, mp.mpf(6)/5, mp.mpf(7)/5]}
def sig(z): return mp.sinh(z)/z if z != 0 else mp.mpf(1)
def coeffs(bs, c, d):
    # basis P_m(x)=x^m/c^m?  use P(x)=(x)^m ; p(rho)=P(c-rho); a_k = p(-beta_k)/prod_{j!=k}(beta_j-beta_k)
    be = [b*c for b in bs]; out = []
    for m in range(d+1):
        a = []
        for k, bk in enumerate(be):
            den = mp.mpf(1)
            for j, bj in enumerate(be):
                if j != k: den *= (bj-bk)
            a.append((c+bk)**m/den)     # p(-beta_k)=P(c+beta_k)=(c+beta_k)^m
        out.append(a)
    return be, out
def H_in(be, a, rho, c):   # e^{-c} * sum a_k e^{-beta_k}(sig(beta_k+rho)+sig(beta_k-rho)), rho real
    return sum(ak*mp.exp(-bk-c)*(sig(bk+rho)+sig(bk-rho)) for ak, bk in zip(a, be))
def W_out(be, a, r):       # H(ir)=Re[e^{ir} W], W = sum a_k (1/(b_k+ir) - e^{-2b_k}/(b_k-ir))
    return sum(ak*(1/(bk+1j*r) - mp.exp(-2*bk)/(bk-1j*r)) for ak, bk in zip(a, be))
def mats(n, c):
    c = mp.mpf(c); bs = FAM[n]; odd = (n == 1); d = 2 if n == 4 else 0
    be, A = coeffs(bs, c, d); D = d+1
    def fin(w):   # in-band, variable omega in [0,c]
        rho = mp.sqrt(c*c-w*w); v = [H_in(be, A[m], rho, c) for m in range(D)]
        return v, (w*w if odd else 1)
    def wt(r):
        om = mp.sqrt(r*r+c*c); return (om*om if odd else 1)*r/om
    In = mp.matrix(D, D); Out = mp.matrix(D, D); OSC = mp.matrix(D, D)
    for i in range(D):
        for j in range(i, D):
            In[i,j] = In[j,i] = mp.quad(lambda w: (lambda v, wt: v[i]*v[j]*wt)(*fin(w)), mp.linspace(0, c, 9))/mp.pi
            fa = lambda r: mp.re(W_out(be, A[i], r)*mp.conj(W_out(be, A[j], r)))*wt(r)/2
            fo = lambda r: mp.re(mp.exp(2j*r)*W_out(be, A[i], r)*W_out(be, A[j], r))*wt(r)/2
            Ia = mp.quad(fa, [0, c/10, c, 10*c, mp.inf])
            Io = mp.quadosc(fo, [0, mp.inf], omega=2)
            OSC[i,j] = OSC[j,i] = Io/mp.pi
            Out[i,j] = Out[j,i] = (Ia+Io)/mp.pi
    lam = max(mp.re(x) for x in mp.eig(mp.inverse(In)*Out)[0])   # = e^{2c} * max out/in
    return lam
def grid(n):
    g = {}
    for fn in ('grid_0.jsonl', 'grid_1.jsonl'):
        for L in open('./'+fn):
            r = json.loads(L)
            if r['n'] == n: g[r['c']] = mp.mpf(r['e2c_ub'])
    return g
if __name__ == '__main__':
    for n in [int(a) for a in sys.argv[1].split(',')]:
        G = grid(n)
        for c in [float(a) for a in sys.argv[2:]]:
            lam = mats(n, c)       # e^{2c} * (out/in)
            print(f"n={n} c={c}: e^2c*delta_beta={mp.nstr(lam,8)}  /c^(n+1/2)={mp.nstr(lam/mp.mpf(c)**(n+0.5),6)}  grid e^2c*B={mp.nstr(G.get(c,mp.nan),8)}  ratio={mp.nstr(lam/G.get(c,mp.nan),5)}", flush=True)
