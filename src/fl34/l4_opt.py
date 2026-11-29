# Optimize beta-family constants (asymptotic c->inf and at c=c0). Family: g_beta(u)=e^{-beta}cosh(beta u), beta_k=b_k c.
import mpmath as mp, itertools, sys
from scipy.optimize import minimize
mp.mp.dps = 30
def Ohat(bs, d, odd):
    # even: W=s/(sqrt(1+s^2) prod(b^2+s^2)); odd: W=s sqrt(1+s^2)/prod
    def W(s):
        p = mp.mpf(1)
        for b in bs: p *= (b*b+s*s)
        return s*(mp.sqrt(1+s*s) if odd else 1/mp.sqrt(1+s*s))/p
    O = mp.matrix(d+1, d+1)
    for m in range(d+1):
        for l in range(m, d+1):
            f = lambda s: mp.re((1-1j*s)**m*(1+1j*s)**l)*W(s)
            O[m,l] = O[l,m] = mp.quad(f, [0, 1, 10, 100, mp.inf])
    return O
def Mc(d, c, odd):
    M = mp.matrix(d+1, d+1)
    for m in range(d+1):
        for l in range(d+1):
            k = m+l
            if odd:   # weight x^{1/2}(1-3x/(2c))
                M[m,l] = mp.gamma(k+1.5)/2**(k+1.5) - (1.5/c)*mp.gamma(k+2.5)/2**(k+2.5)
            else:     # weight x^{-1/2}(1-x/c)
                M[m,l] = mp.gamma(k+0.5)/2**(k+0.5) - (1/c)*mp.gamma(k+1.5)/2**(k+1.5)
    return M
def A(bs, d, odd, c=mp.inf):
    O = Ohat(bs, d, odd); M = Mc(d, c, odd)
    E = mp.diag([ (c**(m-d) if c != mp.inf else (1 if m == d else 0)) for m in range(d+1)])
    X = mp.inverse(M)*E*O*E
    lam = max(mp.re(v) for v in mp.eig(X)[0])
    B = mp.mpf(1)
    for b in bs: B *= (1+b)
    pref = 4*mp.sqrt(2) if not odd else 2*mp.sqrt(2)
    return pref*B*B*lam
if __name__ == '__main__':
    for (n, K, d, odd) in [(0,1,0,False),(1,2,0,True),(4,3,2,False)]:
        f = lambda v: float(A([mp.mpf(abs(x)) for x in v], d, odd))
        x0 = [0.3*(k+1) for k in range(K)]
        r = minimize(f, x0, method='Nelder-Mead', options={'xatol':1e-3,'fatol':1e-4})
        bs = [abs(x) for x in r.x]
        print(n, 'b=', [round(b,4) for b in bs], 'A_inf=', r.fun, 'A(240)=', float(A([mp.mpf(b) for b in bs], d, odd, mp.mpf(240))), flush=True)
