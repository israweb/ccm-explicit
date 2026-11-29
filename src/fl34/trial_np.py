import numpy as np
from scipy import special as sp, integrate, linalg
def Gfun(nu, r):
    r = np.asarray(r, float); out = np.empty_like(r)
    small = r < 1e-3
    out[~small] = np.sqrt(2/np.pi)*sp.spherical_jn(nu, r[~small])/r[~small]**nu
    rs = r[small]; out[small] = (1 - rs**2/(2*(2*nu+3)))/(2**(nu+0.5)*sp.gamma(nu+1.5))
    return out
def outside_int(fun, R=2e5, tailpow=None):
    r = np.linspace(0, R, int(R*40)+1)
    y = fun(r)
    return 2*integrate.simpson(y, x=r)
def gt_scaled(nu, c, t):   # e^{-c} * s^nu I_nu(cs)/c^nu
    s = np.sqrt(1-t*t); return s**nu*sp.ive(nu, c*s)*np.exp(c*(s-1))/c**nu
def gram(fs):
    x, w = np.polynomial.legendre.leggauss(400); t = (x+1)/2; w = w/2
    F = np.array([f(t) for f in fs]); return 2*(F*w) @ F.T
def run(c, kind, nus=(0,1,2)):
    if kind == 'even':
        fs = [(lambda nu: lambda t: gt_scaled(nu, c, t))(nu) for nu in nus]
        ofun = lambda i, j: (lambda r: Gfun(nus[i], r)*Gfun(nus[j], r)*r/np.sqrt(r*r+c*c))
    else:
        fs = [(lambda nu: lambda t: t*gt_scaled(nu, c, t))(nu) for nu in nus]
        ofun = lambda i, j: (lambda r: Gfun(nus[i]+1, r)*Gfun(nus[j]+1, r)*r*np.sqrt(r*r+c*c))
    Gm = gram(fs); n = len(nus); O = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            O[i, j] = O[j, i] = outside_int(ofun(i, j))
    ev = linalg.eigh(O, Gm, eigvals_only=True)
    return O, Gm, ev   # deficits = ev * e^{-2c}
if __name__ == '__main__':
    import sys
    for c in [float(a) for a in sys.argv[1:]]:
        O, Gm, ev = run(c, 'even'); O1, G1, ev1 = run(c, 'odd', nus=(0,1))
        print(f"c={c}: e^2c*deficit even span(g0,g1,g2): {ev}; single g0: {O[0,0]/Gm[0,0]:.5g}; odd span(tg0,tg1): {ev1}; single tg0: {O1[0,0]/G1[0,0]:.5g}", flush=True)
