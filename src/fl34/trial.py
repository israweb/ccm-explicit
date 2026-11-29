import mpmath as mp
mp.mp.dps = 40
def G(nu, r):   # r^{-nu-1/2} J_{nu+1/2}(r)
    if r < mp.mpf('1e-8'): return 1/(mp.mpf(2)**(nu+0.5)*mp.gamma(nu+1.5))
    return r**(-nu-mp.mpf(1)/2)*mp.besselj(nu+mp.mpf(1)/2, r)
def outside(c, f, R=3000):
    # 2 int_0^R f(r) dr + crude tail (integrand ~ f, computed by fitting): return value
    pts = [0] + [mp.pi*k for k in range(1, int(R/mp.pi))]
    return 2*mp.quad(f, pts)
def gt(nu, c, t):
    s = mp.sqrt(1-t*t); return s**nu*mp.besseli(nu, c*s)/c**nu
def gram_in(c, fs):
    n = len(fs); M = mp.matrix(n, n)
    for i in range(n):
        for j in range(i, n):
            v = 2*mp.quad(lambda t: fs[i](t)*fs[j](t), mp.linspace(0, 1, 9))
            M[i,j] = M[j,i] = v
    return M
def geig(O, Gm):
    L = mp.cholesky(Gm); Li = mp.inverse(L)
    E = mp.eigsy(Li*O*Li.T)[0]
    return sorted([E[i] for i in range(len(E))])
def even_data(c, nus=(0,1,2), R=3000):
    c = mp.mpf(c)
    fs = [ (lambda nu: (lambda t: gt(nu, c, t)))(nu) for nu in nus]
    Gm = gram_in(c, fs); n = len(nus); O = mp.matrix(n, n)
    for i in range(n):
        for j in range(i, n):
            O[i,j] = O[j,i] = outside(c, lambda r: G(nus[i], r)*G(nus[j], r)*r/mp.sqrt(r*r+c*c), R)
    return O, Gm
def odd_data(c, nus=(0,1,2), R=3000):
    c = mp.mpf(c)
    fs = [ (lambda nu: (lambda t: t*gt(nu, c, t)))(nu) for nu in nus]
    Gm = gram_in(c, fs); n = len(nus); O = mp.matrix(n, n)
    for i in range(n):
        for j in range(i, n):
            O[i,j] = O[j,i] = outside(c, lambda r: G(nus[i]+1, r)*G(nus[j]+1, r)*r*mp.sqrt(r*r+c*c), R)
    return O, Gm
if __name__ == '__main__':
    import sys
    c = int(sys.argv[1])
    O, Gm = even_data(c)
    ev = geig(O, Gm)
    print('c', c, 'even span{g0,g1,g2} gen.eigs', [mp.nstr(x, 6) for x in ev])
    print('  single g0 deficit', mp.nstr(O[0,0]/Gm[0,0], 6))
    O1, G1 = odd_data(c)
    ev1 = geig(O1, G1)
    print('  odd span{t g0,t g1,t g2} gen.eigs', [mp.nstr(x, 6) for x in ev1])
    print('  single t g0 deficit', mp.nstr(O1[0,0]/G1[0,0], 6))
