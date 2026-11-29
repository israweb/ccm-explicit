import numpy as np
from scipy import special as sp, integrate, linalg
def Gin(nu, rho, c):   # e^{-c} rho^{-nu-1/2} I_{nu+1/2}(rho)
    rho = np.maximum(rho, 1e-9)
    return sp.ive(nu+0.5, rho)*np.exp(rho-c)/rho**(nu+0.5)
def Gout(nu, r):
    r = np.maximum(np.asarray(r, float), 1e-9)
    return sp.jv(nu+0.5, r)/r**(nu+0.5)
def dnu(F, nu, k, h=2e-3):
    if k == 0: return F(nu)
    if k == 1: return (F(nu+h)-F(nu-h))/(2*h)
    if k == 2: return (F(nu+h)-2*F(nu)+F(nu-h))/h**2
def run(c, nu0=0.0, K=3, R=1.5e5):
    x, w = np.polynomial.legendre.leggauss(800)
    om = c*(x+1)/2; wq = w*c/2; rho = np.sqrt(np.maximum(c*c-om*om, 0))
    Fin = np.array([dnu(lambda nu: Gin(nu, rho, c), nu0, k) for k in range(K)])
    Gi = 2*(Fin*wq) @ Fin.T
    r = np.linspace(1e-6, R, int(R*30)+1); omo = np.sqrt(r*r+c*c); jac = r/omo
    Fo = np.array([dnu(lambda nu: Gout(nu, r), nu0, k) for k in range(K)])
    O = np.array([[2*integrate.simpson(Fo[i]*Fo[j]*jac, x=r) for j in range(K)] for i in range(K)])
    return linalg.eigh(O, Gi, eigvals_only=True)
def run_odd_box(c, R=1.5e5):
    # f(t) = t I_1(cs)/s  (= -w'/c);  fhat = (i/c)(omega F(omega) - 2 sin omega), F=2 sin r/r ; |fhat|
    x, w = np.polynomial.legendre.leggauss(800); t = (x+1)/2; wq = w/2
    s = np.sqrt(1-t*t); f = t*sp.ive(1, c*s)*np.exp(c*(s-1))/np.maximum(s, 1e-300)
    f = np.where(s < 1e-8, t*c/2*np.exp(-c), f)
    nin = 2*np.sum(f*f*wq)            # scaled by e^{-2c}
    r = np.linspace(1e-6, R, int(R*30)+1); omo = np.sqrt(r*r+c*c); jac = r/omo
    fh = (omo*2*np.sin(r)/r - 2*np.sin(omo))/c
    out = 2*integrate.simpson(fh*fh*jac, x=r)/(2*np.pi)
    # tail beyond R: fh ~ (c^2/omega)cos/c... small; ignore
    return out/nin
import sys
for c in [float(a) for a in sys.argv[1:]]:
    for nu0 in (0.0, -0.2, 0.5):
        print(c, 'nu-deriv family nu0=', nu0, np.array2string(run(c, nu0), precision=4), flush=True)
    print(c, 'odd t I1(cs)/s :', '%.4e' % run_odd_box(c), flush=True)
