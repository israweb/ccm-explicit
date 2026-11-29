import numpy as np
from scipy import special as sp, integrate, linalg
def Gin(m, rho, c):   # e^{-c} * rho^{-m-1/2} I_{m+1/2}(rho), rho in (0,c]
    rho = np.maximum(rho, 1e-12)
    return np.sqrt(2/np.pi)*sp.spherical_in(m, rho)*np.exp(-c)/rho**m if c < 600 else None
def Gout(m, r):
    r = np.asarray(r, float); out = np.empty_like(r); sm = r < 1e-3
    out[~sm] = np.sqrt(2/np.pi)*sp.spherical_jn(m, r[~sm])/r[~sm]**m
    out[sm] = (1 - r[sm]**2/(2*(2*m+3)))/(2**(m+0.5)*sp.gamma(m+1.5)); return out
def deficits(c, fam, R=1.5e5):
    # fam: list of (k, m): fhat = omega^k G_m(omega^2-c^2)
    # inside integral (scaled e^{-2c}): (1/2pi) int_{-c}^{c} fhat_i fhat_j * 2pi  -> since fhat = sqrt(2pi) * ..., use plain:
    # deficit = int_{|w|>c} |sum a fhat|^2 / int_R |..|^2 with fhat_i = w^k G_m
    x, w = np.polynomial.legendre.leggauss(600)
    om = c*(x+1)/2; wq = w*c/2         # [0,c]
    rho = np.sqrt(np.maximum(c*c-om*om, 0))
    Fin = np.array([om**k*Gin(m, rho, c) for k, m in fam])
    Gi = 2*(Fin*wq) @ Fin.T
    r = np.linspace(0, R, int(R*30)+1); omo = np.sqrt(r*r+c*c); jac = r/omo
    Fo = np.array([omo**k*Gout(m, r) for k, m in fam])
    n = len(fam); O = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            O[i, j] = O[j, i] = 2*integrate.simpson(Fo[i]*Fo[j]*jac, x=r)
    # total norm = inside + outside*e^{-2c} ~ inside
    ev = linalg.eigh(O, Gi, eigvals_only=True)
    return ev   # = e^{2c} * deficit
fams = {
 'F1 G0,G1,G2': [(0,0),(0,1),(0,2)],
 'F2 G2,w2G2,w4G4': [(0,2),(2,2),(4,4)],
 'F3 G4,w2G4,w4G4': [(0,4),(2,4),(4,4)],
 'F5 G2,w2G3,w4G4': [(0,2),(2,3),(4,4)],
 'O1 wG1': [(1,1)], 'O2 wG2,w3G3': [(1,2),(3,3)], 'O3 wG1,wG2': [(1,1),(1,2)],
}
import sys
for c in [float(a) for a in sys.argv[1:]]:
    for name, fam in fams.items():
        print(c, name, np.array2string(deficits(c, fam), precision=4), flush=True)
