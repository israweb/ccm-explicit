# by-product: exact kappa_8, kappa_9 via Rayleigh quotient of the K=4 RS quasimode (2K+1 = 9)
import sympy as sp
from chi_rs import t, nu, Hop, Bop, rs
from chi_bound import coeffs_t, fullline
for n in (0, 4):
    phi, u, X = rs(n, 4)
    U = sp.expand(sum(nu**a*u[a] for a in range(5))); LU = sp.expand(Hop(U)+nu*Bop(U))
    ser = sp.series(fullline(coeffs_t(U*LU))/fullline(coeffs_t(U*U)), nu, 0, 10).removeO()
    k = [-ser.coeff(nu, a) for a in range(1, 10)]
    print(n, "kappa_1..9 =", k, " kappa8 ~", float(k[7]), " kappa9 ~", float(k[8]))
