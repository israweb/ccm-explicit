# j0_cmp.py -- effect of Lemma J0 (exact support) on the junction majorant: old phi_2 (formal_cover.md s.4: all (a,b) except 00,10,01 from DFT + 2T max(x,y)^2)
# versus new phi (exact coefficients a<=12,b<=8 on the proven support, DFT+T elsewhere, + T tail), at the junction radius r on the torus (0.6, 1/20).
import sys, math, pickle
sys.path.insert(0, '.')
from j0_kd import phi_coeffs, phi
for n in (4, 0):
    D = pickle.load(open(f'./r12_junction_{n}.pkl', 'rb')); cf, T = D['coef'], D['T']
    Tj = T
    Aco, rp, re, TT = phi_coeffs(n)
    for c, r in ((150, 40), (1000, 40), (1000, 2*math.sqrt(2*1000*math.log(1000))), (1e6, 2*math.sqrt(2e6*math.log(1e6))), (1e12, 2*math.sqrt(2e12*math.log(1e12)))):
        x = r/(0.6*c); y = 20/r
        old = sum(cf[a][b]*x**a*y**b for a in range(len(cf)) for b in range(len(cf[0])) if (a, b) not in ((0, 0), (1, 0), (0, 1))) + 2*T*max(x, y)**2
        new = phi(Aco, rp, re, TT, r, c)
        lead = (1.25 if n == 4 else 7/64*r/c)*r**-4
        print(f"n={n} c={c:<8.3g} r={r:<8.4g}: old phi_2 <= {old:.3e}   new phi <= {new:.3e}   leading term {lead:.3e}   ratio old/new = {old/new:.3g}")
