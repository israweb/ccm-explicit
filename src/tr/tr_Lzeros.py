# Zeros of L(s,chi_7) on the critical line (Hardy Z sign changes) with gamma in (T1, T2].  Used by tr_zero_side.py.
# Usage: python3 tr_Lzeros.py T1 T2 out.json    (scan step 0.05, Illinois refinement to ~1e-10)
import sys, json, math
from flint import arb, ctx, dirichlet_char
ctx.prec = 64
T1, T2, out = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
chi = [c for c in (dirichlet_char(7, k) for k in range(1, 7)) if c.order() == 2][0]
Z = lambda t: float(chi.hardy_z(arb(t)).real.mid())
zs = []; h = 0.05; t = T1; prev = Z(t)
while t < T2:
    t2 = t + h; cur = Z(t2)
    if prev*cur < 0:
        a, b, fa, fb = t, t2, prev, cur; side = 0
        for _ in range(30):
            m = (a*fb - b*fa)/(fb - fa); fm = Z(m)
            if fm*fb > 0:
                b, fb = m, fm
                if side == -1: fa /= 2
                side = -1
            else:
                a, fa = m, fm
                if side == 1: fb /= 2
                side = 1
            if b - a < 1e-10 or fm == 0: break
        zs.append((a + b)/2 if b - a < 1e-6 else m)
    prev, t = cur, t2
print(len(zs), 'zeros in', T1, T2)
json.dump(zs, open(out, 'w'))
