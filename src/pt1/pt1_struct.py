# pt1_struct.py -- partner F^(d) (odd chi_d, single odd prolate psi_1): exact decomposition F = W Xi_chi + R
# and the explicit remainder bound (Lemma 14' with n=1 transferred).  usage: python pt1_struct.py N [d=7]
# p7 normalisation (p7_lib.P7): Phi(z) = N^{s/2} sum chi(n) n^{-s} int_{n/N}^1 Psi_1(y) y^{s-1} dy, N = d*lam^2, c = 2 pi lam^2.
# Theory (formal_partner.md sec.1):  F_p7 = lam^{1/2} F,  W = (1/(2 sqrt d)) [lam^{iz} pi^{(s+1)/2} m(s)/Gamma((s+1)/2) + (z->-z)],
#   m(s) = int_0^1 Psi_1 y^{s-1} dy,  Xi_chi = (d/pi)^{(s+1)/2} Gamma((s+1)/2) L(s,chi),
#   R = -(1/2)[ d^{(1-s)/2} T(s) + d^{s/2} T(1-s) ],  |T(s)| <= B1(s)  (Lemma 14', n=1).
import sys, math, json
sys.path.insert(0, '.')
import pt1_lib
from flint import acb, arb, dirichlet_char, ctx
N = int(sys.argv[1]); dmod = int(sys.argv[2]) if len(sys.argv) > 2 else 7
pt1_lib.DMOD = dmod; pt1_lib.CHI = tuple(0 if k == 0 else (1 if pow(k, (dmod-1)//2, dmod) == 1 else -1) for k in range(dmod))
P = pt1_lib.PD(N); c = P.c; lam2 = N/dmod; lam = math.sqrt(lam2)
assert abs(c - 2*math.pi*lam2) < 1e-9
chi = [x for x in (dirichlet_char(dmod, k) for k in range(1, dmod)) if x.order() == 2][0]
assert all(int(round(float(chi(k).real.mid()))) == pt1_lib.CHI[k] for k in range(1, dmod))
pi = arb.pi(); half = acb(0.5); d = arb(dmod)
def m(s):
    t = acb(0)
    for j in range(P.Ml): t += P.a[j]/(P.beta[j]+s)
    return t
def Wp7(z):
    z = acb(z); s = half + acb(0, 1)*z
    def part(zz, ss): return (acb(0, 1)*zz*P.lnN/2 - acb(0,1)*zz*d.log()/2).exp()*(acb(pi)**((ss+1)/2))*m(ss)/((ss+1)/2).gamma()
    # lam^{iz} = (N/d)^{iz/2}
    return (arb(N)/arb(dmod)).sqrt().sqrt()/(2*d.sqrt())*(part(z, s) + part(-z, 1-s))
def Xi(z):
    z = acb(z); s = half + acb(0, 1)*z
    return ((d/pi)**((s+1)/2))*((s+1)/2).gamma()*acb.dirichlet_l(s, chi)
# certified D_1 upper bound: grid nodes c_i = 20 + i/2 (sc_grid, [20,40)), 40 + i/2 (grid, [40,240]); D_1 decreasing in c
def D1ub(cc):
    best = None
    for fn in ('./sc_grid_0.jsonl', './sc_grid_1.jsonl', './grid_0.jsonl', './grid_1.jsonl'):
        for line in open(fn):
            r = json.loads(line)
            if r['n'] == 1 and r['c'] <= cc and (best is None or r['c'] > best[0]): best = (r['c'], float(r['ub']))
    return best
z25, z3, z2m1 = 1.341487257250917, 1.2020569031595942, math.pi**2/6-1
def B1(s, cc, D1):   # Lemma 14' bound for |T_1(s)|, s complex (python complex)
    G0, G1 = (2.13, 16.3) if cc >= 40 else (2.20, 17.2)
    sig = s.real; a = abs(s); Ps = a*a + 7*a + 20
    return math.sqrt(D1)/(2*math.pi**2*lam**(3.5+sig))*(z25*Ps/math.sqrt(4*sig+6) + G0*(z3-1)*(a+4) + G1*z2m1*lam2)
def Rbound(z, cc, D1):
    s = 0.5 + 1j*z; sig = s.real
    return 0.5*(dmod**((1-sig)/2)*B1(s, cc, D1) + dmod**(sig/2)*B1(1-s, cc, D1))
def f(x): return complex(float(x.real.mid()), float(x.imag.mid()))
db = D1ub(c)
print(f"N={N} d={dmod} lam2={lam2:.4f} c={c:.4f}  D1 ub(node c={db[0] if db else None})={db[1] if db else None}  prec={P.prec}")
print(" z            |F|          |W Xi|       |R|=|F-W Xi|   bound(lam^1/2 * Rbound)  |R|/bound   |R|/(c^{3/4}e^{-c})")
out = []
for z in [0.0, 3.3, 0.1*c, 0.25*c, 0.5*c, 0.75*c, 0.9*c, complex(0.3*c, 1.0), complex(0.6*c, -1.0), complex(5.0, 0.5)]:
    zz = acb(z.real, z.imag) if isinstance(z, complex) else acb(z)
    Fv = P.F(zz); Wv = Wp7(zz); Xv = Xi(zz); R = Fv - Wv*Xv
    zc = complex(z)
    bd = math.sqrt(lam)*Rbound(zc, c, db[1]) if db else float('nan')
    r = abs(f(R)); ref = c**0.75*math.exp(-c)
    sz = half + acb(0,1)*zz; gchi = ((d/pi)**((sz+1)/2))*((sz+1)/2).gamma()
    rel = abs(f(R/(Wv*gchi)))
    out.append(dict(z=str(zc), F=abs(f(Fv)), WXi=abs(f(Wv*Xv)), R=r, bound=bd, rel=rel, rad=float(R.real.rad())))
    print(f"    REL |R/(W g_chi)| = {rel:.4e}   |R|/(d^(1/4) c^(3/4) e^-c) = {r/(dmod**0.25*ref):.3e}")
    print(f" {str(zc):14s} {abs(f(Fv)):.4e}  {abs(f(Wv*Xv)):.4e}  {r:.4e}      {bd:.4e}            {r/bd if bd==bd else float('nan'):.3e}   {r/ref:.3e}   (rad {float(R.real.rad()):.1e})", flush=True)
json.dump(dict(N=N, c=c, out=out), open(f'./pt1_struct_{N}_d{dmod}.json', 'w'))
