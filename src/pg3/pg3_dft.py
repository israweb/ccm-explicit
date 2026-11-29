# pg3_dft.py -- RIGOROUS (arb) bound of sup|G2| for the partner, formal_partner_G3.md sec. 5.
#   Wm(z,eps)/W0 = (1 + eps w1)/sqrt(1 + eps^2 a1),  w1 = (z^2/16 - 3/32)/pi,  a1 = 15/(512 pi^2)   (pg3_quasi.py)
#   G(z,nu) = ln(Wm/W0) - S(x)/(2nu) - S1d(x),  x = z nu/2,  eps = 2 pi nu,
#   S1d(x) = -3/4 ln((1+sqrt(1-x^2))/2) - 1/4 ln(1-x^2);   G = -3 nu/16 + nu^2 G2(z,nu).
# Same scheme as g3_dft.py (crude bound on big torus, 2-D DFT with aliasing bound).
import sys, time
sys.path.insert(0, '.')
from flint import arb, acb, ctx
import g3_dft as GD
ctx.prec = 200
pi = arb.pi()
a1 = arb(15)/(512*pi**2)
def lnWr(z, eps): return (1 + eps*(z**2/16 - acb(3)/32)/pi).log() - (1 + eps**2*a1).log()/2
def S1d(x):
    r = (1 - x*x).sqrt(); return -acb(3)/4*((1 + r)/2).log() - acb(1)/4*(1 - x*x).log()
def G(z, nu): return lnWr(z, 2*pi*nu) - GD.S_over_2nu(z, nu) - S1d(z*nu/2)
def G2(z, nu): return (G(z, nu) + 3*nu/16)/nu**2
if __name__ == '__main__':
    nu0 = 1/(2*pi*13)
    # sanity: Taylor check of G2 at small point
    zt, nt = acb('0.3'), acb('1e-6')
    print("G2(0.3, 1e-6) =", G2(zt, nt).str(8), "  expected ~ -(0.3^4)/128 - 11*0.09/128 - 39/512 =", -(0.3**4)/128 - 11*0.09/128 - 39/512)
    for R0 in (2, 4, 6):
        t0 = time.time()
        rz = (arb(R0)**2 + 1).sqrt(); rn = nu0; Rz = rz*arb(3)/2; Rn = 2*rn
        GD.STATS['cells'] = 0
        B = GD.crude_sup(G2, Rz, Rn, 64, 16, cap=arb(10)**6)
        N1, N2 = 64, 40
        vals = [[G2(acb(rz)*acb(0, 2*pi*l/N1).exp(), acb(rn)*acb(0, 2*pi*m/N2).exp()) for m in range(N2)] for l in range(N1)]
        C = GD.dft2(vals, N1, N2)
        Ssum = sum((abs(C[j][k]) for j in range(N1) for k in range(N2)), arb(0))
        q1 = rz/Rz; q2 = rn/Rn
        T = B*(q1**N1 + q2**N2 - q1**N1*q2**N2)/((1-q1)*(1-q2))
        gm = max(abs(vals[l][m]).upper() for l in range(N1) for m in range(N2))
        sup = Ssum + 2*T
        lead = {(j, k): (C[j][k]/(acb(rz)**j*acb(rn)**k)) for (j, k) in ((0, 0), (2, 0), (4, 0), (0, 1))}
        print(f"R0={R0}: polydisc |z|<={float(rz.mid()):.4f}, |nu|<={float(rn.mid()):.6f} (lam^2>=13); big radii x1.5, x2; cells {GD.STATS['cells']}")
        print(f"   crude B <= {B.upper().str(5)};  DFT {N1}x{N2}: sum|c_jk| <= {Ssum.upper().str(6)},  T <= {T.upper().str(3)}")
        print(f"   => sup |G2| <= {sup.upper().str(6)}   (grid max = {gm.str(5)});  sup|G2|/(4 pi^2) <= {(sup/(4*pi**2)).upper().str(5)}  [{time.time()-t0:.0f}s]")
        print("   Taylor coefficients of G2 from DFT: " + ", ".join(f"a{jk}={complex(float(v.real.mid()), float(v.imag.mid())):.6g}" for jk, v in lead.items()), flush=True)
