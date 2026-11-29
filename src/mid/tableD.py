# Numerical sanity table for Theorem D:  ln W(z)  vs  ln(2/sqrt3) + pi lam2 S(x) + S1(x),  x = z/(4 pi lam2) (complex)
import sys, math, cmath
sys.path.insert(0, '.')
from flam2 import FL2
from flint import acb, arb
def g(s): return s*(s-1)/2*(acb(arb.pi())**(-s/2))*(s/2).gamma()
def Wz(f, z):
    z = acb(z); iz = acb(0,1)*z
    def Mh(zz):
        izz = acb(0,1)*zz; t = acb(0)
        for j in range(len(f.beta)): t += f.B[j]/(f.beta[j]+izz)
        return t
    s = acb(0.5) + iz; lam = f.lam
    v = ((iz*f.lnlam).exp()*Mh(z)/g(s) + ((-iz)*f.lnlam).exp()*Mh(-z)/g(1-s))/2
    return complex(float(v.real.mid()), float(v.imag.mid()))
S  = lambda x: 2*(x*cmath.asin(x) + cmath.sqrt(1-x*x) - 1)
S1 = lambda x: -2.25*cmath.log((1+cmath.sqrt(1-x*x))/2) - 0.25*cmath.log(1-x*x)
if __name__=="__main__":
  for lam2 in [int(a) for a in sys.argv[1:]] or [13]:
     f = FL2(lam2); E = 4*math.pi*lam2
     print(f"lam2={lam2}  c={2*math.pi*lam2:.3f}")
     print(" x    Im z |W|             exp(pi l2 ReS)   |W|/exp(pi l2 ReS)  Re(lnW-pred)  Im(lnW-pred)  lam2*|lnW-pred|")
     for x in (0.1, 0.3, 0.5):
         for y in (0.0, 0.5, 1.0):
             z = complex(E*x, y); xc = z/E
             Wv = Wz(f, z)
             pred = math.log(2/math.sqrt(3)) + math.pi*lam2*S(xc) + S1(xc)
             d = cmath.log(Wv) - pred
             # fix branch of imaginary part
             im = (d.imag + math.pi) % (2*math.pi) - math.pi
             print(f" {x:.1f}  {y:.1f}  {abs(Wv):.6e}   {math.exp(math.pi*lam2*S(xc).real):.6e}   {abs(Wv)/math.exp(math.pi*lam2*S(xc).real):.6f}        {d.real:+.5f}      {im:+.5f}      {lam2*abs(complex(d.real,im)):.3f}", flush=True)
