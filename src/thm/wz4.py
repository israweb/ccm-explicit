# Argument-principle count of zeros-minus-poles of the symmetrized W(z) = 1/2[M(s)/g(s) + M(1-s)/g(1-s)], s=1/2+iz,
# in rectangles |Re z|<=x0*4*pi*lam2, |Im z|<=H.  Known poles: z=+-i/2 with residue ~ h(0) (tiny).
import math, sys, mpmath as mp
from flam2 import FL2
from flint import acb
mp.mp.dps=40
lam2=float(sys.argv[1]) if len(sys.argv)>1 else 13
f=FL2(lam2)
def Mh(z):
    iz=acb(0,1)*acb(z); s=acb(0)
    for j in range(len(f.beta)): s+=f.B[j]/(f.beta[j]+iz)
    return mp.mpc(s.real.mid().str(30,radius=False), s.imag.mid().str(30,radius=False))
def g(s): return 0.5*s*(s-1)*mp.power(mp.pi,-s/2)*mp.gamma(s/2)
def W(z):
    z=mp.mpc(z); s=0.5+1j*z
    lam=mp.sqrt(lam2); return 0.5*(mp.power(lam,1j*z)*Mh(complex(z))/g(s)+mp.power(lam,-1j*z)*Mh(complex(-z))/g(1-s))
def wind(a,b,c,d,n):
    P=[complex(a+(b-a)*k/n,c) for k in range(n)]+[complex(b,c+(d-c)*k/(n//8)) for k in range(n//8)]+[complex(b-(b-a)*k/n,d) for k in range(n)]+[complex(a,d-(d-c)*k/(n//8)) for k in range(n//8)]
    P.append(P[0]); tot=mp.mpf(0); prev=W(P[0]); mn=abs(prev)
    for p in P[1:]:
        cur=W(p); tot+=mp.arg(cur/prev); prev=cur; mn=min(mn,abs(cur))
    return float(tot/(2*mp.pi)), float(mn)
E=4*math.pi*lam2
for x0,H in ((0.5,1.0),(0.9,1.0),(1.05,1.0),(0.5,0.4)):
    print(f"lam2={lam2} x0={x0} H={H}: zeros-poles = {wind(-x0*E,x0*E,-H,H,3000)}", flush=True)
