# Theorem B constant K(c) for c >= 240 using the new unconditional bounds A_0<=15.0, A_4<=2533.3 (l4_cert.py, c0=240)
import os, io, contextlib, sys
os.chdir('.'); sys.path.insert(0, '.')
with contextlib.redirect_stdout(io.StringIO()):
    import assemble as AS
import mpmath as mp
A0, A4 = mp.mpf('15.0'), mp.mpf('2533.3')
for c in (240, 241, 300, 500, 1000, 1e4, 1e5, 1e6):
    k, _, _ = AS.KB(c, A0=A0, A4=A4); kr, _, _ = AS.KB(c, real=True, A0=A0, A4=A4)
    k3, _, _ = AS.KB(c, A0=A0, A4=mp.mpf(3182))
    print(f"c={c}: K(c)={mp.nstr(k,5)}  K_R(c)={mp.nstr(kr,5)}   [with A4=3182: K={mp.nstr(k3,5)}]")
lim = (2*mp.pi)**1.5/(2*mp.pi**2)*mp.zeta(2.5)/2*(4*mp.pi)**0.25*mp.sqrt(A4)
print("limit K(inf) =", mp.nstr(lim, 5))
