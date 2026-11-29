import re, math
import mpmath as mp
from cert_defect import eigvec
z52=mp.zeta(2.5); z3=mp.zeta(3)-1; z2=mp.zeta(2)-1
def consts(c):
    k=mp.mpf(0.71)/c; S=mp.mpf(0.064)/c; r=1+mp.mpf(18)/c**2
    G0=mp.mpf(2.07)*(1+k)*mp.e**(S/2)*mp.sqrt(r)
    G1=2*mp.pi*mp.mpf(2.482)*(1+k)**2*mp.e**(S/2)*mp.sqrt(r)
    return G0,G1
def Tbound(D, lam, s, c):
    G0,G1=consts(c); sig=s.real; a=abs(s); Ps=a*a+7*a+20
    Q=z52*Ps/mp.sqrt(4*sig+6)+G0*z3*(a+4)+G1*z2*lam**2
    return mp.sqrt(D)*lam**(-mp.mpf(3.5)-sig)*Q/(2*mp.pi**2), (z52*Ps/mp.sqrt(4*sig+6), G0*z3*(a+4), G1*z2*lam**2)
print("=== (1) |T_n(s)| from lemma34_check logs vs new bound (Lemma 14')")
for L2 in (7,10,13):
    txt=open(f'./l34_b_{L2}.log').read()
    lam=mp.sqrt(L2); c=2*mp.pi*L2
    D={int(m.group(1)):mp.mpf(m.group(2)) for m in re.finditer(r"n=(\d) chi=\S+ \(c\^2/2=\d+\) 1-mu\^2=(\S+)",txt)}
    worst={0:0,4:0}; worstNeon={0:0,4:0}
    for m in re.finditer(r"n=(\d) Re s=\s*(\S+) Im s=(\S+)c\s+\|T\|=(\S+) bound=(\S+)",txt):
        n=int(m.group(1)); sr=mp.mpf(m.group(2)); fr=mp.mpf(m.group(3)); T=mp.mpf(m.group(4)); Bn=mp.mpf(m.group(5))
        s=mp.mpc(sr,fr*c); B,parts=Tbound(D[n],lam,s,c)
        worst[n]=max(worst[n],T/B); worstNeon[n]=max(worstNeon[n],T/Bn)
    print(f" lam^2={L2} c={float(c):.2f}: D0={mp.nstr(D[0],4)} D4={mp.nstr(D[4],4)}; max |T|/newbound: n0 {mp.nstr(worst[0],3)}, n4 {mp.nstr(worst[4],3)};  (Neon bound, C0=3: {mp.nstr(worstNeon[0],3)}, {mp.nstr(worstNeon[4],3)})")
print("=== (2) pointwise outer bounds, normalized phi(t)=Psi^(ct), t in [2,40]")
for L2 in (7,13):
    c=2*mp.pi*L2; cf=float(c)
    for n in (0,4):
        ks,x,chi,res=eigvec(cf,n,int(1.1*cf)+80)
        mp.mp.dps=60
        al=[x[i]*mp.sqrt(ks[i]+mp.mpf(1)/2) for i in range(len(ks))]
        def ph(t):  # Psi^(c t) up to global phase; returns (phi, dphi/dt)
            w=c*t; v=0; dv=0
            for i,k in enumerate(ks):
                jk=mp.sqrt(mp.pi/(2*w))*mp.besselj(k+0.5,w); djk=mp.sqrt(mp.pi/(2*w))*mp.besselj(k+0.5,w,1)-jk/(2*w)
                sg=(-1)**(k//2); v+=al[i]*2*sg*jk; dv+=al[i]*2*sg*djk*c
            return v,dv
        lam=mp.sqrt(L2); a=chi/c**2
        D=None
        # D from deficit identity: int_1^inf phi^2 = D/(2 lam^2); use quadrature on [1,T]+tail estimate only for display
        f2,df2=ph(mp.mpf(2)); E2=f2**2+(3/(4*c**2-chi))*df2**2
        I12=mp.quad(lambda t: ph(t)[0]**2,mp.linspace(1,2,41))
        p2=3*(4-a)
        worst=0; worstd=0
        for t in mp.linspace(2,40,191):
            f,df=ph(t); Pt=(t*t-1)*(t*t-a)
            bf=(p2/Pt)**0.25*mp.sqrt(E2)*(1+0.71/c)*mp.e**(0.032/c)
            bd=mp.sqrt(E2)*(1+0.71/c)**2*mp.e**(0.032/c)*c*(p2*Pt)**0.25/(t*t-1)
            worst=max(worst,abs(f)/bf); worstd=max(worstd,abs(df)/bd)
        print(f" lam^2={L2} n={n}: chi/c^2={mp.nstr(a,3)}; E(2)={mp.nstr(E2,4)} <= int_1^2 E ? int_1^2 phi^2={mp.nstr(I12,4)}; max|phi(t)|/LG-bound={mp.nstr(worst,4)}; max|phi'(t)|/LG-bound={mp.nstr(worstd,4)}")
