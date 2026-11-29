import numpy as np, math
from scipy.integrate import solve_ivp
from cert_defect import eigvec
res=[]
for L2 in (3.2,4,5,6.3):
    c=2*math.pi*L2
    for n in (0,1,4):
        chi=float(eigvec(c,n,int(1.1*c)+80)[2]); a=chi/c**2
        q=lambda t: c*c*t*t-chi
        # series start at t=1+e: phi=1+b1 x, x=t-1, (p phi')'+q phi=0, p=x(2+x): b1=-q(1)/2
        e=1e-7; b1=-q(1.0)/2
        y0=[1+b1*e, b1]
        def f(t,y): # y=[phi, P=p phi']
            p=t*t-1; return [y[1]/p, -q(t)*y[0]]
        y0=[1+b1*e, (e*(2+e))*b1]
        T=400.0
        sol=solve_ivp(f,[1+e,T],y0,rtol=1e-11,atol=1e-14,dense_output=True,max_step=0.01)
        tt=np.linspace(1+e,T,4_000_001); Y=sol.sol(tt); ph=Y[0]; dph=Y[1]/(tt*tt-1)
        E=ph**2+(tt*tt-1)/(q(tt))*dph**2
        dt=tt[1]-tt[0]
        I=np.trapezoid(ph**2,tt)+ (E[-1]/2)*1.0/(T)*T  # tail ~ int_T^inf amp^2/2 ~ E(T)T/2... crude add
        i2=np.searchsorted(tt,2.0); E2=E[i2]
        mono=np.all(np.diff(E[i2:])<=1e-12*E[0])
        Pt=lambda t:(t*t-1)*(t*t-a)
        m2=tt>=2
        bf=(3*(4-a)/Pt(tt[m2]))**0.25*np.sqrt(E2)*(1+0.71/c)*math.exp(0.032/c)
        bd=np.sqrt(E2)*(1+0.71/c)**2*math.exp(0.032/c)*c*(3*(4-a)*Pt(tt[m2]))**0.25/(tt[m2]**2-1)
        r1=np.max(np.abs(ph[m2])/bf); r2=np.max(np.abs(dph[m2])/bd)
        r3=np.max(np.abs(ph[m2])*tt[m2]/(4*abs(ph[0]))); r4=np.max(np.abs(dph[m2])*tt[m2]/(8*math.pi*math.sqrt(L2)*abs(ph[0])*(1/ math.sqrt(L2))*math.sqrt(L2)/math.sqrt(L2)))
        # Neon pointwise in normalized form: |phi(t)|<=(4/t)|phi(1)|, |phi'(t)| <= 8 pi lam * lam /t |phi(1)| ... (Phi'=lam^{-1/2}phi', Phi=lam^{1/2}phi): |phi'(t)|<=8 pi lam^2 |phi(1)|/t = 4c|phi(1)|/t
        r4=np.max(np.abs(dph[m2])*tt[m2]/(4*c*abs(ph[0])))
        print(f"lam^2={L2} n={n} a=chi/c^2={a:.4f}: E nonincreasing on [2,T]: {mono}; E(2)/(2 int_1^T phi^2)={E2/(2*I):.4f} (bound 1+18/c^2={1+18/c**2:.4f}); E(1)/E(2)={E[0]/E2:.3g}; max|phi|/LGbound={r1:.4f}; max|phi'|/LGbound={r2:.4f}; Neon: max t|phi(t)|/(4|phi(1)|)={r3:.4f}, max t|phi'|/(4c|phi(1)|)={r4:.4f}", flush=True)
