# sub5: мост xi (мин. вектор формы Вейля на окне) vs k_lambda. Матрица W = копия построения из ccm_arb.py; k_lambda из flam2.FL2 (C_n=(-1)^n sqrt(2/L) F(om_n)).
import sys, time, math, os, json, numpy as np, mpmath as mp
from flint import arb, acb, arb_mat, ctx
from ccm_arb import vonM, M_
import flam2
def run(lam2, N, prec, nz=3):
    t0 = time.time(); ctx.prec = prec; mp.mp.prec = prec
    dps = int(prec*0.30103)
    half = arb(1)/2; q = arb(1)/4; s2 = arb(2).sqrt()
    L = arb(lam2).log(); pi = arb.pi(); gE = arb.const_euler(); c0 = 2+gE-(4*pi).log(); l2pi=(2*pi).log()
    Lam = [(n, arb(vonM(n)).log()) for n in range(2,lam2+1) if vonM(n)]
    x = arb(lam2); S = sum(l*(x/n-1) for n,l in Lam)
    JM = int(prec*0.6931/(2*math.log(lam2)))+3
    r = l2pi - sum(x**(-2*j)/(2*j*(2*j+1)) for j in range(1,JM))
    const = 2*(c0 - (S - x*L + (1+gE)*x - r)/x.sqrt())/L
    logn = {n: arb(n).log() for n,_ in Lam}
    def F(w):
        b = acb(half, -w); d = acb(half, w); ebL = (b*L).exp(); edL = (-d*L).exp()
        t1 = acb(0)
        for n,l in Lam: t1 += l*((ebL - (b*logn[n]).exp())/(n*b) + (edL - (-d*logn[n]).exp())/d)
        t2 = (1+gE)*(ebL-1)/b - (L*ebL/b - (ebL-1)/(b*b))
        t3 = -l2pi*(1-edL)/d
        Sinf = (-1/(d-1))*(-(arb(3)/2).digamma()-gE)/2 + (1/(d*(d-1)))*(-(1+d/2).digamma()-gE)/2
        tail = acb(0)
        for j in range(1,JM): tail += (-(2*j+d)*L).exp()/(2*j*(2*j+1)*(2*j+d))
        return t1+t2+t3+Sinf-tail
    om = [2*pi*n/L for n in range(N+1)]
    ctx.prec = 2*prec; dl = arb(2)**(-(prec//2)); Fv=[]; dF=[]
    for w in om:
        w2 = M_(w); Fv.append(M_(F(w2))); dF.append(M_((F(w2+dl)-F(w2-dl))/(2*dl)))
    ctx.prec = prec
    Phi = [(q+w*w)*f for w,f in zip(om,Fv)]; dPhi = [2*w*f+(q+w*w)*df for w,f,df in zip(om,Fv,dF)]
    ImPhi = [M_(p.imag) for p in Phi]; RePhi=[M_(p.real) for p in Phi]; dIm = [M_(p.imag) for p in dPhi]
    def Wu(n,m):
        if n==m: a=abs(n); return const + 2*RePhi[a] + 2*dIm[a]/L
        im_n = ImPhi[n] if n>=0 else -ImPhi[-n]; im_m = ImPhi[m] if m>=0 else -ImPhi[-m]
        on = om[n] if n>=0 else -om[-n]; omm = om[m] if m>=0 else -om[-m]
        return const + 2*(im_m-im_n)/(L*(omm-on))
    ent=[[None]*(N+1) for _ in range(N+1)]
    for j in range(N+1):
        for k in range(j,N+1):
            v = Wu(0,0) if (j==0 and k==0) else (s2*Wu(0,k) if j==0 else Wu(j,k)+Wu(j,-k))
            ent[j][k]=M_(v); ent[k][j]=ent[j][k]
    sym = max(abs(float(( (ent[j][k]-ent[k][j])).mid())) for j in range(N+1) for k in range(N+1))
    Wm = mp.matrix(N+1,N+1)
    for j in range(N+1):
        for k in range(N+1): Wm[j,k] = mp.mpf(ent[j][k].mid().str(dps+15, radius=False))
    t1=time.time()-t0
    # --- k_lambda from FL2 (exact)
    f = flam2.FL2(lam2, prec=max(1000, int(45*lam2+500), prec+200))
    ctx.prec = f.prec
    Lf = f.L
    Ck = []
    for n in range(N+1):
        wn = 2*arb.pi()*n/Lf
        Fn = f.Fr(wn)
        Ck.append(((-1)**n)*(Lf.sqrt()**-1 if n==0 else (2/Lf).sqrt())*Fn)
    ctx.prec = prec
    kv = mp.matrix([mp.mpf(c.mid().str(dps+15, radius=False)) for c in Ck])
    h1 = mp.mpf(f.h1.mid().str(30, radius=False))
    t2=time.time()-t0
    mp.mp.dps = dps
    # --- spectrum
    E, Q = mp.eigsy(Wm)
    idx = sorted(range(N+1), key=lambda i: E[i]); ev = [E[i] for i in idx]
    xi = Q[:, idx[0]]; 
    if xi[0] < 0: xi = -xi
    ev2 = [Q[:, idx[i]] for i in range(3)]
    t3=time.time()-t0
    nrm = lambda v: mp.sqrt(sum(a*a for a in v))
    dot = lambda a,b: sum(p*q_ for p,q_ in zip(a,b))
    k = kv/nrm(kv)
    # sign of k relative to xi
    if dot(k, xi) < 0: k = -k
    Wk = Wm*k; eta = dot(k, Wk)
    res = nrm(Wk - eta*k)
    ov = dot(xi,k); d1 = 1-abs(ov); dn = nrm(xi-k)
    parity = [ (sum(abs(Q[j,idx[i]]) for j in range(0,0)) ) for i in range(3)]
    comp = [mp.nstr(abs(dot(Q[:, idx[i]], k)),6) for i in range(1,7)]
    tailE = mp.nstr(nrm(k - ov*xi - sum((dot(Q[:, idx[i]],k)*Q[:, idx[i]] for i in range(1,6)), mp.matrix(N+1,1))),6)
    out = dict(comp=comp, tail_beyond_e6=tailE, lam2=lam2, N=N, prec=prec, dps=dps, eps=[mp.nstr(e,12) for e in ev[:4]], 
        gap=mp.nstr(ev[1]-ev[0],8), ratio01=mp.nstr(ev[0]/ev[1],8), ratio12=mp.nstr(ev[1]/ev[2],8),
        eta=mp.nstr(eta,10), res=mp.nstr(res,10), one_minus_ov=mp.nstr(d1,10), dist=mp.nstr(dn,10),
        quasi=mp.nstr(res/(ev[1]-ev[0]),10), quasi_eta=mp.nstr(res/(ev[1]-eta),10),
        e_c=mp.nstr(mp.e**(-2*mp.pi*lam2),6), e_2c=mp.nstr(mp.e**(-4*mp.pi*lam2),6), h1=mp.nstr(h1,8),
        ev_all_pos=bool(all(e>0 for e in ev)), min_ev_gap_to_third=mp.nstr(ev[2]-ev[1],8),
        eps_over_eta=mp.nstr(ev[0]/eta,8), t=(t1,t2-t1,t3-t2))
    # даже-вектор: в cos-базисе всё чётно по построению; проверка по сопряжению не нужна
    # --- нули преобразования Фурье: R(z) = b0/z + sum b_m 2z/(z^2-om_m^2), b0=v0, b_m=v_m/sqrt2
    omf = [mp.mpf(o.mid().str(dps+10, radius=False)) for o in om]
    def Rf(v):
        b0=v[0]; bm=[v[m]/mp.sqrt(2) for m in range(1,N+1)]
        return lambda z: b0/z + sum(bm[m-1]*2*z/(z*z-omf[m]**2) for m in range(1,N+1))
    Rx = Rf(xi); Rk = Rf(k)
    zz = [mp.zetazero(j).imag for j in range(1,nz+1)]
    Fz = []
    for j,g in enumerate(zz):
        zx = mp.findroot(Rx, g, tol=mp.mpf(10)**(-dps+10), maxsteps=50)
        zk = mp.findroot(Rk, g, tol=mp.mpf(10)**(-dps+10), maxsteps=50)
        ctx.prec = f.prec
        try:
            zF = mp.findroot(lambda t: mp.mpf(f.Fr(arb(mp.nstr(t, dps+10))).str(dps+10, radius=False)), g, tol=mp.mpf(10)**(-dps+10), maxsteps=50)
        except Exception as e: zF = mp.nan
        ctx.prec = prec
        out.setdefault('zeros',[]).append(dict(j=j+1, zeta=mp.nstr(g,25), xi_minus_zeta=mp.nstr(zx-g,4), k_trunc_minus_zeta=mp.nstr(zk-g,4),
            F_minus_zeta=mp.nstr(zF-g,4), xi_minus_F=mp.nstr(zx-zF,4), xi_minus_ktrunc=mp.nstr(zx-zk,4), xi=mp.nstr(zx,25)))
    out['t_tot']=time.time()-t0
    return out
if __name__=="__main__":
    lam2=int(sys.argv[1]); N=int(sys.argv[2]); prec=int(sys.argv[3])
    o = run(lam2,N,prec)
    print(json.dumps(o, ensure_ascii=False, indent=1)); 
    open(f"sub5_res_{lam2}_{N}.json","w").write(json.dumps(o, ensure_ascii=False, indent=1))
