import sys, time, math, os, numpy as np, mpmath as mp
from flint import arb, acb, arb_mat, arb_poly, acb_poly, ctx
from mpmath.calculus.quadrature import GaussLegendre
def vonM(n):
    for p in range(2,n+1):
        if all(p%r for r in range(2,int(p**0.5)+1)):
            m=p
            while m<n: m*=p
            if m==n: return p
    return 0
M_ = lambda x: x.mid() if isinstance(x,arb) else acb(x.real.mid(), x.imag.mid())
def A2s(x, d=4):
    return mp.nstr(mp.mpf(x.mid().str(30, radius=False)), d)
def run(lam2, N, prec, deg=8, NsScan=(), zlist=()):
    t0=time.time(); ctx.prec = prec; mp.mp.prec = prec
    half = arb(1)/2; q = arb(1)/4; s2 = arb(2).sqrt()
    L = arb(lam2).log(); pi = arb.pi(); gE = arb.const_euler(); c0 = 2+gE-(4*pi).log(); l2pi=(2*pi).log()
    Lam = [(n, arb(vonM(n)).log()) for n in range(2,lam2+1) if vonM(n)]
    x = arb(lam2); S = sum(l*(x/n-1) for n,l in Lam)
    JM = int(prec*0.6931/(2*math.log(lam2)))+3
    r = l2pi - sum(x**(-2*j)/(2*j*(2*j+1)) for j in range(1,JM))
    const = 2*(c0 - (S - x*L + (1+gE)*x - r)/x.sqrt())/L
    psi32 = (arb(3)/2).digamma(); logn = {n: arb(n).log() for n,_ in Lam}
    def F(w):
        b = acb(half, -w); d = acb(half, w); ebL = (b*L).exp(); edL = (-d*L).exp()
        t1 = acb(0)
        for n,l in Lam: t1 += l*((ebL - (b*logn[n]).exp())/(n*b) + (edL - (-d*logn[n]).exp())/d)
        t2 = (1+gE)*(ebL-1)/b - (L*ebL/b - (ebL-1)/(b*b))
        t3 = -l2pi*(1-edL)/d
        Sinf = (-1/(d-1))*(-psi32-gE)/2 + (1/(d*(d-1)))*(-(1+d/2).digamma()-gE)/2
        tail = acb(0)
        for j in range(1,JM):
            tail += (-(2*j+d)*L).exp()/(2*j*(2*j+1)*(2*j+d))
        return t1+t2+t3+Sinf-tail
    om = [2*pi*n/L for n in range(N+1)]
    ctx.prec = 2*prec; dl = arb(2)**(-(prec//2))
    Fv=[]; dF=[]
    for w in om:
        w2 = M_(w); Fv.append(M_(F(w2))); dF.append(M_((F(w2+dl)-F(w2-dl))/(2*dl)))
    ctx.prec = prec
    Phi = [(q+w*w)*f for w,f in zip(om,Fv)]; dPhi = [2*w*f+(q+w*w)*df for w,f,df in zip(om,Fv,dF)]
    ImPhi = [M_(p.imag) for p in Phi]; RePhi=[M_(p.real) for p in Phi]; dIm = [M_(p.imag) for p in dPhi]
    # W_{nm} = const + (2/L)(ImPhi_m-ImPhi_n)/(om_m-om_n) ; diag: const + 2RePhi_n + (2/L) dImPhi_n ; Phi(-w)=conj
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
    WE = arb_mat(N+1,N+1,[e for row in ent for e in row])
    Winv = WE.inv()
    def nrm(v): return sum(v[i,0]*v[i,0] for i in range(N+1)).sqrt()
    def dot(a,b): return sum(a[i,0]*b[i,0] for i in range(N+1))
    def midv(v): return arb_mat(N+1,1,[M_(v[i,0]) for i in range(N+1)])
    xv = arb_mat(N+1,1,[arb(1)]*(N+1))
    for it in range(8): xv = Winv*xv; xv = midv(xv*(1/nrm(xv)))
    if float(xv[0,0].mid())<0: xv = xv*(-1)
    eps = dot(xv, WE*xv)
    y = arb_mat(N+1,1,[arb((-1)**i) for i in range(N+1)])
    for it in range(12):
        y = Winv*y; y = y - xv*dot(y,xv); y = midv(y*(1/nrm(y)))
    lam1 = dot(y, WE*y)
    y3 = arb_mat(N+1,1,[arb(((i*7)%5)-2) for i in range(N+1)])
    for it in range(14):
        y3 = Winv*y3; y3 = y3 - xv*dot(y3,xv); y3 = y3 - y*dot(y3,y); y3 = midv(y3*(1/nrm(y3)))
    lam2v = dot(y3, WE*y3)
    tW = time.time()-t0
    # prolate psi_0, psi_4, psi_8 (even block indices 0,2,4), c = 2 pi lam2
    c = 2*pi*lam2; Ml = int(math.pi*lam2)+70; cf = 2*math.pi*lam2
    ks = np.arange(0,2*Ml,2).astype(float)
    dd = ks*(ks+1) + cf*cf*(2*ks*(ks+1)-1)/((2*ks+3)*(2*ks-1)); oo = cf*cf*(ks+1)*(ks+2)/((2*ks+3)*np.sqrt((2*ks+1)*(2*ks+5)))
    w_,V_ = np.linalg.eigh(np.diag(dd)+np.diag(oo[:-1],1)+np.diag(oo[:-1],-1))
    D = [arb(2*i)*(2*i+1) + c*c*(2*arb(2*i)*(2*i+1)-1)/((4*i+3)*(4*i-1)) for i in range(Ml)]
    O = [c*c*(arb(2*i)+1)*(2*i+2)/((4*i+3)*((arb(4*i)+1)*(arb(4*i)+5)).sqrt()) for i in range(Ml-1)]
    # Legendre P_{2i} as polynomials in y=x^2
    Pl = [arb_poly([1]), arb_poly([0,1])]
    for n in range(1,2*Ml-1): Pl.append((arb_poly([0,2*n+1])*Pl[n] - Pl[n-1]*n)*(arb(1)/(n+1)))
    polys=[]; Ints=[]; chiop=[float(w_[i]) for i in (0,2,4,6)]
    for idx in (0,2,4,6):
        th = arb(float(w_[idx])); xx = [arb(float(a)) for a in V_[:,idx]]
        for it in range(14):
            cp=[arb(0)]*Ml; dp=[arb(0)]*Ml; b0_=D[0]-th; cp[0]=M_(O[0]/b0_); dp[0]=M_(xx[0]/b0_)
            for i in range(1,Ml):
                den = (D[i]-th)-O[i-1]*cp[i-1]
                if i<Ml-1: cp[i]=M_(O[i]/den)
                dp[i]=M_((xx[i]-O[i-1]*dp[i-1])/den)
            yv=[arb(0)]*Ml; yv[-1]=dp[-1]
            for i in range(Ml-2,-1,-1): yv[i]=M_(dp[i]-cp[i]*yv[i+1])
            nr = sum(a*a for a in yv).sqrt(); xx=[M_(a/nr) for a in yv]
        pol = arb_poly([0])
        for i in range(Ml): pol = pol + Pl[2*i]*(xx[i]*(arb(2*i)+half).sqrt())
        polys.append(pol); Ints.append(xx[0]*s2)
    # quadrature of E(psi_j) on [0,L] in t, cos coefficients up to N
    nodes = [(arb(mp.nstr(a,int(prec*0.31))), arb(mp.nstr(b,int(prec*0.31)))) for a,b in GaussLegendre(mp.mp).calc_nodes(deg, prec)]
    lam = arb(lam2).sqrt(); brk = sorted([0.0]+[math.log(lam2/n) for n in range(1,lam2+1)])
    brk_a = [arb(0)]+sorted([(arb(lam2)/n).log() for n in range(1,lam2)], key=lambda z: float(z.mid()))+[L]
    C = [[arb(0)]*(N+1) for _ in range(3)]
    sL = 1/L.sqrt(); s2L = (2/L).sqrt(); om1 = om[1]
    for a,b in zip(brk_a[:-1],brk_a[1:]):
        hw = (b-a)/2; mdp=(a+b)/2
        for xn,wn in nodes:
            t = mdp+hw*xn; ww = wn*hw; u = t.exp()/lam; su = u.sqrt()
            kv=[arb(0)]*3; n=1
            while float((n*u/lam).mid()) <= 1.0:
                xa = n*u/lam
                for j in range(3): kv[j] += polys[j](xa)
                n+=1
            c1 = (om1*t).cos(); cm, cc = arb(1), c1
            f = [M_(ww*kv[j]*su) for j in range(3)]
            for j in range(3): C[j][0] += f[j]*sL
            for m in range(1,N+1):
                for j in range(3): C[j][m] += f[j]*cc*s2L
                cm, cc = cc, M_(2*c1*cc - cm)
    I0,I4,I8 = Ints[:3]
    conc = [1 - arb(lam2)*(Ints[j]/polys[j](arb(0)))**2 for j in range(4)]
    gl = 2*math.log(2*lam2)
    def fl(a):
        return float(mp.mpf(a.mid().str(25, radius=False)))
    print(f"   LADDER lam2={lam2}: 1-chi4={fl(conc[1]):.3e} | eps/(g(1-chi4))={fl(eps/conc[1])/gl:.3f}  lam1/(g(1-chi8))={fl(lam1/conc[2])/gl:.3f}  lam2/(g(1-chi12))={fl(lam2v/conc[3])/gl:.3f}  [g=2ln(2lam2)] | lam2/lam1={fl(lam2v/lam1):.3e}")
    g1 = arb_mat(N+1,1,[M_(I0*C[1][m]-I4*C[0][m]) for m in range(N+1)]); g2 = arb_mat(N+1,1,[M_(I0*C[2][m]-I8*C[0][m]) for m in range(N+1)])
    A11=dot(g1,WE*g1); A12=dot(g1,WE*g2); A22=dot(g2,WE*g2); B11=dot(g1,g1); B12=dot(g1,g2); B22=dot(g2,g2)
    aa=B11*B22-B12*B12; bb=-(A11*B22+A22*B11-2*A12*B12); cc_=A11*A22-A12*A12; disc=(bb*bb-4*aa*cc_).sqrt()
    th0=(-bb-disc)/(2*aa); th1=(-bb+disc)/(2*aa)
    kvn = g1*(1/nrm(g1)); 
    if float(dot(kvn,xv).mid())<0: kvn = kvn*(-1)
    ov = dot(kvn,xv)
    # roots: Newton near gamma_1 for xi and k
    g1z = arb(mp.nstr(mp.zetazero(1).imag, int(prec*0.3)))
    def Rfun(v,z):
        s = v[0,0]/z; ds = -v[0,0]/(z*z)
        for m in range(1,N+1):
            bm = v[m,0]/s2; den = z*z-om[m]*om[m]; s += bm*2*z/den; ds += bm*(-2)*(z*z+om[m]*om[m])/(den*den)
        return s, ds
    errs=[]
    for v in (xv,kvn):
        z = g1z
        for it in range(8):
            s,ds = Rfun(v,z); z = M_(z - s/ds)
        errs.append(abs(z-g1z))
    # root reality for k at several truncations
    def count(v, NS):
        k0 = v[0,0]; kk=[v[m,0]/s2 for m in range(1,NS+1)]; o2=[om[m]*om[m] for m in range(1,NS+1)]
        full = arb_poly([1])
        for a_ in o2: full = full*arb_poly([-a_,1])
        P = full*k0; X = arb_poly([0,1])
        for j in range(NS):
            qd,_ = divmod(full, arb_poly([-o2[j],1])); P = P + X*qd*(2*kk[j])
        ctx.prec = max(prec, 40*NS+2000)
        try: rts = acb_poly(P).roots(tol=1e-20, maxprec=ctx.prec*4)
        finally: ctx.prec = prec
        return sum(1 for r_ in rts if r_.imag.contains(0) and r_.real>0), len(rts)
    # --- variant with h(lambda)=0 (kills the jumps)
    one = arb(1); h1e = I0*polys[1](one)-I4*polys[0](one); h2e = I0*polys[2](one)-I8*polys[0](one)
    sv = M_(-h1e/h2e); gz = g1 + g2*sv; kz = gz*(1/nrm(gz))
    if float(dot(kz,xv).mid())<0: kz = kz*(-1)
    formz = dot(kz, WE*kz)
    z = g1z
    for it in range(8):
        s_,ds_ = Rfun(kz,z); z = M_(z - s_/ds_)
    errz = abs(z-g1z)
    tails = [ (abs(kvn[m,0])*om[m], abs(kz[m,0])*om[m]) for m in (N//2, 3*N//4, N) ]
    rz = count(kz, N)
    print(f"   edge values: psi4-comb h(lam)={A2s(h1e)}, psi8-comb={A2s(h2e)}, admixture s={A2s(sv)} | variant h(lam)=0: form/eps={A2s(formz/eps,6)}  err g1={A2s(errz)}  real roots {rz[0]}/{rz[1]}")
    print("   tail |k_n|*om_n at n=N/2,3N/4,N: jumpy k:", [A2s(a) for a,_ in tails], "  variant:", [A2s(b) for _,b in tails])
    if zlist:
        lines=[]
        for kk in zlist:
            gk = arb(mp.nstr(mp.zetazero(kk).imag, int(prec*0.3))); out=[]
            for v in (xv,kvn):
                z = gk
                for it in range(8):
                    s_,ds_ = Rfun(v,z); z = M_(z - s_/ds_)
                out.append(float(mp.log10(mp.mpf(abs(z-gk).mid().str(20,radius=False)))))
            gf = float(gk.mid()); sa = gf/(4*math.pi*lam2)
            pred = (-2*math.pi*lam2*(math.cos(math.asin(sa)) - 2*sa*(math.pi/4-math.asin(sa)/2)))/math.log(10) if sa<1 else float('nan')
            lines.append(f"{kk}:{out[0]:.1f}/{out[1]:.1f}/{pred:.1f}")
        print("   log10 err (k: true xi / prolate guess / Carbon law):", "  ".join(lines))
    if os.environ.get("CAN"):
        Nc = int(2*lam2*math.log(lam2)); Nc = min(Nc, N)
        def roots_all(v, NS):
            k0 = v[0,0]; kk=[v[m,0]/s2 for m in range(1,NS+1)]; o2=[om[m]*om[m] for m in range(1,NS+1)]
            full = arb_poly([1])
            for a_ in o2: full = full*arb_poly([-a_,1])
            P = full*k0; X = arb_poly([0,1])
            for j in range(NS):
                qd,_ = divmod(full, arb_poly([-o2[j],1])); P = P + X*qd*(2*kk[j])
            ctx.prec = max(prec, 40*NS+2000)
            try: rts = acb_poly(P).roots(tol=1e-20, maxprec=ctx.prec*4)
            finally: ctx.prec = prec
            re = sorted(float(r_.real.sqrt().mid()) for r_ in rts if r_.imag.contains(0) and r_.real>0)
            return re, len(rts)-len(re)
        rr, ncx = roots_all(kvn, Nc)
        hor = 4*math.pi*lam2; pd = mp.mp.prec; mp.mp.dps = 20
        zs=[]; kq=1
        while True:
            g_ = float(mp.zetazero(kq).imag)
            if g_>hor: break
            zs.append(g_); kq+=1
        mp.mp.prec = pd
        import bisect
        def dist(g_):
            i = bisect.bisect_left(rr, g_); return min(abs(rr[j]-g_) for j in (i-1,i) if 0<=j<len(rr))
        ds = [dist(g_) for g_ in zs]
        def errN(v, NS):
            z = g1z
            for it in range(8):
                s_ = v[0,0]/z; d_ = -v[0,0]/(z*z)
                for m in range(1,NS+1):
                    bm = v[m,0]/s2; den = z*z-om[m]*om[m]; s_ += bm*2*z/den; d_ += bm*(-2)*(z*z+om[m]*om[m])/(den*den)
                z = M_(z - s_/d_)
            return abs(z-g1z)
        sa = 14.134725/(hor); law = math.exp(-2*math.pi*lam2*(math.cos(math.asin(sa)) - 2*sa*(math.pi/4-math.asin(sa)/2)))
        omN = float(om[Nc].mid()); below = [r_ for r_ in rr if r_ < omN]; nzb = sum(1 for g_ in zs if g_ < omN)
        mism = max((abs(a_-b_)/(2*math.pi/math.log(max(b_,7)/(2*math.pi))) for a_,b_ in zip(below, zs)), default=0)
        ext = sorted([r_ for r_ in rr if r_ > omN], reverse=True); cc2 = (2*math.pi*lam2)**2
        afit = [math.pi*(j+0.5)*ext[j] for j in range(min(4,len(ext)))]
        print(f"   SPEC lam2={lam2}: om_N={omN:.1f}; roots below edge {len(below)} vs zeros below edge {nzb}; worst pairing error {mism:.2f} of local spacing | extra above edge {len(ext)} (lam2/2={lam2/2:.1f}); a_j=pi(j+1/2)z_j: {[round(a_) for a_ in afit]} ; (c^2-chi0)/2={(cc2-chiop[0])/2:.0f}, (c^2-chi4)/2={(cc2-chiop[1])/2:.0f}, (c^2-chi8)/2={(cc2-chiop[2])/2:.0f}")
        half_ok = sum(1 for g_,d_ in zip(zs,ds) if d_ < 0.25*2*math.pi/math.log(max(g_,7)/(2*math.pi)))
        print(f"   CANON lam2={lam2}: N_crit={Nc}  real roots {len(rr)}/{Nc} (complex {ncx})  zeta zeros below horizon {hor:.1f}: {len(zs)} ; matched <1e-6: {sum(d<1e-6 for d in ds)}, <1e-3: {sum(d<1e-3 for d in ds)}, < quarter spacing: {half_ok} ; err g1 at N_crit = {A2s(errN(kvn,Nc))} (law {law:.2e}) ; extra roots = {len(rr)-len(zs)}")
    scan = {}
    for NS in NsScan:
        if NS<=N:
            try: scan[NS] = count(kvn, NS)
            except Exception as e: scan[NS] = ("fail",str(e)[:30])
    rx = count(xv,N)
    print(f"lam2={lam2} N={N} om_N/(2pi lam2)={float((om[N]/(2*pi*lam2)).mid()):.2f} prec={prec}: eps={A2s(eps)} lam1/eps={A2s(lam1/eps)} | form(k)/eps={A2s(A11/B11/eps,6)} 1-ov^2={A2s(1-ov*ov)} | Ritz3: th0/eps={A2s(th0/eps,6)} th1/lam1={A2s(th1/lam1,6)} | err g1: xi {A2s(errs[0])}, k {A2s(errs[1])} | real roots xi {rx[0]}/{rx[1]} | k: "+", ".join(f"{a}:{b[0]}/{b[1]}" for a,b in scan.items())+f" | {tW:.0f}s+{time.time()-t0-tW:.0f}s")
    sys.stdout.flush()
if __name__=="__main__":
    import os
    lam2=int(sys.argv[1]); N=int(sys.argv[2]); prec=int(sys.argv[3]); run(lam2,N,prec,deg=int(os.environ.get("DEG","8")),NsScan=[int(a) for a in sys.argv[4:]], zlist=[int(a) for a in os.environ.get("ZL","").split(",") if a])
