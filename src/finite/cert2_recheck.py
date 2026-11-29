# Fully interval-arithmetic certificate (no quadrature, rigorous prolate eigenvector enclosures).
import sys, math, time, os, numpy as np, mpmath as mp
from flint import arb, acb, arb_poly, acb_poly, fmpz, ctx
M_ = lambda x: x.mid()
def up(a):  # rigorous upper bound of |a| as exact arb
    return (abs(a)).upper() if hasattr(abs(a),'upper') else abs(a).mid()+abs(a).rad()
fl = lambda a: float(mp.mpf(a.mid().str(25, radius=False)))
_G = {}
def theorem(lam2, prec=3200, Mextra=int(os.environ.get('MEXTRA','90'))):
    t0=time.time(); ctx.prec = prec
    half = arb(1)/2; s2 = arb(2).sqrt(); pi = arb.pi(); L = arb(lam2).log(); lam = arb(lam2).sqrt()
    c = 2*pi*lam2; cf = 2*math.pi*lam2; Ml = int(math.pi*lam2)+Mextra; K2 = Ml+60
    Dk = lambda i: arb(2*i)*(2*i+1) + c*c*(2*arb(2*i)*(2*i+1)-1)/((4*i+3)*(4*i-1))
    Ok = lambda i: c*c*(arb(2*i)+1)*(2*i+2)/((4*i+3)*((arb(4*i)+1)*(arb(4*i)+5)).sqrt())
    D = [Dk(i) for i in range(K2+1)]; O = [Ok(i) for i in range(K2+1)]
    ks = np.arange(0,2*Ml,2).astype(float)
    dd = ks*(ks+1) + cf*cf*(2*ks*(ks+1)-1)/((2*ks+3)*(2*ks-1)); oo = cf*cf*(ks+1)*(ks+2)/((2*ks+3)*np.sqrt((2*ks+1)*(2*ks+5)))
    w_,V_ = np.linalg.eigh(np.diag(dd)+np.diag(oo[:-1],1)+np.diag(oo[:-1],-1))
    def sturm(mu):   # rigorous number of eigenvalues of the INFINITE Jacobi matrix below mu
        neg = 0; p = D[0]-mu
        for i in range(K2):
            if p < 0: neg += 1
            elif not (p > 0): raise RuntimeError("pivot sign undetermined")
            p = D[i+1]-mu - O[i]*O[i]/p
        # tail lemma: p_K2 >= O_K2 and k(k+1) - c^2/((2k-1)^2-4) >= mu for k = 2(K2+1)  =>  all later pivots positive
        k = arb(2*(K2+1))
        if not (p > O[K2]) or not (k*(k+1) - c*c/((2*k-1)**2-4) > mu): raise RuntimeError("tail condition fails")
        return neg
    vecs=[]; errs=[]
    _MODES = ((0,0),(4,2)) + (((8,4),) if os.environ.get('PSI8') else ())
    for j,idx in _MODES:
        th = arb(float(w_[idx])); xx = [arb(float(a)) for a in V_[:,idx]]
        for it in range(int(os.environ.get('ITS','18'))):
            cp=[arb(0)]*Ml; dp=[arb(0)]*Ml; b0_=D[0]-th; cp[0]=M_(O[0]/b0_); dp[0]=M_(xx[0]/b0_)
            for i in range(1,Ml):
                den = (D[i]-th)-O[i-1]*cp[i-1]
                if i<Ml-1: cp[i]=M_(O[i]/den)
                dp[i]=M_((xx[i]-O[i-1]*dp[i-1])/den)
            yv=[arb(0)]*Ml; yv[-1]=dp[-1]
            for i in range(Ml-2,-1,-1): yv[i]=M_(dp[i]-cp[i]*yv[i+1])
            nr = sum(a*a for a in yv).sqrt(); xx=[M_(a/nr) for a in yv]          # exact midpoints
        nu2 = sum(a*a for a in xx); nu = nu2.sqrt()
        Jx = [D[i]*xx[i] + (O[i]*xx[i+1] if i+1<Ml else 0) + (O[i-1]*xx[i-1] if i>0 else 0) for i in range(Ml)]
        theta = M_(sum(a*b for a,b in zip(xx,Jx))/nu2)
        r2 = sum((a-theta*b)**2 for a,b in zip(Jx,xx)) + (O[Ml-1]*xx[Ml-1])**2
        rn = r2.sqrt()/nu
        gap = c                                                             # test levels theta -+ c
        n_lo, n_hi = sturm(theta-gap), sturm(theta+gap)
        if not (n_lo == idx and n_hi == idx+1): raise RuntimeError(f"isolation failed: {n_lo},{n_hi}")
        e = 2*rn/gap + abs(nu-1)                                           # ||x_true - xx||_2 <= e  (Davis-Kahan)
        vecs.append(xx); errs.append(e)
    e0, e4 = errs[0], errs[1]
    Pl = [arb_poly([1]), arb_poly([0,1])]
    for n in range(1,2*Ml-1): Pl.append((arb_poly([0,2*n+1])*Pl[n] - Pl[n-1]*n)*(arb(1)/(n+1)))
    def poly_of(xx):
        pol = arb_poly([0])
        for i in range(Ml): pol = pol + Pl[2*i]*(xx[i]*(arb(2*i)+half).sqrt())
        return pol
    p0, p4 = poly_of(vecs[0]), poly_of(vecs[1]); I0 = vecs[0][0]*s2; I4 = vecs[1][0]*s2
    h = p4*I0 - p0*I4
    a = [h[2*j] for j in range(Ml)]                                         # h(x) = sum a_j x^{2j}
    _G.update(a=a, L=L, lam=lam, Ml=Ml, lam2=lam2, e=(e0,e4), vecs=vecs, c=c)
    if len(vecs) > 2:
        p8 = poly_of(vecs[2]); I8 = vecs[2][0]*s2; h8 = p8*I0 - p0*I8; _G['a8'] = [h8[2*j] for j in range(Ml)]
    if os.environ.get('ONLYH'): return None
    N = int(2*lam2*math.log(lam2))
    if os.environ.get("NRULE"):
        Lf_ = math.log(lam2); N = int((2*math.pi*N/Lf_ - 3.8*lam2**(1/3))*Lf_/(2*math.pi))
    if os.environ.get("NSUB"): N = int((2*lam2 - lam2**(1/3))*math.log(lam2))
    om = [2*pi*n/L for n in range(N+1)]
    Cq = [arb(0)]*(N+1)
    lam2a = arb(lam2); isl = 1/lam.sqrt()
    for m in range(1, lam2):
        ta = (lam2a/(m+1)).log(); tb = (lam2a/m).log()
        Sj = [arb(sum(fmpz(n)**(2*j) for n in range(1,m+1))) for j in range(Ml)]
        betas = [arb(2*j)+half for j in range(Ml)]
        Aj = [a[j]*Sj[j]/lam2a**(2*j) for j in range(Ml)]
        Ea = [(b_*ta).exp() for b_ in betas]; Eb = [(b_*tb).exp() for b_ in betas]
        for n in range(N+1):
            tot = arb(0)
            ea = acb(0,-1)*om[n]*ta; eb = acb(0,-1)*om[n]*tb; pha, phb = ea.exp(), eb.exp()
            for j in range(Ml):
                val = (Eb[j]*phb - Ea[j]*pha)/acb(betas[j], -om[n])
                tot += Aj[j]*val.real
            Cq[n] += tot*isl*((1/L.sqrt()) if n==0 else (2/L).sqrt())
    CE = (lam/2).sqrt()*sum(1/arb(n).sqrt() for n in range(1,lam2+1))
    B = CE*(abs(I0)+abs(I4)+4)*(e0+e4)                                      # |C_true - Cq| <= B componentwise
    ball = arb(0,1)*B
    Cb = [x+ball for x in Cq]; nrm = sum(x*x for x in Cb).sqrt(); Cb = [x/nrm for x in Cb]
    if Cb[0] < 0: Cb = [-x for x in Cb]
    rad = max(fl(x.rad()) for x in Cb)
    ub=lambda a: mp.nstr(mp.mpf((a.abs_upper().str(8,radius=False))) ,5) if hasattr(a,'abs_upper') else str(a)
    print('   [recheck] TRUE ENCLOSURES (mpf, no float underflow): e0 =',ub(e0),' e4 =',ub(e4),' B =',ub(B),' max rad(Cb) =',ub(max((x.rad() for x in Cb), key=lambda z: z.mid())), ' rad/|mid| of Cb0 =',ub(Cb[0].rad()))
    print('   [recheck] raw e0:',e0.str(8),' B:',B.str(8))
    # certificate of roots
    a_ = [w*w for w in om[1:]]
    def P(x):   # sign-equivalent to the polynomial between two consecutive poles
        tot = Cb[0]
        for j in range(N): tot = tot + s2*Cb[j+1]*x/(x-a_[j])
        return tot
    def no_pole(lo,hi): return all((aj < lo) or (aj > hi) for aj in a_)
    full = arb_poly([1])
    for aj in a_: full = full*arb_poly([-aj,1])
    Pm = full*M_(Cb[0]); X = arb_poly([0,1])
    for j in range(N):
        qd,_ = divmod(full, arb_poly([-a_[j],1])); Pm = Pm + X*qd*(s2*M_(Cb[j+1]))
    allr_ = acb_poly(Pm).roots(tol=1e-80, maxprec=60000)
    rts = sorted((r.real.mid() for r in allr_ if r.imag.contains(0)), key=lambda q_: float(q_))
    encl=[]
    for r in rts:
        got=None
        for e in range(int(os.environ.get('ETA','75')),2,-1):
            eta = arb(10)**(-e); lo = r*(1-eta); hi = r*(1+eta); pl, ph = P(lo), P(hi)
            if no_pole(lo,hi) and ((pl>0 and ph<0) or (pl<0 and ph>0)): got=(lo,hi); break
        encl.append(got)
    allreal = len(rts)==N and all(encl) and all(float(q_)>0 for q_ in rts) and all(encl[i][1] < encl[i+1][0] for i in range(N-1))
    if os.environ.get("RIGC"):
        for r in [r for r in allr_ if not r.imag.contains(0) and r.imag > 0]:
            x0 = acb(r.real.mid(), r.imag.mid())
            Gv = acb(Cb[0]); dG = acb(0); S1 = acb(0)
            for j in range(N):
                d = 1/(x0-a_[j]); Gv += s2*Cb[j+1]*x0*d; dG -= s2*Cb[j+1]*a_[j]*d*d; S1 += d
            rho = N*abs(Gv)/abs(dG + Gv*S1)   # Laguerre: P = prod(x-a_j)*G has a root within N|P/P'| of x0
            ok = bool(rho < abs(x0.imag))
            print(f"   RIGOROUS (ball coefficients, Laguerre bound): root of P within {fl(rho.mid()+rho.rad()):.1e} of x0 = {complex(x0):.6f} (|Im x0| = {fl(abs(x0.imag)):.4f}) => non-real root certified: {ok};  z = sqrt(x0) = {complex(x0.sqrt()):.6f}")
    def xi_real(t):
        old = ctx.prec; ctx.prec = 700
        try:
            s = acb(arb(1)/2, t); return (s*(s-1)/2*(acb(arb.pi())**(-s/2))*(s/2).gamma()*s.zeta()).real
        finally: ctx.prec = old
    edge = om[N]; nz = int(edge.zeta_nzeros().unique_fmpz())
    ZD = int(os.environ.get('ZD','40')); mp.mp.dps = ZD; zeros=[]
    for kq in range(1,(nz or 0)+1):
        gg = arb(mp.nstr(mp.zetazero(kq).imag,ZD-4)); got=None
        for e in (ZD-10,24,18,12):
            lo = gg-arb(10)**(-e); hi = gg+arb(10)**(-e); a1,b1 = xi_real(lo), xi_real(hi)
            if (a1>0 and b1<0) or (a1<0 and b1>0): got=(lo,hi); break
        zeros.append(got)
    zdisj = all(zeros[i] and zeros[i+1] and zeros[i][1] < zeros[i+1][0] for i in range(len(zeros)-1))
    print(f"\n=== THEOREM lam2={lam2}: N={'N*' if os.environ.get('NRULE') else ('N_sub' if os.environ.get('NSUB') else 'N_crit')}={N}, edge om_N={fl(edge):.4f}  ({time.time()-t0:.0f}s, prec {prec} bits, Legendre terms {Ml})")
    print(f"   prolate eigenvectors enclosed rigorously: ||error||_2 <= {fl(e0):.1e} (psi_0), {fl(e4):.1e} (psi_4); eigenvalue isolation by Sturm count: ok")
    print(f"   rigorous coefficient error bound B = {fl(B):.1e}; max radius of normalized coefficient balls = {rad:.1e}")
    print(f"   all {N} eigenvalues real, positive and simple: {allreal}")
    print(f"   rigorous count of zeta zeros below the edge (Turing): {nz}; certified by sign change of xi: {sum(1 for z in zeros if z)}, enclosures disjoint: {zdisj}")
    zr = [e for e in encl if e and e[1].sqrt() < edge]
    print(f"   eigenvalues strictly below the edge: {len(zr)}")
    for i,(e,z) in enumerate(zip(encl, zeros)):
        if not (e and z): continue
        zlo, zhi = e[0].sqrt(), e[1].sqrt(); d = max(abs(zhi-z[0]), abs(z[1]-zlo))
        if os.environ.get("BRIEF") and (i+1) not in (1,2,5,10,20,50,100,150): continue
        print(f"      k={i+1:2d}  eigenvalue {fl(zlo):.10f}   |eigenvalue - gamma_k| <= {fl(d.mid()+d.rad()):.2e}")
    print("   remaining eigenvalues:", [round(fl(e[0].sqrt()),3) for e in encl[len(zeros):] if e])
    if os.environ.get("MARGIN"):
        Cm = [M_(x) for x in Cb]
        def polyroots(Cv):
            Pq = full*Cv[0]
            for j in range(N):
                qd,_ = divmod(full, arb_poly([-a_[j],1])); Pq = Pq + X*qd*(s2*Cv[j+1])
            return acb_poly(Pq).roots(tol=1e-60, maxprec=60000)
        def Gm(x):
            tot = Cm[0]
            for j in range(N): tot = tot + s2*Cm[j+1]*x/(x-a_[j])
            return tot
        def vvec(x): return [arb(1)] + [s2*x/(x-a_[j]) for j in range(N)]
        # structure: sign changes of C_j, roots per pole gap
        sc = sum(1 for j in range(1,N) if (Cm[j] > 0) != (Cm[j+1] > 0))
        af = [fl(x) for x in a_]; rf = [fl(e[0]) for e in encl]
        gaps = {}
        for j in range(N-1):
            cnt = sum(1 for r in rf if af[j] < r < af[j+1]); gaps[cnt] = gaps.get(cnt,0)+1
        print(f"   STRUCT: sign changes in C_1..C_N: {sc}; roots in (0,a_1): {sum(1 for r in rf if r<af[0])}; pole gaps by root count: {gaps}; roots above a_N: {sum(1 for r in rf if r>af[-1])}")
        gphi = (arb(5).sqrt()-1)/2; cands=[]
        for i in range(N-1):
            if any(rf[i] < p < rf[i+1] for p in af): continue
            lo, hi = encl[i][1], encl[i+1][0]
            x1 = hi-gphi*(hi-lo); x2 = lo+gphi*(hi-lo); g1, g2 = abs(Gm(x1)), abs(Gm(x2))
            for it in range(90):
                if g1 > g2: hi = x2; x2 = x1; g2 = g1; x1 = M_(hi-gphi*(hi-lo)); g1 = abs(Gm(x1))
                else: lo = x1; x1 = x2; g1 = g2; x2 = M_(lo+gphi*(hi-lo)); g2 = abs(Gm(x2))
            xs = M_((lo+hi)/2); v = vvec(xs); vn2 = sum(t*t for t in v); g = Gm(xs)
            cands.append((fl(abs(g)/vn2.sqrt()), fl(xs.sqrt()), xs, g, v, vn2, i))
        Ginf = Cm[0] + s2*sum(Cm[1:]); m_inf = fl(abs(Ginf)/arb(1+2*N).sqrt()); m_0 = fl(abs(Cm[0]))
        cands.sort(key=lambda t: t[0])
        rho, zs, xs, g, v, vn2, i = cands[0]
        print(f"   MARGIN: pole-free root pairs: {len(cands)}; critical perturbation rho = {rho:.2e} at z* = {zs:.3f} (between roots {i+1},{i+2} of {N});  next: {[(f'{c[0]:.1e}', round(c[1],1)) for c in cands[1:4]]}")
        print(f"           margins of sign flips: |G(inf)|/sqrt(1+2N) = {m_inf:.2e}, |C_0| = {m_0:.2e}, min|C_j| = {min(fl(abs(x)) for x in Cm):.2e}, |C_N| = {fl(abs(Cm[N])):.2e}")
        rr_ = [ (Cm[n]*(-1)**n) / xi_real(om[n]) for n in range(N+1)]
        sg = [1 if x > 0 else -1 for x in rr_]
        lg = [math.log10(abs(fl(x))) for x in rr_]
        d2 = [lg[n+1]-2*lg[n]+lg[n-1] for n in range(1,N)]
        print(f"   XI-TEST: r_n = (-1)^n C_n / xi(1/2+i om_n): signs constant up to n = {next((n for n in range(N+1) if sg[n]!=sg[0]), N+1)-1} of {N}; log10|r_n| at n=0,N/4,N/2,3N/4,N: {[round(lg[i],2) for i in (0,N//4,N//2,3*N//4,N)]}; max |2nd difference| of log10|r_n| for n<=0.8N: {max(abs(x) for x in d2[:int(0.8*N)]):.3f}")
        for tfac in [float(t) for t in os.environ.get("TF","0.9,1.1").split(",")]:
            Cp = [M_(Cm[k] - arb(tfac)*g*v[k]/vn2) for k in range(N+1)]
            rr = polyroots(Cp); nreal = sum(1 for r in rr if r.imag.contains(0)); 
            cx = [r for r in rr if not r.imag.contains(0)]
            print(f"           check: perturbation {tfac:.1f}*rho -> real roots {nreal}/{N}" + (f", complex pair at z = {complex(cx[0].sqrt()):.4f}" if cx else ""))
    if os.environ.get("EXTRA"):
        from flint import arb_mat
        Cm = [M_(x) for x in Cb]
        qds = [divmod(full, arb_poly([-a_[j],1]))[0] for j in range(N)]
        def roots_c(cv):
            Pq = full*cv[0]
            for j in range(N): Pq = Pq + X*qds[j]*cv[j+1]
            rr = acb_poly(Pq).roots(tol=1e-60, maxprec=60000)
            re_ = sorted((r.real.mid() for r in rr if r.imag.contains(0)), key=lambda q_: float(q_))
            return re_, sum(1 for r in rr if not r.imag.contains(0))//2, sum(1 for q_ in re_ if q_ < 0)
        gam = [M_((z[0]+z[1])/2) for z in zeros]
        def errs_of(re_):
            out=[]
            for kq in (0, min(9,len(gam)-1), len(gam)//2):
                g2 = gam[kq]*gam[kq]; best = min(re_, key=lambda q_: abs(float(q_)-float(g2)))
                out.append(fl(abs(best.sqrt()-gam[kq]) if best>0 else arb(99)))
            return out
        def _AB():
            # ---- B: leading coefficient vs h(1)
            h1 = sum(a); Ssum = sum(h(arb(n)/lam2) for n in range(1,lam2))
            A_raw = Cq[0] + s2*sum(Cq[1:]); pG = (lam*L).sqrt()*h1; p0 = (L/lam).sqrt()*Ssum
            print(f"   B: A_N(raw) = {fl(A_raw):.4e};  sqrt(lam L) h(1) = {fl(pG):.4e};  sqrt(L/lam) sum_(n<lam2) h(n/lam2) = {fl(p0):.4e};  mean = {fl((pG+p0)/2):.4e};  ||Cq|| = {fl(nrm):.3e}")
            print(f"      asymmetry of k: k(0+) = {fl(Ssum/lam.sqrt()):.4e}, k(L-) = {fl(lam.sqrt()*h1):.4e}, typical |k| = {fl(nrm/L.sqrt()):.3e}")
            # ---- A: family w_s = (1-s) delta + s k
            for sv in ("0","1e-40","1e-20","1e-10","1e-5","1e-2","0.5","1"):
                sa = arb(sv); cv = [((1-sa)+sa*Cm[0])*Cm[0]] + [((1-sa)*s2+sa*Cm[j])*Cm[j] for j in range(1,N+1)]
                re_, ncp, nneg = roots_c(cv); e = errs_of(re_)
                print(f"   A: s={sv:>6}: real roots {len(re_)}/{N}, complex pairs {ncp}, negative {nneg}; |z-gamma| at k=1,10,mid: {e[0]:.1e} {e[1]:.1e} {e[2]:.1e}")
            # counterexample: perturbation in the null space of the conditions G(gamma_k^2)=0
            nzc = len(gam); c0v = [Cm[0]] + [s2*Cm[j] for j in range(1,N+1)]
            A_ = arb_mat(nzc, N+1, [ (arb(1) if j==0 else (gam[k]*gam[k])/(gam[k]*gam[k]-a_[j-1])) for k in range(nzc) for j in range(N+1)])
            prof = [arb(0.5)*(arb.pi()*n/N).cos() for n in range(N+1)]
            d0 = arb_mat(N+1,1,[c0v[n]*prof[n] for n in range(N+1)])
            S_ = arb_mat(N+1,N+1,[ (c0v[i]*c0v[i] if i==j else 0) for i in range(N+1) for j in range(N+1)])
            At = A_.transpose(); lamv = (A_*S_*At).solve(A_*d0); dd = d0 - S_*At*lamv
            q = [fl(dd[n,0]/c0v[n]) for n in range(N+1)]
            rms = lambda v: math.sqrt(sum(x*x for x in v)/len(v))
            cv = [c0v[n]+M_(dd[n,0]) for n in range(N+1)]
            re_, ncp, nneg = roots_c(cv); e = errs_of(re_)
            print(f"   A': null-space perturbation of w (free dim {N+1-nzc} of {N+1}): relative change of w_n: rms {rms(q):.3f} (target profile rms {rms([fl(p) for p in prof]):.3f}), at n=0,N/4,N/2,3N/4,N: {[round(q[i],3) for i in (0,N//4,N//2,3*N//4,N)]}")
            print(f"       -> real roots {len(re_)}/{N}, complex pairs {ncp}, negative {nneg}; |z-gamma| at k=1,10,mid: {e[0]:.1e} {e[1]:.1e} {e[2]:.1e}")
        if not os.environ.get('ONLYC'): _AB()
        # ---- C: Hermite-Loewner metric
        def HL(Cv):
            idx = list(range(-N, N+1)); n_ = len(idx)
            w_ = [ (om[i] if i>=0 else -om[-i]) for i in idx]; r_ = [ (Cv[0] if i==0 else Cv[abs(i)]/s2) for i in idx]
            psi=[]; s1=[]; s2_=[]; T=[]
            for p in range(n_):
                a1=arb(0); a2=arb(0); b1=arb(0); terms=[]
                for q_ in range(n_):
                    if q_==p: continue
                    dv = 1/(w_[p]-w_[q_]); a1 += dv; a2 += dv*dv; rr = r_[q_]/r_[p]*dv; b1 += rr; terms.append((rr,dv))
                s1.append(a1); s2_.append(a2); psi.append(a1+b1); T.append(sum(rr*(a1-dv) for rr,dv in terms))
            Mx = [[None]*n_ for _ in range(n_)]
            for p in range(n_):
                for q_ in range(n_):
                    Mx[p][q_] = (psi[p]-psi[q_])/(w_[q_]-w_[p]) if p!=q_ else (1 if idx[p]==0 else 0) + psi[p]**2 - s1[p]**2 + s2_[p] - 2*T[p]
            return Mx, w_, r_
        def ldl(Mx):
            n_ = len(Mx); A = [row[:] for row in Mx]; piv=[]
            for i in range(n_):
                p = A[i][i]; piv.append(p)
                if not (p > 0 or p < 0): return piv, False
                Ai = A[i]
                for j in range(i+1, n_):
                    f = Ai[j]/p; Aj = A[j]
                    for l in range(j, n_): Aj[l] = Aj[l] - f*Ai[l]
            return piv, True
        t1 = time.time(); Mx, w_, r_ = HL([M_(x) for x in Cb] if os.environ.get("SIGONLY") else Cb); n_ = len(Mx)
        dg = [M_(Mx[i][i]).sqrt() for i in range(n_)]
        Mu = [[Mx[i][j]/(dg[i]*dg[j]) for j in range(n_)] for i in range(n_)]       # congruent to M (exact diagonal scaling)
        # approximate LDL^T on exact midpoints
        A = [[M_(x) for x in row] for row in Mu]; Lt = [[arb(0)]*n_ for _ in range(n_)]; Dt = []
        for i in range(n_):
            p = A[i][i]; Dt.append(p); Lt[i][i] = arb(1); Ai = A[i]
            for j in range(i+1, n_):
                f = M_(Ai[j]/p); Lt[j][i] = f; Aj = A[j]
                for l in range(j, n_): Aj[l] = M_(Aj[l] - f*Ai[l])
        if os.environ.get("SIGONLY"):
            print(f"   SIGNATURE of the Hermite-Loewner matrix {n_}x{n_} (approximate LDL^T on midpoints): negative pivots {sum(1 for d_ in Dt if d_ < 0)}, positive {sum(1 for d_ in Dt if d_ > 0)}; smallest |pivot| {min(fl(abs(d_)) for d_ in Dt):.2e}  ({time.time()-t1:.0f}s)")
            return Cq
        # rigorous residual R = Mu - Lt Dt Lt^T (balls), then Y = Lt^{-1} R Lt^{-T}
        LD = [[Lt[i][k]*Dt[k] for k in range(i+1)] for i in range(n_)]
        R = [[Mu[i][j] - sum(LD[i][k]*Lt[j][k] for k in range(min(i,j)+1)) for j in range(n_)] for i in range(n_)]
        def fsolve(Bm):   # solve Lt Z = Bm column-wise (Lt unit lower, exact)
            Z = [row[:] for row in Bm]
            for i in range(n_):
                Li = Lt[i]; Zi = Z[i]
                for k in range(i):
                    f = Li[k]
                    if f != 0:
                        Zk = Z[k]
                        for c_ in range(n_): Zi[c_] = Zi[c_] - f*Zk[c_]
            return Z
        rad_ = lambda Mq: max(float(x.rad()) for row in Mq for x in row)
        Z1 = fsolve(R); Z1t = [[Z1[j][i] for j in range(n_)] for i in range(n_)]; Y = fsolve(Z1t)
        yF = sum((abs(y.mid())+y.rad())**2 for row in Y for y in row).sqrt(); dmin = min(Dt, key=lambda d_: float(d_)) 
        okD = all(d_ > 0 for d_ in Dt); okY = bool(yF < dmin)
        print(f"   C: Hermite-Loewner matrix {n_}x{n_}, coefficient BALLS: approx. pivots all positive {okD}, min pivot {fl(dmin):.2e}, rigorous ||L^-1 R L^-T||_F <= {fl(yF.mid()+yF.rad()):.1e}  =>  M positive definite (certified): {okD and okY}  ({time.time()-t1:.0f}s)")
        def ldl(Mx_):
            n2 = len(Mx_); A2 = [row[:] for row in Mx_]; piv=[]
            for i in range(n2):
                p = A2[i][i]; piv.append(p)
                if not (p > 0 or p < 0): return piv, False
                Ai = A2[i]
                for j in range(i+1, n2):
                    f = M_(Ai[j]/p); Aj = A2[j]
                    for l in range(j, n2): Aj[l] = M_(Aj[l] - f*Ai[l])
            return piv, True
        Mm = [[M_(x) for x in row] for row in Mx]
        zs = [e_[0].sqrt().mid() for e_ in encl]; zs = zs + [-z for z in zs]
        Mr = [[ (1 if (i==N and j==N) else 0) + sum(1/((w_[i]-z)*(w_[j]-z)) for z in zs) for j in range(n_)] for i in range(0,n_,max(1,n_//7))]
        dmax = max(fl(abs(Mr[ii][j]-Mm[i][j])/(abs(Mm[i][j])+abs(Mr[ii][j]))) for ii,i in enumerate(range(0,n_,max(1,n_//7))) for j in range(n_))
        Ar = sum(r_); kk = [M_(x/Ar) for x in r_]
        Hm = [[ (w_[i] if i==j else 0) - w_[i]*kk[i] for j in range(n_)] for i in range(n_)]
        rows = list(range(0,n_,max(1,n_//5))); dint = 0.0
        for i in rows:
            dd_ = []; ll_ = []
            for j in range(n_):
                lhs = sum(Mm[i][l]*Hm[l][j] for l in range(n_)); rhs = sum(Hm[l][i]*Mm[l][j] for l in range(n_))
                dd_.append(abs(lhs-rhs)); ll_.append(abs(lhs))
            dint = max(dint, fl(max(dd_, key=lambda q_: float(q_))/max(ll_, key=lambda q_: float(q_))))
        print(f"      formula vs sum over roots: max rel. diff {dmax:.1e}; intertwining M H = H^T M: max rel. defect {dint:.1e}")
        Cp = [Cm[0]] + [M_(Cm[j]*(1+arb(10)**-3*arb(j).cos())) for j in range(1,N+1)]
        re_, ncp, nneg = roots_c([Cp[0]] + [s2*x for x in Cp[1:]])
        pp, okp = ldl([[M_(x) for x in row] for row in HL(Cp)[0]])
        print(f"      perturbed vector (1e-3 relative): complex pairs in x: {ncp}, negative x roots: {nneg} -> predicted negative pivots {2*ncp+nneg}; LDL^T negative pivots: {sum(1 for p in pp if p < 0)} (completed {okp})")
    return Cq
if __name__ == "__main__":
    for l2 in [int(x) for x in sys.argv[1:]]: theorem(l2, prec=int(os.environ.get('PREC','3200')))
