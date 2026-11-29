# cov_core.py -- CLOSED-FORM rigorous bound for Theorem D-II on a (c-box, sigma-box), cost independent of c
#  (formal_cover.md).  Ingredients:
#   Lemma R*  (linear majorant recursion): if W_k = d_k + m_k W_{k+1} (W_J = bound for |u_J|) and S = sum_{k<J} W_k < 1/2,
#             then |u_k| <= W_k/(1 - S) and  sum_k -ln(1 - |u_k|) <= S/(1 - 2S).
#   Lemma P   (closed-form profile, middle): Pi(k,j) = prod_{k<=i<j} m_i <= e^K exp(F(j) - F(k)),
#             F(t) = h ln R(t) - gam nu_lo t^2,  R(t) = sqrt((2t + 3/2)^2 + sb^2),  h = (2n+1)/2,
#             K = X0/(2 sa) + B(pi/(4 sa) + 1/(4 sa^2)) + h ln(sb/sa) + sum d + (kappa nu)^+ N.
#             F is unimodal; with T >= argmax F:  sum_{k<=j} Pi(k,j) <= e^K [e^{F(j)} Z_* + (j - T)^+],  Z_* = sum_{k<=T} e^{-F(k)}.
#   Lemma O   (closed-form outer segment):  ln m_i <= l(s_{i+1}) (explicit, constants from cov_outer_consts), Pi^out <= e^{T+},
#             T+ = sum_i l_i^+;  beyond Re w > 1 + nu: tail lemma of r12_chain.outer_chain (fixed point U*).
#   Real ray: forward recursion from the exact u_0 (Lemma R-f) up to s_f ~ 0.8 sqrt(X0 c), Lemma R* backwards on [K_f, N].
#  All sums of explicit monotone/unimodal functions over integer ranges are bounded by block sums
#  (block length x sup over the block, sup by ball arithmetic).
import sys, math, re
sys.path.insert(0, '.')
from flint import arb, acb, ctx
import r12_chain as R
from r12_chain import C, Phi, dX_bound, Xball, dX_lnY3, theta_mid
from r12_common import MidMu
ctx.prec = 128
PI = arb.pi()

def load_outc(beta):
    d = {}
    for line in open(f'./cov_outer_consts_{beta:g}.log'):
        m = re.match(r"OUTC n=(\d) beta=[\d.]+: K1 <= ([\d.e+-]+), K2 <= ([\d.e+-]+), K3 <= ([\d.e+-]+), kap0 >= ([\d.e+-]+), kap1 <= ([\d.e+-]+), min Re q\^-3 >= ([\d.e+-]+)", line)
        if m:
            n = int(m.group(1)); v = [float(m.group(i)) for i in range(2, 8)]
            assert v[5] > 0, 'Re q^-3 > 0 needed'
            d[n] = dict(K1=arb(v[0]), K2=arb(v[1]), K3=arb(v[2]), kap0=arb(v[3]), kap1=arb(v[4]), beta=beta)
    return d

def mcfix(mc, rho):
    # Lemma P0: the Taylor coefficients a00, a10, a20, a01 of r(p,eta) vanish exactly, so the DFT tail/aliasing 2T <= K0
    # is absorbed into the three class monomials: A' = A + K0/rho^3, B' = B + 36 K0, Cc' = Cc + 6 K0/rho, K0' = 0.
    d = dict(mc); K0 = arb(mc['K0'])
    d['A'] = arb((arb(mc['A']) + K0/arb(rho)**3).upper()); d['B'] = arb((arb(mc['B']) + 36*K0).upper())
    d['Cc'] = arb((arb(mc['Cc']) + 6*K0/arb(rho)).upper()); d['K0'] = 0.0
    return d

class Phi2(Phi):
    # Lemma J0: F_n(0,0) = d_p F_n(0,0) = d_eta F_n(0,0) = 0  =>  |F_n| <= sum_{(a,b) not in {00,10,01}} f_ab x^a y^b + 2T max(x,y)^2
    def __init__(self, n):
        super().__init__(n)
        from flint import arb_poly
        P0 = [self.polys[0][k] for k in range(self.polys[0].length())]
        P0[0] = arb(0)
        if len(P0) > 1: P0[1] = arb(0)
        self.polys[0] = arb_poly(P0)
        P1 = [self.polys[1][k] for k in range(self.polys[1].length())]
        P1[0] = arb(0); self.polys[1] = arb_poly(P1)
    def __call__(self, x, y):
        s = arb(0); yb = arb(1)
        for P in self.polys:
            s += P(x)*yb; yb *= y
        m = x if x > y else y
        if not (x > y or y >= x): m = x + y
        return s + 2*self.T*m*m

def up(x): return arb(x.upper())
def lo(x): return arb(x.lower())
def jb(j1, j2):            # ball containing the integers j1..j2 (exact centre)
    return arb(j1 + j2)/2 + arb(0, (j2 - j1)/2*1.0000001 + 1e-300)

def blocks(a, b, cm, extra=()):
    """partition of integers a..b-1 into blocks [j1, j2]; short blocks near a and near the points in extra"""
    out = []; j = a; sq = math.sqrt(cm); ex = sorted(e for e in extra if a < e < b)
    while j < b:
        L = max(1, int(min(0.01*j, 0.03*sq)))
        j2 = min(b - 1, j + L - 1)
        for e in ex:
            if j < e <= j2: j2 = e - 1; break
        out.append((j, j2)); j = j2 + 1
    return out

# ---------------------------------------------------------------- outer part (Lemma O + tail)
class Outer:
    def __init__(self, n, oc):
        self.n = n; self.oc = oc; self.K2K3 = R.K2K3[n]
    def ell(self, xl, xu, sa, sb, cl, cu, Xu, Mout):
        """upper bound of ln m^out at all points x in [xl, xu] (Re s), Im s in [sa, sb]; xl >= 0"""
        oc = self.oc; nu_h = 1/cl
        sl = (xl*xl + sa*sa).sqrt()
        th = 16*Mout/sl**4; d = th/(1 - th)
        vt = Xu*cu/(xl*xl + sa*sa)                        # vartheta = X c/|s|^2 (upper)
        if vt <= 1: main = -oc['kap0']*xl/cu*(1 - vt)
        else:      main = oc['kap1']*xu/cl*(vt - 1)
        b = oc['beta']
        rem = (nu_h*oc['kap1']/2 + 1/(2*sl*sl*(1 - 1/sl)) + nu_h*nu_h/3*arb(1.3)/(1 - arb(b)**2)**1.5
               + (8*oc['K1']/3 + 16*oc['K3'])/(sl - 2)**3 + 8*oc['K2']/(sl - 2)**2)
        return up(main + rem + d), vt
    def chain(self, k_s, re_lo, sa, sb, cl, cu, Xu, Mout):
        """outer chain from index k_s (points s_{i+1}, i >= k_s, Re s_{k_s} >= re_lo):
           returns (U_{k_s} bound, L_out = sum_{k >= k_s} -ln(1-U_k)) or None"""
        nu_h = 1/cl; oc = self.oc
        assert float(sb.upper())/(2*float(cl.lower())) <= oc['beta'] + 1e-12, 'Im w beyond beta'
        z1 = re_lo + 2                                     # Re s_{k_s+1} >= z1 >= 1.5
        assert z1 >= 1.5
        r1 = (z1*z1 + sa*sa).sqrt()
        if r1 < 40: return None
        if Xu*cu/(r1*r1) > 1.5: return None          # no contraction near the start: skip (would need ~sqrt(c) steps)
        th1 = 16*Mout/r1**4; Dp = 16*Mout/(1 - th1)
        # J: first index with Re w > 1 + nu at s_{J+1};  tail lemma (r12_chain.outer_chain) from there
        J = k_s
        xJ = None
        vJ = ((2*cu*(1 + 2*nu_h) - re_lo + 8)/2).upper().ceil()
        J = k_s + max(0, int(vJ.unique_fmpz())) + 1
        xJ = re_lo + 2*(J - k_s) + 2
        t = xJ/(2*cu); xi = sb/(2*cl)
        assert t > 1 + nu_h and xi <= 0.5
        sl = (xJ*xJ + sa*sa).sqrt()
        th = 16*Mout/sl**4; d = th/(1 - th)
        K2, K3 = self.K2K3
        zb = 1/(t + (1 + t*t - xi*xi).sqrt())
        tm = t - nu_h; a1 = (1 + Xu)/(4*(tm*tm + 0.75).sqrt()) + 1/(4*tm) + (tm*tm + 0.25).sqrt()/(2*(tm*tm + 0.75))
        lnmb = 1/(sl - 1) + 2*zb.log() + 2*nu_h*a1 + nu_h**2/3 + 2*nu_h*K2/(t - nu_h) + 2*nu_h**2*K3/(t - nu_h)**4
        mbar = lnmb.exp()*(1 + d)
        if not mbar < 0.5: return None
        disc = (1 - mbar)**2 - 4*mbar*d
        Ust = up(2*d/((1 - mbar) + disc.sqrt()))          # smaller root, cancellation-free form
        Dt = 16*Mout/(1 - th)*(1/sl**4 + 1/(6*sl**3))
        Ltail = up(Dt/(1 - mbar - mbar*Ust)/(1 - Ust))
        # T+ = sum_{k_s <= i < J} l(s_{i+1})^+  (per step until the monotone bound is negative, see formal_cover.md Lemma O)
        Tp = arb(0); i = k_s
        while i < J:
            x = re_lo + 2*(i - k_s) + 2
            l, vt = self.ell(lo(x), up(x + 2), sa, sb, cl, cu, Xu, Mout)
            if l < 0 and vt <= 1: break
            if l > 0: Tp += l
            i += 1
            if i - k_s > 200000: return None
        eT = Tp.exp()
        # sums over j >= k_s with z_m = Re s_{j+1} >= z1 + 2(m-1), m = j - k_s + 1:
        #   sum_m d_j <= Dp [ 1/r1^4 + (1/2) I ],  sum_m m d_j <= Dp [ (1/2)(1/(2 r1^2) + 0.5 I) + (1 + 0.5/r1)/(2 r1^3) ]
        #   I = int_{z1}^inf dz/(z^2+sa^2)^2 <= min(pi/(4 sa^3), 1/(3 z1^3))
        I = 1/(3*z1**3)
        if sa > 0:
            I2 = PI/(4*sa**3)
            if I2 < I: I = I2
        sd = Dp*(1/r1**4 + I/2)
        smd = Dp*((1/(2*r1*r1) + I/2)/2 + (1 + 0.5/r1)/(2*r1**3))
        S = eT*(smd + (J - k_s)*Ust)
        if not S < 0.5: return None
        W0 = eT*(sd + Ust)
        U0 = up(W0/(1 - S))
        L = up(S/(1 - 2*S) + Ltail)
        return U0, L, float(Tp.upper())

# ---------------------------------------------------------------- middle part (Lemma P + R*)
class Mid:
    def __init__(self, n, Mout, beta):
        self.n = n; self.Mout = Mout; self.h = arb(2*n + 1)/2; self.X0 = 2*n + 1
        self.phi = Phi2(n); self.out = Outer(n, load_outc(beta)[n]); self.MM = MidMu(n)

    def junction(self, N, re0, sig, cl, cb, Xb, dXa, Uo):
        phi = self.phi
        sN = acb(re0 + 2*N, sig); sN1 = acb(re0 + 2*N + 2, sig)
        rN = abs(sN); rN1 = abs(sN1)
        rmax = max(rN.upper(), rN1.upper()); rmin = min(rN.lower(), rN1.lower())
        dD = 2*phi.at(rmin, rmax, cl) + dXa*(dX_lnY3(sN, cb, Xb) + dX_lnY3(sN1, cb, Xb))
        UN = up((1 + Uo)*dD.exp() - 1)
        argmax = math.pi/2 + math.asin(min(1.0, 0.5/float(rN.lower())))
        spread = phi.at(rN.lower(), rN.upper(), cl)*arb(rN.upper())*argmax + phi.integral(40.0, float(rN.upper()), cl) \
                 + dXa*(dX_lnY3(sN, cb, Xb) + dX_lnY3(acb(40), cb, Xb))
        return UN, up(spread)

    def ray(self, ca, cbv, sa_, sb_, rhos=(0.5, 0.6), want_out=True):
        """complex rays s_0 = a + i sigma, a in [-1/2, 3/2], sigma in [sa_, sb_]; c in [ca, cbv].  returns dict or None"""
        n = self.n; h = self.h; X0 = self.X0; Mout = self.Mout
        cl = arb(ca); cu = arb(cbv); cb = arb((ca + cbv)/2, (cbv - ca)/2*1.000001)
        nu_h = 1/cl; nu_l = 1/cu
        sa = arb(sa_); sb = arb(sb_); sig = arb((sa_ + sb_)/2, (sb_ - sa_)/2*1.000001)
        re0 = arb(0.5, 1.0)
        Xb = Xball(n, cb); Xu = up(abs(Xb))
        dX, dXok = dX_bound(n, ca); dXa = arb(dX)
        best = None
        # (b) outer form from s_0 (|s_0| >= 40)
        if want_out and sa_ >= 40:
            o = self.out.chain(0, arb(-0.5), sa, sb, cl, cu, Xu, Mout)
            if o is not None: best = dict(E=float(o[1].upper()), typ='out', N=0)
        # (a) middle chain + junction + outer
        Rf = lambda t: ((2*t + 1.5)**2 + sb*sb).sqrt()
        Rlo = lambda t: ((2*t + 1.5)**2 + sa*sa).sqrt()
        cm = (ca + cbv)/2
        RJ = 2*math.sqrt(2*cm*math.log(cm))
        targets = sorted(set([40.0, 50.0, 60.0, 80.0] + [f*math.sqrt(X0*cm) for f in (1.5, 2, 3)] + [f*RJ for f in (0.6, 0.8, 1.0, 1.2)]))
        cands = []
        for T_ in targets:
            if T_ < 40: continue
            # smallest N >= 1 with |s_N| >= T_ for all rays:  (2N - 0.5)^2 + sa^2 >= T_^2
            v = T_*T_ - sa_*sa_
            N = 1 if v <= 0 else max(1, int(math.ceil((math.sqrt(v) + 0.5)/2)))
            if N not in cands: cands.append(N)
        cands.sort()
        # admissible: |p| <= rho on s_1..s_{N+1}, phi torus (|s_{N+1}| <= 0.6 c)
        ok = []
        for N in cands:
            pmax = up(Rf(N + 1)/cl)
            rho = next((r for r in rhos if pmax <= r), None)
            if rho is None or not pmax <= 0.6: continue
            ok.append((N, rho))
        if not ok: return best
        Nmax = max(N for N, _ in ok)
        for rho in sorted(set(r for _, r in ok)):
            mc = mcfix(C[n]['mid'][rho], rho)
            Ns = [N for N, r in ok if r == rho]
            Nm = max(Ns)
            phat = up(Rf(Nm)/cl)
            gam = lo(1 - mc['A']*phat**2)
            knu = nu_h*(mc['A']*phat**2*sb + mc['Cc'] + cu*arb(mc['K0'])) - gam*nu_l/2
            knu = up(knu) if knu > 0 else arb(0)
            F = lambda t: h*Rf(t).log() - gam*nu_l*t*t
            # T >= argmax F:  F'(T) = 2h(2T+1.5)/R^2 - 2 gam nu T <= 0
            Tm = 0
            hi_ = Nm
            # find smallest integer T with F'(T) < 0 (bisection on the monotone sign change)
            def Fp_neg(T): return (2*h*(2*T + 1.5)/Rf(T)**2 - 2*gam*nu_l*T) < 0
            if Fp_neg(0): T = 0
            elif not Fp_neg(Nm): T = Nm
            else:
                a_, b_ = 0, Nm
                while b_ - a_ > 1:
                    m_ = (a_ + b_)//2
                    if Fp_neg(m_): b_ = m_
                    else: a_ = m_
                T = b_
            # block sums up to Nm (prefix values at each candidate N)
            ex = set(Ns) | {T + 1}
            Z = arb(0); A1a = {}; A1b = {}; Ds = {}
            sA = arb(0); sB = arb(0); sD = arb(0); bad = False
            okN = {}
            for (j1, j2) in blocks(0, Nm, cm, ex):
                jj = jb(j1, j2); L = j2 - j1 + 1
                Fj = F(jj)
                if j2 <= T:
                    Z += L*up((-F(jb(j1, j2))).exp())
                pa = up(Rf(jj + 1)/cl); ea = up(1/Rlo(jj))
                th = theta_mid(mc, pa, ea, dXa)
                if not th < 1: bad = True; break
                d = up(th/(1 - th))
                sA += L*up(d*Fj.exp()); sD += L*d
                if j2 > T: sB += L*up(d*(jj + 0.5 - T))      # (j - T)^+ over the block, j - T <= j2 - T
                if j2 + 1 in Ns:
                    A1a[j2 + 1] = sA; A1b[j2 + 1] = sB; Ds[j2 + 1] = sD
            if bad: continue
            Kc = X0/(2*sa) + mc['B']*(PI/(4*sa) + 1/(4*sa*sa)) + h*(sb/sa).log()
            for N in Ns:
                if N not in A1a: continue
                o = self.out.chain(N, arb(2*N) - arb(0.5), sa, sb, cl, cu, Xu, Mout)
                if o is None: continue
                Uo, Lo, Tp = o
                UN, spread = self.junction(N, re0, sig, cl, cb, Xb, dXa, Uo)
                K = Kc + Ds[N] + knu*N
                eK = K.exp()
                FN = F(arb(N)).exp()
                S = eK*(Z*A1a[N] + A1b[N] + UN*(FN*Z + max(0, N - T)))
                if not S < 0.5: continue
                Lm = up(S/(1 - 2*S))
                E = float((Lm + Lo + spread).upper())
                rec = dict(E=E, typ='mid', N=N, rho=rho, Lmid=float(Lm.upper()), Lout=float(Lo.upper()), spread=float(spread.upper()),
                           UN=float(UN.upper()), S=float(S.upper()), T=T, Tp=Tp, eK=float(eK.upper()))
                if best is None or E < best['E']: best = rec
        return best

    def real_ray(self, ca, cbv, rho=0.5):
        """real ray s_k = 1 + 2k: forward from the exact u_0 up to K_f, Lemma R* backwards on [K_f, N], junction, outer"""
        n = self.n; h = self.h; X0 = self.X0; Mout = self.Mout; MM = self.MM
        cl = arb(ca); cu = arb(cbv); cb = arb((ca + cbv)/2, (cbv - ca)/2*1.000001)
        nu_h = 1/cl; nu_l = 1/cu; cm = (ca + cbv)/2
        Xb = Xball(n, cb); Xu = up(abs(Xb))
        dX, dXok = dX_bound(n, ca); dXa = arb(dX)
        mc = mcfix(C[n]['mid'][rho], rho)
        # forward: exact u_0, exact steps at s = 3, 5 (k = 0, 1), then additive bound while mu_lo (1-d)(1-ubar) >= 1
        rho0 = MM.rho(acb(1/cb), acb(1))[0]
        U = up(abs(Xb/rho0 - 1)); Lf = up(-(1 - U).log())
        for k, sv in ((0, 3), (1, 5)):
            pb = acb(arb(sv)/cb); eb = acb(arb(1)/sv)
            pa = up(arb(sv)/cl)
            rc = C[n]['real'][sv]; th = rc['M']*pa**8 + rc['G']*dXa*eb.real
            d = up(th/(1 - th))
            mlo = lo(MM.lnmu(pb, eb).real.exp()*(1 - d))
            U = up((d + U)/(mlo*(1 - U)))
            Lf = Lf + up(-(1 - U).log())         # this is the bound for u_{k+1}, k+1 = 1, 2
        # K_f: s_{K_f} ~ 0.8 sqrt(X0 c); check the additive condition at the last point (monotone decreasing product)
        sf = 0.8*math.sqrt(X0*ca)
        Kf = max(3, int((sf - 1)/2))
        # d_k for k = 2..Kf-1 at s_{k+1} = 3 + 2k
        def dmid(sv_ball):
            pa = up(sv_ball/cl); ea = up(1/sv_ball)
            th = theta_mid(mc, pa, ea, dXa); return up(th/(1 - th))
        Dsum = arb(0)
        for (j1, j2) in blocks(2, Kf, cm):
            Dsum += (j2 - j1 + 1)*dmid(3 + 2*jb(j1, j2))
        ubar = up(U + Dsum)
        s_last = arb(3 + 2*(Kf - 1)); dl = dmid(s_last)
        lnmu_lo = -s_last/cl + X0/s_last - (mc['A']*(s_last/cl)**3 + mc['B']/s_last**2 + mc['Cc']*nu_h + mc['K0'])
        assert lo(lnmu_lo.exp()*(1 - dl)*(1 - ubar)) >= 1, 'forward condition fails'
        # L_fwd: u_0 (done), u_1, u_2 (done), u_k <= ubar for 3 <= k < Kf
        Lf = up(Lf + (Kf - 3)*(-(1 - ubar).log()))
        # backward on [Kf, N]
        RJ = 2*math.sqrt(2*cm*math.log(cm)); best = None
        for f in (0.6, 0.8, 1.0, 1.2):
            T_ = max(40.0, f*RJ, 1.5*math.sqrt(X0*cm))
            N = int(math.ceil((T_ - 1)/2))
            if N <= Kf + 1: continue
            if not up(arb(1 + 2*N + 2)/cl) <= rho: continue
            sN = 1 + 2*N
            phat = up(arb(sN)/cl); gam = lo(1 - mc['A']*phat**2)
            lin = nu_h*(mc['Cc'] + cu*arb(mc['K0'])) - 2*gam*nu_l
            lin = up(lin) if lin > 0 else arb(0)
            F = lambda t: h*(1 + 2*t).log() - gam*nu_l*t*t
            def Fp_neg(T): return (2*h/(1 + 2*T) - 2*gam*nu_l*T) < 0
            if Fp_neg(Kf): T = Kf
            elif not Fp_neg(N): T = N
            else:
                a_, b_ = Kf, N
                while b_ - a_ > 1:
                    m_ = (a_ + b_)//2
                    if Fp_neg(m_): b_ = m_
                    else: a_ = m_
                T = b_
            Z = arb(0); sA = arb(0); sB = arb(0); sD = arb(0)
            for (j1, j2) in blocks(Kf, N, cm, {T + 1}):
                jj = jb(j1, j2); L = j2 - j1 + 1
                if j2 <= T: Z += L*up((-F(jj)).exp())
                d = dmid(3 + 2*jj)              # d_j at s_{j+1} = 3 + 2j
                sA += L*up(d*F(jj).exp()); sD += L*d
                if j2 > T: sB += L*up(d*(jj + 0.5 - T))
            o = self.out.chain(N, arb(1 + 2*N), arb(0), arb(0), cl, cu, Xu, Mout)
            if o is None: continue
            Uo, Lo, Tp = o
            UN, spread = self.junction(N, arb(1), arb(0), cl, cb, Xb, dXa, Uo)
            K = mc['B']/(2*arb(1 + 2*Kf)) + sD + lin*N
            S = K.exp()*(Z*sA + sB + UN*(F(arb(N)).exp()*Z + max(0, N - T)))
            if not S < 0.5: continue
            Lb = up(S/(1 - 2*S))
            E = float((Lf + Lb + Lo + spread).upper())
            rec = dict(E=E, N=N, Kf=Kf, Lf=float(Lf.upper()), Lb=float(Lb.upper()), Lout=float(Lo.upper()), spread=float(spread.upper()), U0=float(abs(Xb/rho0 - 1).upper()))
            if best is None or E < best['E']: best = rec
        return best

if __name__ == '__main__':
    import time
    n = int(sys.argv[1]); lam2 = float(sys.argv[2]); Mout = float(sys.argv[3]) if len(sys.argv) > 3 else (200.0 if n == 4 else 10.0)
    beta = float(sys.argv[4]) if len(sys.argv) > 4 else 0.35
    M = Mid(n, Mout, beta)
    ca = 2*math.pi*lam2; cbv = ca*1.05
    t0 = time.time(); print('real', M.real_ray(ca, cbv), f'{time.time()-t0:.2f}s')
    for sg in (6, 8, 10, 15, 20, 40, 80, 150, 300):
        if sg*1.04 > 10*math.sqrt(ca): break
        t0 = time.time(); r = M.ray(ca, cbv, sg, sg*1.04)
        print(sg, r, f'{time.time()-t0:.2f}s', flush=True)
