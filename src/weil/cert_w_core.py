# Строгий (arb) сертификат для усечённой формы Вейля QW_lambda на окне. Не меняет существующих файлов.
# Основа: построение матрицы из sub5_bridge.py, но БЕЗ перехода к серединам (M_): радиусы сохраняются,
# производная F'(w) берётся разностью с СТРОГОЙ оценкой остатка по Коши, хвосты рядов оценены явно.
import sys, time, math, json
from flint import arb, acb, arb_mat, ctx
from ccm_arb import vonM

class Dual:
    """acb-число с производной по w (dual numbers): v + dv*eps."""
    __slots__ = ("v", "d")
    def __init__(s, v, d=None): s.v = v if isinstance(v, acb) else acb(v); s.d = (d if d is not None else acb(0))
    @staticmethod
    def c(x): return x if isinstance(x, Dual) else Dual(x)
    def __add__(s, o): o = Dual.c(o); return Dual(s.v+o.v, s.d+o.d)
    __radd__ = __add__
    def __sub__(s, o): o = Dual.c(o); return Dual(s.v-o.v, s.d-o.d)
    def __rsub__(s, o): return Dual.c(o)-s
    def __neg__(s): return Dual(-s.v, -s.d)
    def __mul__(s, o): o = Dual.c(o); return Dual(s.v*o.v, s.d*o.v+s.v*o.d)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = Dual.c(o); iv = 1/o.v; return Dual(s.v*iv, (s.d*o.v - s.v*o.d)*iv*iv)
    def __rtruediv__(s, o): return Dual.c(o)/s
    def exp(s): e = s.v.exp(); return Dual(e, s.d*e)
    def digamma(s): return Dual(s.v.digamma(), s.d*s.v.polygamma(1))

def build_full(lam2, Nmax, prec):
    """Возвращает (ent, L, info): ent[j][k] -- arb-шары (симметричная матрица (Nmax+1)^2), L=ln lam2 (шар).
    Все ряды обрезаны со строгой оценкой хвоста, производная F'(w) -- точная (двойные числа + trigamma), без разностей."""
    t0 = time.time(); ctx.prec = prec
    half = arb(1)/2; q = arb(1)/4; s2 = arb(2).sqrt()
    L = arb(lam2).log(); pi = arb.pi(); gE = arb.const_euler(); c0 = 2+gE-(4*pi).log(); l2pi = (2*pi).log()
    Lam = [(n, arb(vonM(n)).log()) for n in range(2, lam2+1) if vonM(n)]
    x = arb(lam2); S = sum(l*(x/n-1) for n, l in Lam)
    JM = int(prec*0.6931/(2*math.log(lam2)))+3
    # строгая оценка хвоста: sum_{j>=JM} lam2^{-2j} <= lam2^{-2JM}/(1-lam2^{-2})   (члены <= lam2^{-2j})
    Etail = ((x**(-2*JM))/(1-x**(-2))).upper()
    r = l2pi - sum(x**(-2*j)/(2*j*(2*j+1)) for j in range(1, JM)) + arb(0, Etail)
    const = 2*(c0 - (S - x*L + (1+gE)*x - r)/x.sqrt())/L
    logn = {n: arb(n).log() for n, _ in Lam}
    ps32 = (arb(3)/2).digamma()
    dEtail = ((L+1)*Etail).upper()
    def F(w):
        wd = Dual(acb(w), acb(1))
        I = acb(0, 1)
        b = Dual(acb(half), acb(0)) - wd*I; d = Dual(acb(half), acb(0)) + wd*I
        ebL = (b*L).exp(); edL = (-d*L).exp()
        t1 = Dual(acb(0))
        for n, l in Lam: t1 = t1 + l*((ebL - (b*logn[n]).exp())/(b*n) + (edL - (-d*logn[n]).exp())/d)
        t2 = (1+gE)*(ebL-1)/b - (ebL*L/b - (ebL-1)/(b*b))
        t3 = -l2pi*(1-edL)/d
        Sinf = (-1/(d-1))*((-ps32-gE)/2) + (1/(d*(d-1)))*((-(1+d/2).digamma()-gE)/2)
        tail = Dual(acb(0))
        for j in range(1, JM): tail = tail + (-(d+2*j)*L).exp()/((d+2*j)*(2*j*(2*j+1)))
        tail = tail + Dual(acb(arb(0, Etail), arb(0, Etail)), acb(arb(0, dEtail), arb(0, dEtail)))
        return t1+t2+t3+Sinf-tail
    om = [2*pi*n/L for n in range(Nmax+1)]
    Fv = []; dF = []
    for w in om:
        r_ = F(w); Fv.append(r_.v); dF.append(r_.d)
    Phi = [(q+w*w)*f for w, f in zip(om, Fv)]
    dPhi = [2*w*f+(q+w*w)*df for w, f, df in zip(om, Fv, dF)]
    ImPhi = [p.imag for p in Phi]; RePhi = [p.real for p in Phi]; dIm = [p.imag for p in dPhi]
    def Wu(n, m):
        if n == m: a = abs(n); return const + 2*RePhi[a] + 2*dIm[a]/L
        im_n = ImPhi[n] if n >= 0 else -ImPhi[-n]; im_m = ImPhi[m] if m >= 0 else -ImPhi[-m]
        on = om[n] if n >= 0 else -om[-n]; omm = om[m] if m >= 0 else -om[-m]
        return const + 2*(im_m-im_n)/(L*(omm-on))
    N = Nmax
    ent = [[None]*(N+1) for _ in range(N+1)]
    for j in range(N+1):
        for k in range(j, N+1):
            v = Wu(0, 0) if (j == 0 and k == 0) else (s2*Wu(0, k) if j == 0 else Wu(j, k)+Wu(j, -k))
            ent[j][k] = v; ent[k][j] = v
    info = dict(JM=JM, Etail=float(Etail), maxrad=max(float(e.rad()) for r_ in ent for e in r_),
                maxrel=max(float(e.rad()/abs(e.mid())) if e.mid() != 0 else 0 for r_ in ent for e in r_), t_build=time.time()-t0)
    return ent, L, info

def ldl_inertia(ent, n, t=None):
    """Строгий LDL^T шарами для ведущего блока n x n матрицы ent - t*I.
    Возвращает (neg, mind, ok): neg = число отрицательных опорных (= число СЗ < t, закон Сильвестра),
    ok=False если знак какого-то опорного не определён (шар содержит 0)."""
    Lm = [[None]*i for i in range(n)]; W = [[None]*i for i in range(n)]; d = []
    neg = 0; mind = None
    for k in range(n):
        akk = ent[k][k] if t is None else ent[k][k]-t
        dk = akk - sum((Lm[k][j]*W[k][j] for j in range(k)), arb(0))
        if dk.contains(0) or not (dk > 0 or dk < 0): return None, k, False
        if dk < 0: neg += 1
        d.append(dk)
        mind = dk if mind is None else mind
        inv = 1/dk
        for i in range(k+1, n):
            s = ent[i][k]
            s = s - sum((Lm[i][j]*W[k][j] for j in range(k)), arb(0))
            Lm[i][k] = s*inv
            W[i][k] = Lm[i][k]*dk
    return neg, d, True

def count_below(ent, n, t):
    neg, d, ok = ldl_inertia(ent, n, t)
    return neg if ok else None

def kvec(lam2, Nmax, prec):
    """Вектор k_lambda: C_n = (-1)^n sqrt(2/L) F_lambda(omega_n) (C_0 = F(0)/sqrt(L)), шарами.
    Коэффициенты a_j берутся из cert2._G['a'] ВМЕСТЕ с радиусами (flam2.FL2 их обрезает до середин)."""
    import flam2, cert2
    from flint import fmpz
    f = flam2.FL2(lam2, prec=max(1000, int(45*lam2+500), prec+200))
    ctx.prec = f.prec
    g = cert2._G; a = g['a']; Ml = g['Ml']; lam = g['lam']; Lf = g['L']; l2 = arb(lam2)
    f.a = a; f.B = [lam.sqrt()*a[j] for j in range(Ml)]
    S = [arb(sum(fmpz(n)**(2*j) for n in range(1, f.M+1))) for j in range(Ml)]
    f.C = [a[j]*S[j]/(lam.sqrt()*l2**(2*j)) for j in range(Ml)]
    Ck = []; maxrad = 0
    for n in range(Nmax+1):
        wn = 2*arb.pi()*n/Lf
        Fn = f.Phi(acb(wn)).real
        c = ((-1)**n)*((1/Lf.sqrt()) if n == 0 else (2/Lf).sqrt())*Fn
        Ck.append(c)
    ctx.prec = prec
    Ck = [+c for c in Ck]
    return Ck, dict(max_rel_rad=max(float(c.rad()/abs(c.mid())) for c in Ck if c.mid() != 0), mid_check=float(f.Fr(2*arb.pi()/Lf).mid()))

def eta_interval(ent, N, kc):
    n = N+1
    A = arb_mat(n, n, [ent[j][k] for j in range(n) for k in range(n)])
    k = arb_mat(n, 1, kc[:n])
    Ak = A*k
    num = sum((k[i, 0]*Ak[i, 0] for i in range(n)), arb(0)); den = sum((k[i, 0]*k[i, 0] for i in range(n)), arb(0))
    return num/den, den

def guess_mu1(ent, N, iters=8):
    n = N+1
    A = arb_mat(n, n, [ent[j][k].mid() for j in range(n) for k in range(n)])
    x = arb_mat(n, 1, [arb(1)/(1+j) for j in range(n)])
    for _ in range(iters):
        y = A.solve(x)
        nr = sum((y[i, 0]*y[i, 0] for i in range(n)), arb(0)).sqrt()
        x = arb_mat(n, 1, [(y[i, 0]/nr).mid() for i in range(n)])
    Ax = A*x
    return float((sum((x[i, 0]*Ax[i, 0] for i in range(n)), arb(0))/sum((x[i, 0]**2 for i in range(n)), arb(0))).mid())

def certify(ent, N, log=print):
    n = N+1; res = {'N': N}; t0 = time.time()
    neg, d, ok = ldl_inertia(ent, n)
    res['pd'] = bool(ok and neg == 0)
    if not res['pd']: res['why'] = 'ldl failed/neg'; return res
    res['min_pivot_lower'] = float(min(x.lower() for x in d))
    res['min_pivot_lower_pos'] = bool(all(x > 0 for x in d))
    nld = [0]
    def cnt(t):
        nld[0] += 1
        return count_below(ent, n, arb(t))
    # --- mu1
    g1 = guess_mu1(ent, N); res['guess_mu1'] = g1
    dl = 1e-9
    while True:
        lo1, hi1 = g1*(1-dl), g1*(1+dl)
        c_lo, c_hi = cnt(lo1), cnt(hi1)
        if c_lo == 0 and c_hi == 1: break
        dl *= 1e3
        if dl > 0.5:
            res['why'] = f'mu1 bracket failed ({c_lo},{c_hi})'; return res
    res['mu1'] = (lo1, hi1)
    # --- mu2: count(t)>=2 <=> t>mu2
    lo = hi1; hi = hi1*10
    while True:
        c = cnt(hi)
        if c is None: res['why'] = 'undetermined sign in scan'; return res
        if c >= 2: break
        lo = hi; hi = hi*10
        if hi > 1e30: res['why'] = 'mu2 not found'; return res
    cl = cnt(lo); assert cl == 1, cl
    while hi/lo > 1+1e-4:
        m = (lo*hi)**0.5
        c = cnt(m)
        if c is None: res['why'] = 'undetermined in bisect'; return res
        if c >= 2: hi = m
        else: lo = m
    res['mu2'] = (lo, hi); res['count_hi'] = cnt(hi)
    res['n_ldl'] = nld[0]; res['t_cert'] = time.time()-t0
    return res
