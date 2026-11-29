# j0_symb.py -- Lemma J0, exact rational arithmetic (fractions.Fraction; sympy only to read the rational functions A_j'):
# Taylor coefficients of
#   F_n(p, eta) = d/ds [ ln Y^(3)_n(s) - ln Y_7^(n)(s) ],   s = 1/eta, p = s/c, nu = p*eta, w = p/2,  X = X_7^(n)(nu) in Y^(3),
# for a <= A_MAX (power of p), b <= B_MAX (power of eta).
# Outer part:  d/ds ln Y^(3) = -1/2 arsinh(p/2) + sum_{j=1..3} nu^j/2 * A_j'(u; X),  u = w + sqrt(1+w^2)   (A_j' = dA_j/dw, g2_outer_sym.pkl)
# Inner part:  d/ds ln Y_7  = P'/P + sum_{a=1..7} nu^a d/ds (N_a/P^a)   -- recomputed here directly from N_a, P (mid_formal.pkl),
#              independently of the (Dc, rv) transformation used in g2_junction.py / r12_const.py (part J).
# All series are exact truncated power series with Fraction coefficients.
import sys, pickle, time
from fractions import Fraction as Fr
import sympy as sp
A_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
B_MAX = int(sys.argv[2]) if len(sys.argv) > 2 else 8
SY = pickle.load(open('./g2_outer_sym.pkl', 'rb'))
FM = pickle.load(open('./mid_formal.pkl', 'rb'))
# ---------- univariate truncated series (lists of Fractions) ----------
def smul(a, b, L):
    r = [Fr(0)]*L
    for i, x in enumerate(a[:L]):
        if x:
            for j, y in enumerate(b[:L-i]): r[i+j] += x*y
    return r
def sinv(a, L):            # 1/a, a[0] != 0
    r = [Fr(0)]*L; r[0] = 1/a[0]
    for k in range(1, L):
        r[k] = -sum(a[i]*r[k-i] for i in range(1, min(k, len(a)-1)+1))/a[0]
    return r
def peval_series(coefs, ser, L):   # polynomial(coefs) o ser
    r = [Fr(0)]*L; pw = [Fr(1)] + [Fr(0)]*(L-1)
    for c in coefs:
        if c: r = [x + c*y for x, y in zip(r, pw)]
        pw = smul(pw, ser, L)
    return r
def binom_half(k):
    r = Fr(1)
    for i in range(k): r *= (Fr(1, 2) - i)/(i+1)
    return r
# ---------- bivariate truncated (dict (a,b) -> Fraction) ----------
def bmul(A, B):
    R = {}
    for (a1, b1), x in A.items():
        for (a2, b2), y in B.items():
            a, b = a1+a2, b1+b2
            if a <= A_MAX and b <= B_MAX: R[(a, b)] = R.get((a, b), 0) + x*y
    return {k: v for k, v in R.items() if v}
def badd(A, B, s=1):
    R = dict(A)
    for k, v in B.items(): R[k] = R.get(k, 0) + s*v
    return {k: v for k, v in R.items() if v}
def table(n):
    t0 = time.time()
    q = 2*n + 1
    kap = list(FM[n]['kap'])
    nu = {(1, 1): Fr(1)}
    X7 = {(0, 0): Fr(q)}
    for a in range(1, len(kap)):
        if kap[a] and a <= min(A_MAX, B_MAX): X7[(a, a)] = -Fr(kap[a])
    # ---- outer: series in w (w = p/2) ----
    L = A_MAX + 8
    sq = [Fr(0)]*L
    for k in range(0, L, 2): sq[k] = binom_half(k//2)
    useries = list(sq); useries[1] += 1                       # u = w + sqrt(1+w^2)
    # -1/2 arsinh(w): arsinh(w) = sum_k (-1)^k (2k)!/(4^k k!^2 (2k+1)) w^(2k+1)
    from math import comb
    OUT = {}
    for k in range(0, (A_MAX+1)//2 + 1):
        deg = 2*k + 1
        if deg > A_MAX: break
        cf = Fr((-1)**k*comb(2*k, k), 4**k*(2*k+1))
        OUT[(deg, 0)] = -Fr(1, 2)*cf/Fr(2)**deg                # w^deg = p^deg / 2^deg
    uS, XS = sp.symbols('u X')
    for j in (1, 2, 3):
        num, den = sp.fraction(sp.cancel(sp.sympify(SY['Ap'][j])))
        PN = sp.Poly(sp.expand(num), XS, uS); PD = sp.Poly(sp.expand(den), uS)
        dcoef = [Fr(int(sp.Rational(PD.coeff_monomial(uS**i)).p), int(sp.Rational(PD.coeff_monomial(uS**i)).q)) for i in range(PD.degree()+1)]
        dser = peval_series(dcoef, useries, L)
        assert all(x == 0 for x in dser[:j]) and dser[j] != 0, (j, dser[:j+1])
        dinv = sinv(dser[j:], L)                                # 1/den = w^-j * dinv
        Xdeg = PN.degree(XS)
        term = {}
        for kx in range(Xdeg + 1):
            nk = [Fr(0)]*(PN.degree(uS)+1)
            for (ex, eu), c in PN.terms():
                if ex == kx: nk[eu] = Fr(int(sp.Rational(c).p), int(sp.Rational(c).q))
            ser = smul(peval_series(nk, useries, L), dinv, L)    # = w^j * (n_k/den)
            # nu^j/2 * X^k * w^-j * ser(w) ;  nu^j w^-j = (p eta)^j (2/p)^j = 2^j eta^j
            S = {}
            for i, x in enumerate(ser):
                if x and i <= A_MAX: S[(i, j)] = Fr(2)**j/2*x/Fr(2)**i     # w^i = p^i/2^i
            Xk = {(0, 0): Fr(1)}
            for _ in range(kx): Xk = bmul(Xk, X7)
            term = badd(term, bmul(S, Xk))
        OUT = badd(OUT, term)
    # ---- inner ----
    s = sp.symbols('s')
    Pn = sum(sp.Rational(x.numerator, x.denominator)*s**i for i, x in enumerate(FM[n]['P']))
    def eta_series(expr_s, shift):
        # series in eta of eta^shift * expr(s = 1/eta), expr rational in s; exact
        e = sp.symbols('e')
        ex = sp.cancel(sp.together(expr_s.subs(s, 1/e)*e**shift))
        if ex == 0: return [Fr(0)]*(B_MAX+1)
        nm, dn = sp.fraction(ex)
        pn = sp.Poly(nm, e); pd = sp.Poly(dn, e)
        nc = [Fr(int(sp.Rational(pn.coeff_monomial(e**i)).p), int(sp.Rational(pn.coeff_monomial(e**i)).q)) for i in range(pn.degree()+1)]
        dc = [Fr(int(sp.Rational(pd.coeff_monomial(e**i)).p), int(sp.Rational(pd.coeff_monomial(e**i)).q)) for i in range(pd.degree()+1)]
        # strip common powers of e in the denominator
        z = 0
        while dc[z] == 0: z += 1
        Lb = B_MAX + 1 + z
        r = smul(nc + [Fr(0)]*Lb, sinv(dc[z:], Lb), Lb)
        assert all(x == 0 for x in r[:z]), "negative power of eta"
        return r[z:z+B_MAX+1]
    INN = {}
    r0 = eta_series(sp.diff(Pn, s)/Pn, 0)
    for b, x in enumerate(r0):
        if x: INN[(0, b)] = x
    for a in range(1, len(FM[n]['N'])):
        if a > A_MAX: break
        Na = sum(sp.Rational(x.numerator, x.denominator)*s**i for i, x in enumerate(FM[n]['N'][a]))
        ra = eta_series(sp.diff(Na/Pn**a, s), a)               # nu^a g(s) = p^a * eta^a g(1/eta)
        for b, x in enumerate(ra):
            if x: INN[(a, b)] = INN.get((a, b), 0) + x
    C = badd(OUT, INN, -1)
    print(f"n={n}: exact table a<={A_MAX}, b<={B_MAX} in {time.time()-t0:.1f}s", flush=True)
    return C
if __name__ == '__main__':
    res = {}
    claimed = lambda a, b: b >= 4 or (a >= 8 and b >= 1) or (a >= 9 and b == 0)
    for n in (4, 0):
        C = table(n); res[n] = C
        supp = sorted(C)
        print(f"  nonzero with a+b<=3: {[k for k in supp if sum(k) <= 3]}   (Lemma J0 to order 3 <=> empty)")
        print(f"  nonzero with a<=7, b<=3: {[k for k in supp if k[0] <= 7 and k[1] <= 3]}")
        print(f"  nonzero outside {{b>=4}} U {{a>=8,b>=1}} U {{a>=9,b=0}}: {[k for k in supp if not claimed(*k)]}")
        zin = [(a, b) for a in range(A_MAX+1) for b in range(B_MAX+1) if claimed(a, b) and (a, b) not in C]
        print(f"  exact zeros inside that set: {zin}")
        print("  b=0 column:", [(a, str(C[(a, 0)])) for a in range(A_MAX+1) if (a, 0) in C])
        print("  a=8 row:", [(b, str(C[(8, b)])) for b in range(B_MAX+1) if (8, b) in C])
        for b in range(4, min(B_MAX, 6)+1):
            print(f"  eta^{b} row (a<=5):", [(a, str(C[(a, b)])) for a in range(6) if (a, b) in C])
        for fn in (f'./g2_junction_{n}.pkl', f'./r12_junction_{n}.pkl'):
            try: Dd = pickle.load(open(fn, 'rb'))
            except Exception as ex: print(f"  ({fn}: {ex})"); continue
            rp = Dd.get('rp'); re = Dd.get('re')
            if rp is None: print(f"  ({fn}: keys {list(Dd)[:8]})"); continue
            mx = 0.0; worst = None; big = 0.0
            cd = Dd['coef'] if isinstance(Dd['coef'], dict) else {(a, b): v for a, row in enumerate(Dd['coef']) for b, v in enumerate(row)}
            for (a, b), v in cd.items():
                if a > A_MAX or b > B_MAX: continue
                exv = abs(float(C.get((a, b), 0)))*rp**a*re**b
                big = max(big, exv)
                if abs(v - exv) > mx: mx, worst = abs(v - exv), (a, b)
            print(f"  DFT check {fn.split('/')[-1]} (rho={rp},{re}): max | |c_ab|_DFT - |exact|rho^a rho^b | = {mx:.3g} at {worst}; largest coefficient {big:.3g}; T = {Dd.get('T')}")
    pickle.dump({n: {k: (v.numerator, v.denominator) for k, v in res[n].items()} for n in res}, open('./j0_symb.pkl', 'wb'))
