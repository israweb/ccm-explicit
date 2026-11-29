# pg3_final.py -- assembly of Corollary G3.5^(1) (log form) and thresholds, formal_partner_G3.md sec. 4.
#   |ln Wc - pred + 3 eps/(32 pi)| <= C_fin eps^2,  C_fin = sup|G2|/(4 pi^2) + C_R/(m_W - C_R eps^2)   on Z_I(R0)
import sys, json, math
sys.path.insert(0, '.')
from flint import arb, ctx
ctx.prec = 200
import pg3_const as PC
pi = arb.pi()
SUPG2 = {2: arb('0.704223'), 4: arb('3.85624'), 6: arb('14.4734')}      # pg3_dft.log (|nu| <= 1/(26 pi), lambda^2 >= 13)
GG = {R0: PC.Gamma1(R0)[0] for R0 in (2, 4, 6)}
cells = json.load(open('./pg3_gap.json'))
def row_for(eps, Delta, lam, R0):
    C, k = PC.CR(R0, eps, Delta, lam, GG[R0]); mW = PC.Wm_inf(eps); d = C*eps**2
    ok = d < mW
    Cfin = (SUPG2[R0]/(4*pi**2) + C/(mW - d)) if ok else None
    return C, mW, ok, Cfin, (1/(1 - d/mW) if ok else None)
rows = []
for cl in cells:
    a, b = cl['a'], cl['b']
    if b < 2*math.pi*13: continue
    a = max(a, 2*math.pi*13); eps = 2*pi/arb(a); lam = (arb(a)/(2*pi)).sqrt()
    r = dict(l2a=a/(2*math.pi), l2b=b/(2*math.pi))
    for R0 in (2, 4, 6):
        C, mW, ok, Cf, fac = row_for(eps, arb(cl['D1']), lam, R0)
        r[R0] = dict(C=float(C.upper()), ok=bool(ok), Cf=(float(Cf.upper()) if ok else None), fac=(float(fac.upper()) if ok else None), mW=float(mW.lower()))
    rows.append(r)
eps0 = arb('1e-3'); D_A4 = arb((8*pi - (56*pi + pi**2/4)*eps0.sqrt()).lower())
thm = {}
for R0 in (2, 4, 6):
    C, mW, ok, Cf, fac = row_for(eps0, D_A4, (1/eps0).sqrt(), R0)
    thm[R0] = dict(C=float(C.upper()), Cf=float(Cf.upper()), fac=float(fac.upper()), mW=float(mW.lower()))
    print(f"lambda^2 >= 1000 (Lemma A.4 gap): R0={R0}: C_R <= {thm[R0]['C']:.5g}, m_W >= {thm[R0]['mW']:.6f}, C_fin <= {thm[R0]['Cf']:.5g} (factor {thm[R0]['fac']:.6f})")
print()
for R0 in (2, 4, 6):
    bad = [r['l2b'] for r in rows if not r[R0]['ok']]
    thr = max(bad) if bad else 13.0
    print(f"R0={R0}: log form (C_R eps^2 < m_W) holds for all lambda^2 >= {thr:.3f};", end=' ')
    for lim in (2.0, 1.1, 1.01):
        badf = [r['l2b'] for r in rows if not (r[R0]['ok'] and r[R0]['fac'] <= lim)]
        print(f" factor<={lim}: lambda^2 >= {max(badf) if badf else 13.0:.2f};", end='')
    print()
bands = [13, 15, 17, 20, 25, 30, 50, 100, 300, 1000.01]
print("\nband lam^2 | C_R(2) C_R(4) C_R(6) | C_fin(2) C_fin(4) C_fin(6)   (max over cells; '-' = log form not yet valid on whole band)")
for lo, hi in zip(bands[:-1], bands[1:]):
    S = [r for r in rows if r['l2b'] > lo and r['l2a'] < hi]
    def f(R0, key):
        v = [r[R0][key] for r in S]
        return '-' if any(x is None for x in v) else f"{max(v):.5g}"
    print(f"[{lo},{hi}) | {f(2,'C')} {f(4,'C')} {f(6,'C')} | {f(2,'Cf')} {f(4,'Cf')} {f(6,'Cf')}")
# uniform constants for lambda^2 >= L0
for L0 in (16, 20, 30, 50, 100):
    out = []
    for R0 in (2, 4, 6):
        S = [r for r in rows if r['l2a'] >= L0 - 1e-9 or (r['l2b'] > L0 and r['l2a'] < L0)]
        if any(not r[R0]['ok'] for r in S if r['l2a'] >= L0 - 1e-9): out.append('n/a'); continue
        # for the partial first cell recompute at eps = 1/L0
        lam = arb(L0).sqrt(); eps = arb(1)/L0; Dc = min(r['l2a'] <= L0 < r['l2b'] and cl or 1e9 for r, cl in [(r, None) for r in []]) if False else None
        Dfirst = min(c['D1'] for c in cells if c['b']/(2*math.pi) > L0 and c['a']/(2*math.pi) <= L0)
        C, mW, ok, Cf, fac = row_for(eps, arb(Dfirst), lam, R0)
        vals = [r[R0]['Cf'] for r in S if r['l2a'] >= L0 - 1e-9] + [float(Cf.upper()), thm[R0]['Cf']]
        valsC = [r[R0]['C'] for r in S if r['l2a'] >= L0 - 1e-9] + [float(C.upper()), thm[R0]['C']]
        out.append(f"C_R<={max(valsC):.5g}, C_fin<={max(vals):.5g}")
    print(f"all lambda^2 >= {L0}:  R0=2: {out[0]};  R0=4: {out[1]};  R0=6: {out[2]}")
json.dump(dict(rows=rows, thm=thm), open('./pg3_final.json', 'w'))
