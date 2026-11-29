# tr_lib: explicit error terms for the operator trace-difference formula (formal_trace.md).
# All bounds are closed-form (floating point, monotone formulas); delta(lambda) is read from the
# arb-certified Rouche logs rou_assemble.log (zeta) and rou_passemble.log (partner, d = 7).
import math, re, os
HERE = os.path.dirname(os.path.abspath(__file__))
TWO_PI = 2*math.pi
# ---------- zero counting (state exactly, "сверить") ----------
# zeta: |N(T) - (T/2pi) ln(T/2pi e)| <= Qz(T), T >= e.  Envelope of Rosser 1941 (0.137,0.443,2.463),
# Trudgian 2014 (0.112,0.278,3.385), Platt-Trudgian 2015 (0.110,0.290,3.165), Hasanalizade-Shen-Wong 2022
# (0.1038,0.2573,9.4925, corrected C3 per Bellotti-Wong 2024): take (0.137, 0.443, 9.4925) >= all.
QA, QB, QC = 0.137, 0.443, 9.4925
def Qz(T):  return QA*math.log(T) + QB*math.log(math.log(T)) + QC
def dQz(T): return QA/T + QB/(T*math.log(T))
# L(s,chi), primitive mod q, N(T,chi) = #{|gamma| <= T}: |N(T,chi) - (T/pi) ln(qT/2pi e)| <= Qc(T,q).
# Bennett-Martin-O'Bryant-Rechnitzer 2021: 0.22737 l + 2 ln(1+l) - 0.5, l = ln(q(T+2)/2pi);
# envelope used here (also dominates McCurley/Trudgian-type 0.317 ln(qT)+6.4): 0.317 ln(q(T+2)) + 2 ln(1+ln(q(T+2))) + 6.9
def Qc(T, q):
    u = math.log(q*(T + 2)); return 0.317*u + 2*math.log(1 + u) + 6.9
def dQc(T, q):
    u = math.log(q*(T + 2)); return (0.317 + 2/(1 + u))/(T + 2)
# ---------- tails  sum_{|a_gamma| > T} a^{-2m}  (all zeros, both signs) ----------
def tail_zeta(T, m=1):
    p = 2*m
    main = T**(1 - p)*(math.log(T/TWO_PI)/(p - 1) + 1/(p - 1)**2)/TWO_PI
    err = 2*Qz(T)*T**(-p) + dQz(T)*T**(1 - p)/(p - 1)
    return 2*(main + err)
def tail_chi(T, q, m=1):
    p = 2*m
    main = T**(1 - p)*(math.log(q*T/TWO_PI)/(p - 1) + 1/(p - 1)**2)/math.pi
    err = 2*Qc(T, q)*T**(-p) + dQc(T, q)*T**(1 - p)/(p - 1)
    return main + err
# ---------- counts ----------
def Nz_up(T):  return T/TWO_PI*math.log(T/(TWO_PI*math.e)) + Qz(T)          # zeros 0<Im rho<=T
def Nc_up(T, q): return T/math.pi*math.log(q*T/(TWO_PI*math.e)) + Qc(T, q)  # zeros |gamma|<=T
def nmax_zeta(T, delta):
    th = delta*math.log(T/TWO_PI)/math.pi
    return float('inf') if th >= 1 else max(1.0, 2*Qz(T)/(1 - th))
def nmax_chi(T, q, delta):
    th = 2*delta*math.log(q*T/TWO_PI)/math.pi
    return float('inf') if th >= 1 else max(1.0, 2*Qc(T, q)/(1 - th))
# ---------- delta(lambda) from the Rouche logs ----------
def _read(fn, start_pat=None):
    rows = []; on = start_pat is None
    for ln in open(os.path.join(HERE, fn)):
        if start_pat and start_pat in ln: on = True; continue
        if on and start_pat and ln.startswith('==='): break
        mm = re.search(r'ln delta <= (-?[\d.]+)', ln) or (re.search(r'\s(-[\d.]+) \(r1=', ln) if on else None)
        if on and mm:
            f = ln.split()
            try: rows.append((float(f[0]), float(f[1]), float(mm.group(1))))
            except ValueError: pass
    return rows
DZ = _read('rou_assemble.log')
# conservative merge with the revised step function of Thm 5.4(3) (rev_rou_delta.log): for lambda^2 >= 1.5915e11
# use the weaker of the two tail bounds (box-wise rou_assemble: -1.5088e9; revised pointwise: -1.46203e9).
_REV_TAIL = -1.46203e9
DZ = [(lo, hi, max(v, _REV_TAIL) if lo >= 1.59e11 else v) for lo, hi, v in DZ]
D7 = _read('rou_passemble.log', '=== d = 7 ===')
def lndelta(lam2, table):
    best = None
    for lo, hi, v in table:
        if lo <= lam2 <= hi or (hi == float('inf') and lam2 >= lo):
            best = v if best is None else max(best, v)
    if best is None: raise ValueError('lambda^2 outside certified range')
    return best
# ---------- filter and Lipschitz ----------
def Phi(z, m=1):  # Phi^sharp_m = (1/4+z^2)^{-1} (1+z^2)^{1-m}
    return 1/((0.25 + z*z)*(1 + z*z)**(m - 1))
def lip_weight(a, delta, t, m=1, shift=0.0, a1=14.134725):
    """bound for Lip of Phi(z)cos(tz) on conv(C) divided by cosh(t(1/2+delta)), for a cluster whose
       zero closest to 0 is >= max(a - shift, a1) (shift = 2 n_max delta)"""
    ac = max(a - shift, a1) - delta
    e = delta + delta*delta
    den1 = ac*ac - e; den2 = ac*ac + 0.75 - e
    ph = 1/(den1*den2**(m - 1))
    zmax = a + shift + delta + 1
    return ph*(t + 2*m*zmax/den1)
def h_triv(u): return (1 + u)*math.log1p(u) - u   # trivial-zero terms, exact: sum_k u^{2k+2}/((2k+1)(2k+2)) - u^{2k+1}/(2k(2k+1))
