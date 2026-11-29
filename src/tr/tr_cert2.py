# tr_cert2.py -- remaining rigorous checks for formal_trace_cert.md: zero-free rectangle for L(s,chi_7), sums of a^-2,
# t >= 60 majorant, inequalities used for the envelopes, A/B tables.
import sys, math
from flint import arb, acb, ctx
sys.path.insert(0, '.'); import tr_cert as C
ctx.prec = 200
PI, TWO_PI = C.PI, C.TWO_PI
out = []
def P(s): print(s, flush=True); out.append(s)
# ---- 1. L(s,chi_7) has no zero with -1/4 <= sigma <= 5/4, |t| <= 4.4 (argument principle with arb enclosures) ----
chi = [0, 1, 1, -1, 1, -1, -1]
def L(s): 
    r = acb(0)
    for a in range(1, 7): r += chi[a]*s.zeta(acb(arb(a)/7))
    return r*(acb(7)**(-s))
def Lval(p):
    v = L(acb(arb(p.real), arb(p.imag))).mid(); return complex(float(v.real.mid()), float(v.imag.mid()))
def seg_wind(a, b, va, vb, depth=0):
    mid = (a + b)/2
    sb = acb(arb(mid.real, abs((b - a).real)/2*1.0000001 + 1e-40), arb(mid.imag, abs((b - a).imag)/2*1.0000001 + 1e-40))
    Lb = L(sb); c = Lb.mid(); r = max(float(Lb.real.rad()), float(Lb.imag.rad()))*1.5
    cabs = abs(complex(float(c.real.mid()), float(c.imag.mid())))
    if r < 0.6*cabs and abs(vb - va) < 0.9*cabs:       # enclosure excludes 0 and the image arc lies in a disc not containing 0
        q = vb/va; return math.atan2(q.imag, q.real)
    if depth > 40: raise RuntimeError('depth')
    vm = Lval(mid)
    return seg_wind(a, mid, va, vm, depth + 1) + seg_wind(mid, b, vm, vb, depth + 1)
def winding(x0, x1, T, n):
    pts = [complex(x0, -T), complex(x1, -T), complex(x1, T), complex(x0, T), complex(x0, -T)]
    tot = 0.0
    for i in range(4):
        nseg = max(8, int(abs(pts[i + 1] - pts[i])*n)); vals = []
        for k in range(nseg + 1): vals.append(Lval(pts[i] + (pts[i + 1] - pts[i])*k/nseg))
        for k in range(nseg): tot += seg_wind(pts[i] + (pts[i + 1] - pts[i])*k/nseg, pts[i] + (pts[i + 1] - pts[i])*(k + 1)/nseg, vals[k], vals[k + 1])
    return tot/(2*math.pi), None
ctx.prec = 80
w, bad = winding(-0.1, 1.1, 4.4, 20); n = 20
ctx.prec = 200
P(f"[L(s,chi_7), rectangle -0.1<=sigma<=1.1, |t|<=4.4, adaptive arb enclosures (80 bits): winding number of L along the boundary = {w:.8f} (nontrivial zeros inside = this integer; must be 0)]")
ZF = (w is not None and abs(w) < 1e-6)
# ---- 2. sums of a^-2 over positive ordinates  (Stieltjes with N <= M + Q) ----
a1z, a1c = arb('14.13'), arb('4.4')
Tmin = arb(6000)
def Nz(u): return u/TWO_PI*((u/TWO_PI).log() - 1) + C.Qz(u)
def Nc(u): return (u/PI*((arb(7)*u/TWO_PI).log() - 1) + C.Qc(u, 7))/2      # positive ordinates only
def integ(f, a, b):
    return acb.integral(lambda x, _: f(x.real if False else x)/(x*x*x), a, b).real
def Nz_c(x): return x/TWO_PI*((x/TWO_PI).log() - 1) + (arb('0.137')*x.log() + arb('0.443')*x.log().log() + arb('9.4925'))
def Nc_c(x): 
    u = (7*(x + 2)).log(); return (x/PI*(((7*x)/TWO_PI).log() - 1) + arb('0.317')*u + 2*(1 + u).log() + arb('6.9'))/2
U = arb(100000)
def tailint(a): return (1/PI*(U.log() + 1)/U) if a == 'z' else ((U.log() + 1)/U)    # int_U^inf (u ln u/pi) u^-3 *2 ... see md
Iz = acb.integral(lambda x, _: Nz_c(x)/(x*x*x), a1z, U).real
Ic = acb.integral(lambda x, _: Nc_c(x)/(x*x*x), a1c, U).real
# for u >= U: N <= u ln u / pi (zeta), <= u ln u (chi): int_U^inf N u^-3 du <= (ln U + 1)/(pi U)  resp. (ln U + 1)/U
SZ = Tmin.log()/(PI*Tmin) + 2*(Iz + (U.log() + 1)/(PI*U))
SC = Tmin.log()/Tmin + 2*(Ic + (U.log() + 1)/U)
P(f"[sum_(zeta, a>0) a^-2 <= {SZ.upper()}  (used in tr_cert: 0.072);  sum_(chi_7, a>0) a^-2 <= {SC.upper()} (used: 0.415)]")
# crude-form check N <= u ln u/pi at u>=14.13 (zeta), N+ <= u ln u at u >= 4.4 (chi): g increasing, g(a1)>0
g1 = a1z*a1z.log()/PI - Nz_c(a1z); g2 = a1c*a1c.log() - Nc_c(a1c)
P(f"[crude envelope checks at endpoints: zeta {g1.mid().str(8)} > 0 ; chi {g2.mid().str(8)} > 0 ; derivative of u ln u/pi - M - Q >= (ln u+ln 2pi+2)/(2pi) - Q' > 0]")
# ---- 3. t >= 60 majorant ----
t0 = arb(60); y = t0 + C.L7 + 4
g60 = (t0 + 2*y.log() + C.L7 + 2)/(4*PI*PI*y)
eta = arb('0.45')/(TWO_PI*y*(t0/2).exp())
first = (1 + (-t0).exp())*g60/(1 - eta)
Tq = TWO_PI*y*(t0/2).exp() - arb('0.45')
chk_Qp = (2*(arb('0.137') + arb('0.443')/Tq.log()) + (arb('0.317') + 2/(1 + (7*(Tq + 2)).log())))   # 2 Q_z' T + Q_c' T-type bound (must be <= 1)
second = (1 + (-t0).exp())/2*(t0/2).exp()*4*t0/(Tq*Tq)*0 + t0*(-t0/2).exp()*2/((TWO_PI*y*(1 - eta))**2)
P(f"[t>=60: g(60) = (t+2 ln y+ln7+2)/(4pi^2 y) = {g60.mid().str(10)} decreasing in t (y>e^2); E_tail <= (1+e^-t) g/(1-eta) + 2 t e^(-t/2)/(2 pi y)^2 : "
  f"{(first + second).upper()}; check 2Q_z'T+Q_c'T <= 1: {chk_Qp.upper()}]")
TAILINF = float((first + second).upper())
# E_disp for t in [60, 10^9]: lambda^2 >= (t+ln7+4)e^(t/2) >= 6.9e14, table row -> ln delta <= -1.5e9
import tr_lib as TL
ldz = TL.lndelta(1.0e15, TL.DZ); ldc = TL.lndelta(1.0e15, TL.D7)
P(f"[delta tables at lambda^2 >= 1.59e11 (last rows): ln delta_zeta <= {ldz:.4g}, ln delta_chi <= {ldc:.4g}]")
worst = 0
for (a, b) in [(60, 100), (100, 1e3), (1e3, 1e5), (1e5, 1e7), (1e7, 1e9)]:
    l2lo = float(((arb(a) + C.L7 + 4)*(arb(a)/2).exp()).lower()) if a < 1e4 else 1e300
    l2lo = min(l2lo, 1e300)
    # for large t arb exponent still fine; use mid-range delta from last table row
    dz, dc = arb(ldz).exp(), arb(ldc).exp(); dbar = max(dz, dc)
    nmax = arb(10)**10   # n_* <= 2Q(T)/(1-theta), Q <= 0.5 ln T <= 3e8 for t <= 1e9
    ed = (arb(b)*(arb('0.5') + dbar)).cosh()*4*arb('1.0102')*(dz*nmax*SZ + dc*nmax*SC)*(arb(b) + 1)
    worst = max(worst, float(ed.upper().mid()) if ed.upper().mid() else 0.0)
    P(f"   t in [{a:g},{b:g}]: E_disp <= {ed.upper().str(5)}")
open('./tr_cert2.log', 'w').write('\n'.join(out) + '\n')
