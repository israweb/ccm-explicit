# g2_outer_bound.py -- RIGOROUS uniform defect bound for the outer approximant Y^(3) (closes G2 for Theorem D.7 / Lemma M.6(i)).
#  theta^(3)(s) = theta(zeta, eps, X), zeta = sqrt(1+w^2) - w, eps = 2/s, X = chi/c   (see g2_outer.py; independent of c otherwise!)
#  Part 0: the physical set P = {zeta(w): |Im w| <= 1/2, Re w >= -1/250} is covered by the discs D_k (and conjugates; theta(conj) = conj theta).
#  Part 1: holomorphy of theta on the closed polydiscs {|zeta - z_k| <= R_k} x {|eps| <= 1/4} (4-D ball cells: no branch cut is met).
#  Part 2: crude bound B_k on the torus (R_k, 1/4)  [adaptive ball cells, X a real ball].
#  Part 3: g = theta/eps^4 on the torus (rho_k, rho_eps = 1/20): DFT of samples + aliasing tail -> sup |g| <= M_k.
#  Result: |theta^(3)(s)| <= M_out |eps|^4 = 16 M_out |s|^-4  for |s| >= 40, Re s >= -1/2 (with c >= 62.5), |Im s| <= c.
import sys, time, cmath, math, os
sys.path.insert(0, '.')
from g2_outer import OuterTheta
from flint import acb, arb, ctx, acb_mat
ctx.prec = 140
pi = arb.pi()
OT = OuterTheta()
DISCS = [(0.10, 0.13, 0.18), (0.33, 0.17, 0.22), (0.58, 0.32, 0.38), (0.86, 0.36, 0.42), (0.82-0.33j, 0.22, 0.27)]
REPS, RHOEPS = arb(1)/4, arb(1)/20
XR = {'n=4': (8.8, 9.0), 'n=0': (0.95, 1.0)}
def ball(cx, r):   # complex ball center cx (python complex), radius r (float), as acb with real/imag radius r
    return acb(arb(cx.real, r), arb(cx.imag, r))
def Xball(rng): return acb(arb((rng[0]+rng[1])/2, (rng[1]-rng[0])/2))
# ---------- Part 0: coverage ----------
def coverage():
    # grid in w = t + i y, y in [0, 1/2] (conjugate half by symmetry), t in [-1/250, 20]; |zeta'(w)| = |zeta/q| <= 1.2 there;
    # for |w| >= 40: |zeta| <= 1/(2|w|-1) <= 1/79 and D_1 contains the disc |zeta| <= 1/79.
    assert abs(0.0 - DISCS[0][0]) + 1/79 < DISCS[0][1]
    bad = 0; npts = 0; minmargin = 9
    t = -1/250
    while t <= 40:
        ht = 0.002*max(1.0, t*t/4)
        for i in range(0, 251):
            y = 0.5*i/250; w = complex(t, y); q = cmath.sqrt(1+w*w); z = q - w
            h = math.hypot(ht, 0.002)/2*1.5*abs(z)/abs(q)   # half-diagonal of the grid cell x local Lipschitz bound |zeta/q| (x1.5 safety)
            ok = False
            for (zc, r, R) in DISCS:
                for cc in (zc, complex(zc).conjugate()):
                    m = r - abs(z - cc) - h
                    if m > 0: ok = True
            npts += 1
            if not ok: bad += 1
        t += ht
    return npts, bad
# ---------- Part 1: holomorphy ----------
def args_ok(Z, E):
    for sg in (1, -1):
        e = 1 + sg*E; omz2 = 1 - Z*Z
        Q = (omz2*e)**2 + 4*Z*Z
        if not (Q.real.lower() > 0 or Q.imag.lower() > 0 or Q.imag.upper() < 0): return False
        den = omz2*e + Q.sqrt()
        if not (abs(den).lower() > 0): return False
        zs = 2*Z/den
        for a in (den/2, (1+Z)/(1+zs), (1+zs*zs)/(1+Z*Z), e):
            if not (a.real.lower() > 0): return False
        if not (abs(1+Z*Z).lower() > 0 and abs(1+zs*zs).lower() > 0): return False
    return True
def check_cell(zc, hz, ec, he, depth=0):
    if args_ok(ball(zc, hz), ball(ec, he)): return 1
    if depth >= 6: raise ValueError(f'holomorphy check failed near zeta={zc}, eps={ec}')
    n = 0
    for dz in ((-1, -1), (-1, 1), (1, -1), (1, 1)):
        for de in ((-1, -1), (-1, 1), (1, -1), (1, 1)):
            n += check_cell(zc + complex(dz[0], dz[1])*hz/2, hz/2, ec + complex(de[0], de[1])*he/2, he/2, depth+1)
    return n
def holomorphy(zc, R, hz=0.04, he=0.0625):
    n = 0; Rf = float(REPS.mid())
    nz = int(math.ceil(R/hz)); ne = int(math.ceil(Rf/he))
    for i in range(-nz, nz):
        for j in range(-nz, nz):
            c = complex(zc) + complex(i+0.5, j+0.5)*hz
            if abs(c - complex(zc)) - hz*1.42 > R: continue
            for k in range(-ne, ne):
                for l in range(-ne, ne):
                    ce = complex(k+0.5, l+0.5)*he
                    if abs(ce) - he*1.42 > Rf: continue
                    n += check_cell(c, hz/2, ce, he/2)
    return n
# ---------- Part 2/3: bounds (3 variables: zeta on |zeta-z_k| = r, eps on |eps| = r, X on |X - X0| = r) ----------
XC = {'n=4': (8.9, 0.1, 0.5, 24), 'n=0': (0.975, 0.025, 0.5, 14)}     # center, rho_X, R_X, N_X
def arc(zc, R, a0, a1):
    ph = (a0+a1)/2; r = R*(a1-a0)/2
    c = acb(complex(zc)) + acb(R)*acb(0, ph).exp()
    rr = float((r + c.real.rad() + c.imag.rad()).upper())*(1+1e-9)
    return acb(arb(c.real.mid(), rr), arb(c.imag.mid(), rr))
def adapt3(zc, R1, R2, x0, R3, box, cap, depth=0):
    (a, b), (c_, d), (e, f) = box
    v = abs(OT.theta(arc(zc, R1, a, b), arc(0, R2, c_, d), arc(x0, R3, e, f))).upper()
    if v.is_finite() and v < cap: return v
    if depth >= 9: raise ValueError('refinement failed')
    halves = lambda lo, hi: ((lo, (lo+hi)/2), ((lo+hi)/2, hi))
    return max(adapt3(zc, R1, R2, x0, R3, (I, J_, L), cap, depth+1) for I in halves(a, b) for J_ in halves(c_, d) for L in halves(e, f))
def theta_mag(Z, E, Xd):
    # rigorous upper bound for |Theta| on a (zeta, eps) cell, uniformly for X in the ball Xd: triangle inequality on the
    # pieces of R_+- (no cancellation needed), |eps| bounded below by the torus radius.
    em = abs(E).lower(); hmin = abs(1 - E/2).lower()
    rho = {}
    for sg in (1, -1):
        e = 1 + sg*E; omz2 = 1 - Z*Z
        Qv = (omz2*e)**2 + 4*Z*Z; d = omz2*e + Qv.sqrt(); zs = 2*Z/d; w = omz2/(2*Z)
        l = (d/2).log()
        lA = e.log() + ((1+Z)/(1+zs)).log(); lB = ((1+zs)/(1+Z)).log() + l; lC = ((1+zs*zs)/(1+Z*Z)).log() + 2*l
        U = lambda x: abs(x).upper()
        m1 = U(e)*U(l)/em
        m2 = U(d-2)*U(d-2*Z*Z)/(2*em*abs(d).lower()*abs(omz2).lower())
        m3 = U(l) + (U(Xd)+1)/4*(U(lA)+U(lB)) + U(lC)/2
        dL = lA - lB
        m4 = U(E)*(U(OT.Bval(2, zs, Xd))/abs(e).lower() + U(OT.Bval(2, Z, Xd))) + U(E)*U(w)*U(OT.lam(2, Xd))*(U(dL) + U(OT.T(2, zs) - OT.T(2, Z)))
        m5 = U(E)**2*(U(OT.Bval(3, zs, Xd))/abs(e).lower()**2 + U(OT.Bval(3, Z, Xd))) + (U(E)*U(w))**2*U(OT.lam(3, Xd))*(U(dL) + U(OT.T(3, zs) - OT.T(3, Z)))
        rho[sg] = m1 + m2 + m3 + m4 + m5
    U = lambda x: abs(x).upper()
    return (U(Z)**2*(rho[1] + rho[-1]).exp() + (U(1 - Z*Z)*U(1 - E/2) + U(E)*U(Xd)*U(Z)/2)*rho[-1].exp() + U(1 - E/2))/hmin
MAGSTAT = dict(cells=0, depth=0)
def mag_adapt(zc, R1, R2, Xd, a, b, c_, d, cap, depth=0):
    MAGSTAT['cells'] += 1; MAGSTAT['depth'] = max(MAGSTAT['depth'], depth)
    try: v = theta_mag(arc(zc, R1, a, b), arc(0, R2, c_, d), Xd)
    except Exception: v = arb('inf')
    if v.is_finite() and v < cap: return v
    if depth >= 10: raise ValueError('magnitude refinement failed')
    m1 = (a+b)/2; m2 = (c_+d)/2
    return max(mag_adapt(zc, R1, R2, Xd, x0, x1, y0, y1, cap, depth+1) for (x0, x1) in ((a, m1), (m1, b)) for (y0, y1) in ((c_, m2), (m2, d)))
def crude_mag(zc, R1, R2, x0, R3, N1, N2, cap=1e6):
    # rigorous: |Theta| <= B on the torus |zeta - zc| = R1, |eps| = R2, for all X with |X - x0| <= R3
    Xd = acb(arb(x0, float(R3.upper())*(1+1e-9)), arb(0, float(R3.upper())*(1+1e-9)))
    B = arb(0)
    for i in range(N1):
        for j in range(N2):
            v = mag_adapt(zc, R1, R2, Xd, 2*pi*i/N1, 2*pi*(i+1)/N1, 2*pi*j/N2, 2*pi*(j+1)/N2, cap)
            if v > B: B = arb(v)
    return B
def crude3(zc, R1, R2, x0, R3, N1, N2, N3, cap):
    B = arb(0); t = 2*pi
    for i in range(N1):
        for j in range(N2):
            for k in range(N3):
                v = adapt3(zc, R1, R2, x0, R3, ((t*i/N1, t*(i+1)/N1), (t*j/N2, t*(j+1)/N2), (t*k/N3, t*(k+1)/N3)), cap)
                if v > B: B = arb(v)
    return B
def fourier3(zc, r1, r2, x0, r3, R1, R2, R3, B, N1, N2, N3, k0):
    e1 = [acb(complex(zc)) + acb(r1)*acb(0, 2*pi*l/N1).exp() for l in range(N1)]
    e2 = [acb(r2)*acb(0, 2*pi*m/N2).exp() for m in range(N2)]
    e3 = [acb(x0) + acb(r3)*acb(0, 2*pi*t/N3).exp() for t in range(N3)]
    w1 = [acb(0, -2*pi*k/N1).exp() for k in range(N1)]; w2 = [acb(0, -2*pi*k/N2).exp() for k in range(N2)]; w3 = [acb(0, -2*pi*k/N3).exp() for k in range(N3)]
    F1 = acb_mat([[w1[(j*l) % N1] for l in range(N1)] for j in range(N1)]); F2 = acb_mat([[w2[(k*m) % N2] for k in range(N2)] for m in range(N2)])
    Cs = []; gm = arb(0)
    for t in range(N3):
        V = [[OT.theta(e1[l], e2[m], e3[t]) for m in range(N2)] for l in range(N1)]
        gm = max(gm, max(abs(V[l][m]).upper() for l in range(N1) for m in range(N2)))
        Cs.append(F1*acb_mat(V)*F2*(acb(1)/(N1*N2)))
    S = arb(0); low = arb(0)
    for j in range(N1):
        for k in range(N2):
            col = [Cs[t][j, k] for t in range(N3)]
            for tt in range(N3):
                a = abs(sum((col[t]*w3[(tt*t) % N3] for t in range(N3)), acb(0))/N3)
                if k >= k0: S += a
                else: low = max(low, a.upper())
    q = [arb(r1)/R1, arb(r2)/R2, arb(r3)/R3]; NN = [N1, N2, N3]
    P1 = arb(1); P2 = arb(1)
    for qi, Ni in zip(q, NN): P1 *= (1 - qi); P2 *= (1 - qi**Ni)
    T = B*(1 - P2)/P1
    r2k = arb(r2)**k0
    return (S + 2*T)/r2k, low, T, gm/r2k
if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if what in ('all', 'cover'):
        t0 = time.time(); npts, bad = coverage()
        print(f"Part 0 (coverage of P by D_k and conjugates, Lipschitz-margined grid in w): points {npts}, uncovered {bad}   [{time.time()-t0:.0f}s]", flush=True)
    if what in ('all', 'holo'):
        for (zc, r, R) in DISCS:
            t0 = time.time(); n = holomorphy(zc, R)
            print(f"Part 1: polydisc |zeta-{zc}|<={R}, |eps|<=1/4: no branch cut / zero met; cells verified {n}   [{time.time()-t0:.0f}s]", flush=True)
    if what in ('all', 'bound'):
        Mall = {}
        keys = [sys.argv[2]] if len(sys.argv) > 2 else list(XC)
        idx = [int(i) for i in sys.argv[3].split(',')] if len(sys.argv) > 3 else range(len(DISCS))
        CAP = float(os.environ.get('CAP', '1e13'))
        for key in keys:
            x0, r3, R3, N3 = XC[key]
            for (zc, r, R) in [DISCS[i] for i in idx]:
                t0 = time.time(); MAGSTAT['cells'] = 0
                B = crude_mag(zc, arb(R), REPS, x0, arb(R3), 128, 32, CAP)
                tB = time.time()-t0
                lB = math.log(float(B.upper().mid())*1e12)
                N1 = int(math.ceil(lB/math.log(R/r))); N2 = int(math.ceil(lB/math.log(5))); N3 = int(math.ceil(lB/math.log(R3/r3)))
                Mc, low, T, gm = fourier3(zc, r, RHOEPS, x0, r3, arb(R), REPS, arb(R3), B, N1, N2, N3, 4)
                Mall[(key, zc)] = Mc
                print(f"{key} |X-{x0}|<={r3}: disc |zeta-{zc}|<={r} (R={R}), |eps|<=1/20: B <= {B.upper().str(4)} [{tB:.0f}s, {MAGSTAT['cells']} cells];  N=({N1},{N2},{N3}): sup|theta/eps^4| <= {Mc.upper().str(5)};  grid max {gm.str(4)};  max|c_(.,k<4,.)| = {low.str(3)} (tail {T.upper().str(3)})   [{time.time()-t0:.0f}s]", flush=True)
            print(f"{key}: M_out <= {max(v.upper() for (k, z), v in Mall.items() if k == key).str(5)}", flush=True)
