# trK_tail.py -- Theorem K (thm:K, d = 7) for ALL t >= 60: the displacement term of thm:T at lambda = lambda(t) is
#  <= exp(-2e12), so |E| <= 0.0277800045 + exp(-2e12) < E* = 0.03128 for every t >= 60 (App. C, "The constant E*", Step T).
#  Inputs (stated in the paper, not recomputed here): ln delta(lambda) <= -0.215 lam^2/ln lam^2 (thm:R(3), lam^2 >= 1000);
#  the closed form delta_chi(lambda,7) of prop:Pd (admissible for c > 1e13 in thm:Rd(3), and for lam >= lambda_1(7));
#  S_zeta <= 0.072, S_chi <= 0.415; the Lipschitz bound Lip <= 1.0102 cosh(t(1/2+delta))(t+1)a^-2 (a >= 4.4) when
#  2 n_* delta + delta < 1e-3; Q_zeta, Q_chi of lem:T.  Everything below is ball arithmetic (python-flint / Arb).
#  Notation: y = t + ln7 + 4, lam^2 = y e^{t/2} (t >= 60, so lam^2 > 1040), u = ln lam^2, c = 2 pi lam^2, T' in [c-0.45, c].
import sys
from flint import arb, ctx
ctx.prec = 300
PI = arb.pi(); E = arb(1).exp(); LN7 = arb(7).log()
def P(s): print(s, flush=True)
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); P(f"  [{'ok' if cond else 'FAIL'}] {name}")
z32 = arb(1.5).zeta(); betaM = arb('3.5')*E - arb(1.5); kap0 = (2*z32).log() + arb(1)/9; mu = (15/PI**2).log()
e7 = arb('146.02'); tiny = arb('1e-13')
t0 = arb(60); y0 = t0 + LN7 + 4; lam20 = y0*(t0/2).exp(); u0 = lam20.log()
P("trK_tail.py: Theorem K, displacement term for all t >= 60")
P(f"t = 60: y = {y0.str(8)}, lam^2 = {lam20.str(8)}, u0 = ln lam^2 = {u0.str(8)}")
chk("u0 >= 34.188", u0 > arb('34.188'))
# ---- 1. delta_chi(lambda,7) closed form:  ln(7(c+14)/2pi) = ln(7 lam^2 + 49/pi) <= u + ln7 + 1e-13
P("1. closed form of prop:Pd for d = 7")
chk("49/pi / (7 lam^2) <= 1e-13 at t = 60 (and it decreases)", (49/PI)/(7*lam20) < tiny)
K1 = kap0 + betaM*(LN7 + tiny) + mu                                 # Lambda_7 + mu <= betaM u + K1
P(f"   Lambda_7 + mu <= beta_M u + K1, beta_M = {betaM.str(8)}, K1 = {K1.str(8)}")
chk("Lambda_7 + mu <= 8.54 u for u >= u0 (beta_M + K1/u0 <= 8.54)", betaM + K1/u0 < arb('8.54'))
# N = lam^2 + e_7 - 6 Lambda - 7 mu >= e^u - 6 betaM u - (6 kap0 + 6 betaM (ln7 + 1e-13) + 7 mu) >= (1 - 1e-10) e^u :
K2 = 6*kap0 + 6*betaM*(LN7 + tiny) + 7*mu
chk("N >= (1-1e-10) e^u for u >= u0: 1e-10 e^u0 >= 6 beta_M u0 + K2 (and d/du: 1e-10 e^u >= 6 beta_M)", arb('1e-10')*lam20 >= 6*betaM*u0 + K2 and arb('1e-10')*lam20 >= 6*betaM)
# ln delta_chi <= ln2 - (1-1e-10) e^u/(8.54 u) <= -0.1 e^u/u   iff  ((1-1e-10)/8.54 - 0.1) e^u/u >= ln 2 (increasing in u)
q = (1 - arb('1e-10'))/arb('8.54') - arb('0.1')
chk("ln delta_chi(lambda(t),7) <= -0.1 e^u/u for u >= u0", q*lam20/u0 >= arb(2).log())
chk("ln delta(lambda(t)) <= -0.215 e^u/u <= -0.1 e^u/u (thm:R(3), lam^2 >= 1000)", lam20 > 1000)
# ---- 1b. the closed form of thm:R(3) for c >= 1e12 (proof of thm:R(3)): r1 = 2, rho2 = 9.51, k = 7, r = 3/2,
#  input ln M <= 9.01 ln c - 12.95 (third majorant, c >= 1e12); u = ln lam^2 >= ub := ln(1e12/2pi), ln c = u + ln 2pi
P("1b. thm:R(3) closed form for c >= 1e12 (input: ln M <= 9.01 ln c - 12.95)")
ub = (arb(10)**12/(2*PI)).log(); L2P = (2*PI).log()
lnm10 = (PI**2/15).log() + arb(101).log()/2
chk("u >= 25.79 for c >= 1e12", ub > arb('25.79'))
chk("ln m(10) = ln(pi^2/15) + ln(101)/2 >= 1.888", lnm10 > arb('1.888'))
chk("ln(rho2/(r+r1)) = ln(9.51/3.5) >= 0.9995", (arb('9.51')/arb('3.5')).log() > arb('0.9995'))
# nbar <= (9.01 (u + ln 2pi) - 12.95 - 1.888)/0.9995 <= 9.015 u + 1.72 <= 9.082 u   (linear in u; check slope, intercept, and at ub)
nbar_up = lambda u: (arb('9.01')*(u + L2P) - arb('12.95') - arb('1.888'))/arb('0.9995')
chk("nbar <= 9.015 u + 1.72 for u >= 25.79 (true at ub; slope 9.01/0.9995 <= 9.015)", nbar_up(ub) < arb('9.015')*ub + arb('1.72') and arb('9.01')/arb('0.9995') < arb('9.015'))
chk("9.015 u + 1.72 <= 9.082 u for u >= 25.79", arb('0.067')*arb('25.79') > arb('1.72'))
# -N >= pi Theta(1/2) e^u - 2u - 1.5 - ln(c+1) - 6 ln M + 7 ln m(10) >= 2.15 e^u ; ln(c+1) <= u + ln 2pi + 1e-12
Th = arb(3).sqrt() - PI/3
def minusN_minus(u): return (PI*Th - arb('2.15'))*u.exp() - 2*u - arb('1.5') - (u + L2P + arb('1e-12')) - 6*(arb('9.01')*(u + L2P) - arb('12.95')) + 7*lnm10
chk("-N - 2.15 e^u >= 0 at u = ub (and its u-derivative (pi Theta(1/2) - 2.15) e^u - 57.06... > 0)", minusN_minus(ub) > 0 and (PI*Th - arb('2.15'))*ub.exp() > 3 + 6*arb('9.01'))
chk("ln 2 - 2.15 e^u/(9.082 u) <= -0.215 e^u/u for u >= 25.79 ((2.15/9.082 - 0.215) e^u/u >= ln 2, increasing)", (arb('2.15')/arb('9.082') - arb('0.215'))*ub.exp()/ub > arb(2).log())
lnd12 = arb(2).log() - arb('2.15')*ub.exp()/(arb('9.082')*ub)
P(f"   at c = 1e12: ln delta <= ln 2 - 2.15 e^u/(9.082 u) = {lnd12.str(8)}")
chk("ln delta <= -1.46e9 for all c >= 1e12 (e^u/u increasing)", lnd12 < arb('-1.46e9'))
lnDhat0 = -arb('0.1')*lam20/u0
P(f"   so delta, delta_chi <= dhat := exp(-0.1 e^u/u); at t = 60: ln dhat = {lnDhat0.str(8)}")
chk("ln dhat <= -2e12 at t = 60 (e^u/u increasing for u > 1)", lnDhat0 < arb('-2e12'))
# ---- 2. n_* bounds.  L := ln(7(c+3)) <= u + ln(14 pi) + 1e-13, L >= ln(14 pi) + u0
P("2. counting bounds")
L0 = (14*PI).log() + u0
chk("L >= 37.9 at t = 60", L0 > arb('37.9'))
chk("ln(7(c+3)) - ln(14 pi lam^2) <= 1e-13", (1 + 3/(2*PI*lam20)).log() < tiny)
chk("L <= u + 3.79 (ln 14pi + 1e-13 <= 3.79), hence L <= 1.111 u for u >= u0", (14*PI).log() + tiny < arb('3.79') and (u0 + arb('3.79'))/u0 < arb('1.111'))
Lb = arb('37.9')
# Q_zeta(T'+1) <= 0.137 ln(c+1) + 0.443 ln ln(c+1) + 9.4925 <= L  (ln(c+1) <= L; L - 0.137L - 0.443 ln L - 9.4925 increasing for L >= 1)
chk("Q_zeta(T'+1) <= L for L >= 37.9", Lb - arb('0.137')*Lb - arb('0.443')*Lb.log() - arb('9.4925') > 0)
# Q_chi(T'+1,7) = 0.317 ln(7(T'+3)) + 2 ln(1 + ln(7(T'+3))) + 6.9 <= 0.317 L + 2 ln(1+L) + 6.9 <= L
chk("Q_chi(T'+1,7) <= L for L >= 37.9 (and the difference is increasing: 0.683 > 2/(1+L))", Lb*arb('0.683') - 2*(1 + Lb).log() - arb('6.9') > 0)
# theta's: theta_zeta = delta ln((T'+1)/2pi)/pi, theta_chi = 2 delta ln(7T'/2pi)/pi (lem:Mpartner) or 4 delta L_7/pi ((P_d)); all <= 4 dhat L/pi
P("   theta_zeta, theta_chi <= 4 dhat L / pi <= 4 dhat (1.111 u)/pi, and dhat u <= exp(-0.1 e^u/u + ln u) < 1e-9")
chk("4*1.111/pi * u0 * dhat(t=60) < 1e-9 (decreasing in u)", 4*arb('1.111')/PI*u0*lnDhat0.exp() < arb('1e-9'))
# n_{*,zeta} <= 2 L/(1-1e-9), n_{*,chi} <= max(2L, 2L + 10L/pi)/(1-1e-9) <= 5.2 L  (both definitions of n_{*,chi})
nh = (2 + 10/PI)/(1 - arb('1e-9'))
chk("n_{*,zeta}, n_{*,chi} (lem:Mpartner and (P_d) definitions) <= 5.2 L", nh < arb('5.2'))
chk("2 n_* dhat + dhat < 1e-3 (Lipschitz bound of App. C applicable)", (2*arb('5.2')*arb('1.111')*u0 + 1)*lnDhat0.exp() < arb('1e-3'))
# ---- 3. displacement: A = B = 4*1.0102 (delta n_zeta S_zeta + delta_chi n_chi S_chi) <= 4*1.0102*5.2*(0.072+0.415) L dhat
CA = 4*arb('1.0102')*arb('5.2')*(arb('0.072') + arb('0.415'))
P(f"3. A = B <= {CA.str(6)} L dhat <= 10.3 L dhat")
chk("4*1.0102*5.2*0.487 <= 10.3", CA < arb('10.3'))
# Disp <= cosh(t(1/2+dhat)) (t+1) A <= e^{0.51 t} (t+1) 10.3 L dhat,  t <= 2u, t + 1 <= 2u + 1 <= u^2 (u >= 3), L <= 1.111 u
# ln Disp <= 1.02 u + 2 ln u + ln(10.3*1.111) + ln u - 0.1 e^u/u =: -g(u)
def g(u): return arb('0.1')*u.exp()/u - arb('1.02')*u - 3*u.log() - (arb('10.3')*arb('1.111')).log()
chk("g(u0) >= 2e12", g(u0) > arb('2e12'))
# g'(u) = 0.1 e^u (u-1)/u^2 - 1.02 - 3/u > 0 for u >= u0 (first term increasing)
chk("g'(u) > 0 for u >= u0", arb('0.1')*u0.exp()*(u0 - 1)/u0**2 - arb('1.02') - 3/u0 > 0)
P("   hence Disp(t) <= exp(-2e12) for all t >= 60")
# ---- 4. direct evaluation of the unsimplified chain at sample t (log domain)
P("4. direct evaluation (closed forms, actual Q_zeta, Q_chi, n_*):")
S = arb('0.072') + arb('0.415')
for tt in ('60', '100', '1000', '1e6', '1e9', '1e12', '1e30'):      # all t >= 60 are covered by part 3; these are spot checks
    t = arb(tt); y = t + LN7 + 4; u = y.log() + t/2; c = 2*PI*u.exp()     # c as a ball (huge exponents are fine in Arb)
    lnc = (2*PI).log() + u
    Lam = kap0 + betaM*(LN7 + u + (1 + 7/(PI*u.exp())).log())              # ln(7(c+14)/2pi) = ln7 + u + ln(1 + 7/(pi lam^2))
    N = u.exp() + e7 - 6*Lam - 7*mu
    lndchi = arb(2).log() - N/(Lam + mu); lndz = -arb('0.215')*u.exp()/u
    Lc = LN7 + lnc + (1 + 3/c).log()
    Qz = arb('0.137')*Lc + arb('0.443')*Lc.log() + arb('9.4925'); Qc = arb('0.317')*Lc + 2*(1 + Lc).log() + arb('6.9')
    n_z = 2*Qz/(1 - arb('1e-9')); n_c = (2*Qc + 10*Lc/PI)/(1 - arb('1e-9'))
    # ln A <= ln(4*1.0102) + ln(n_z S_z e^{lndz} + n_c S_c e^{lndchi}) <= ln(4*1.0102) + ln(max(n_z, n_c) * S) + max(lndz, lndchi)
    nmax = max(n_c.upper(), n_z.upper(), key=lambda a: a.mid())
    lndmax = max(lndz.upper(), lndchi.upper(), key=lambda a: a.mid())        # exact upper end points (Arb .upper())
    lnAup = (4*arb('1.0102')*nmax*S).log() + lndmax
    lnDisp = t*(arb(1)/2 + arb('1e-9')) + (t + 1).log() + lnAup                  # cosh(x) <= e^x, delta-bar < 1e-9
    P(f"   t = {tt:>6s}: ln lam^2 = {u.str(6)}, ln delta_chi <= {lndchi.upper().str(6)}, ln delta <= {lndz.upper().str(6)}, "
      f"n_* <= {nmax.str(6)}, ln Disp <= {lnDisp.upper().str(6)}")
    chk(f"t = {tt}: ln Disp <= -2e12", lnDisp.upper() < arb('-2e12'))
# ---- 5. total for t >= 60
P("5. E* for t >= 60")
eta = arb('0.45')/(2*PI*y0*(t0/2).exp())
gt = (y0 + 2*y0.log() - 2)/(4*PI**2*y0)
Et = (1 + (-t0).exp())*gt/(1 - eta) + 2*t0*(-t0/2).exp()/(2*PI*y0*(1 - eta))**2
P(f"   E_tail(60) <= {Et.str(12)} (decreasing for t >= 60, App. C), limit 1/(4 pi^2) = {(1/(4*PI**2)).str(8)}")
chk("E_tail(60) <= 0.0277800045", Et < arb('0.0277800045'))
chk("E_tail + Disp <= 0.0277800045 + exp(-2e12) < 0.03128 = E*", arb('0.0277800045') + arb('-2e12').exp() < arb('0.03128'))
assert ok
P("trK_tail.py: all checks passed")
