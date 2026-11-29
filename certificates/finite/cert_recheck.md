# Recheck of interval certificates, lambda^2 = 62, 63 (control 13)

Script: cert2_v6.py (logs nsub_rig_62.log, nsub_rig_63.log, run with NSUB=1 BRIEF=1; paper §4.8 Thm 18).

## Cause of "0.0e+00"
Printing only, not radius loss. In cert2_v6.py `fl = lambda a: float(mp.mpf(a.mid().str(25, radius=False)))`
(i) converts to a Python double, so any value < ~1e-308 prints exactly 0.0 (underflow), and (ii) uses .mid() only,
so the radius is never printed. The certified quantities themselves (e0, e4, B, rad of Cb) are arb balls computed
with radius propagated (arb arithmetic; M_ = .mid() is used ONLY on iterates of the inverse iteration, which is sound
because the final eigenvector error is bounded a posteriori by Davis-Kahan from the residual r2, itself computed in arb).
Not a precision problem: 3200 bits ~ 960 digits. Caveat: exact env of the original 62/63 runs (ITS/MEXTRA) is not recorded;
with the Legendre-term count of the logs (564/572 -> MEXTRA=370/375) my rerun gives 1e-259..1e-283, which does not underflow
a double, so the original 0.0 was either a larger ITS or another script version; either way printed 0.0 is a display artifact
and the logs' value is not usable as a bound. (Do not trust "0.0": cite the bounds below.)
Also note: with the default MEXTRA=90 (Ml=284) the certificate FAILS for 62/63 (not all real/simple), so Ml must match the logs.

## True rigorous bounds (cert2_recheck.py = cert2_v6.py + extra print of arb upper bounds via mpf; no float conversion)
| lam^2 | MEXTRA (Ml) | e0 | e4 | B | max rad(normalized coeff balls) | all N real, simple, positive | zeta zeros / certified |
|---|---|---|---|---|---|---|---|
| 13 (control, N_sub=60) | 90 (130) | 1.9e-127 | 4.7e-123 | 1.8e-121 | 6.6e-121 | True | 51/51 |
| 62 (N=495) | 370 (564) | 1.3e-261 | 2.7e-283 | 1.8e-259 | 6.6e-259 | True | 455/455 |
| 63 (N=505) | 375 (572) | 2.2e-263 | 2.2e-266 | 3.0e-261 | 1.1e-260 | True | 464/464 |
Verdict: certificate holds for 62 and 63 (and control 13); radii are nonzero but tiny, and the "all real, simple" test
used the ball coefficients Cb (radius B included), so it was rigorous. Recommend the paper replace "0.0" by these bounds.
Logs: recheck_13.log, recheck2_62.log, recheck2_63.log (recheck_62/63.log = failed default-MEXTRA runs, kept for the record).

## Commands
cd /home/claude/rh
NSUB=1 BRIEF=1 python3 cert2_recheck.py 13
MEXTRA=370 NSUB=1 BRIEF=1 python3 cert2_recheck.py 62
MEXTRA=375 NSUB=1 BRIEF=1 python3 cert2_recheck.py 63
(cert2_recheck.py differs from cert2_v6.py only by two added print lines after `rad = ...`.)
