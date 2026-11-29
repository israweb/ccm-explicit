# p7_check: partner operator F^(7) for L(s,chi_7)

Scripts: p7_lib.py (class P7: odd prolate mode, kernel from dh_odd.py with modulus 7), p7_zeros.py, p7_arg.py, p7_rem.py. Logs p7_z_*.log, p7_arg_*.log; zeros p7_Fzeros_{13,30,65}.json.

## Construction
Phi(z)=N^{s/2} sum_{n<=N} chi_7(n) n^{-s} int_{n/N}^1 g(y) y^{s-1} dy, s=1/2+iz, F=(Phi(z)+Phi(-z))/2 (real on R).
g = lowest odd prolate (finite sine transform), c=2*pi*N/7, edge=2c=4*pi*N/7, X^2=N.
Derivation of the 7-modulus: sum_r chi(r) sin(2 pi k r/7) = sqrt7*chi(k) (tau=i sqrt7), so dual coefficients are sqrt7*chi(k), sine kernel; same as DH with 5->7.
W is not exposed separately (W*Xi implicit in the Mellin side).

## Task 1: real zeros below 0.98*edge vs zeros of L(1/2+it,chi_7)
| N | c | edge | F zeros | L zeros | max dev (all) | dev <0.5 edge | <0.7 | <0.8 | <0.9 |
|---|---|---|---|---|---|---|---|---|---|
| 13 | 11.67 | 23.34 | 8 | 8 | 0.203 | 3e-4 | 1.0e-2 | 2.3e-2 | 8.9e-2 |
| 30 | 26.93 | 53.86 | 24 | 26 | 0.109 (first 24) | 6.6e-7 | 9.6e-5 | 6.6e-3 | 6.8e-2 |
| 65 | 58.34 | 116.69 | 70 | 70 | 0.380 | 6.4e-11 | 9.9e-7 | 1.5e-4 | 1.3e-2 |
Behaviour: zeros match with accuracy improving rapidly with N, degrade near edge (drift positive, growing to 0.1-0.4 at 0.95-0.98 edge), same edge distortion as zeta/DH.
Count mismatch: N=13, 65 none; N=30: F has 24 vs 26, the close pair 50.983/51.297 (gap 0.31, at 0.95 edge) is lost in the edge zone; F's last zeros 47.367, 49.345 are already shifted (L: 47.299, 49.236). The N=65 "0.38" max dev is the last zero (113.776 vs 113.396). No spurious zeros, no zero at t=0 beyond the line (Z(0)!=0 respected).

## Task 2: argument principle, boxes [a,b]x[-1,1] along [0.2, 0.9*edge] (boxes cut at midpoints between zeros)
N=13: winding 7 = 7 real zeros. N=30: 12+11=23 = 23 real. N=65: 63 = 63 real (boxes of 12 zeros; step 0.2, max phase step 0.56 < pi).
=> NO complex eigenvalues with |Im z|<=1 on [0,0.9 edge] for N=13,30,65 (consistent with GRH numerically for chi_7). Caveat: windings count with multiplicity, accuracy of phase step only checked via maxstep.

## Task 3: remainder
Since Xi(gamma)=0 at true L zeros, F(gamma)=R(gamma) exactly (W finite). Absolute |F(gamma)| (p7_rem.py):
- N=13 (c=11.67): 2.6e-6 at gamma=6.85 and 11.16 (flat in gamma).
- N=30 (c=26.93): (0.65-3.4)e-12 at gamma=6.8..29.2 (flat in gamma, while WXi amplitude falls from 4e-2 to 7e-8).
- N=65: |F(gamma)| tracks only the double-precision error of the stored gammas (shift ~1e-14, gamma known to ~1e-14): R below the noise floor ~1e-16*amplitude; not measurable without refined zeros.
Fit N=13->30: R ratio 8.5e-7 vs e^{-dc}=2.2e-7, so R ~ c^p e^{-c} with p ~ 1.6 (two points, W-normalisation unknown). Reference values: c^{3/4}e^{-c}: 5.4e-5 / 2.4e-11; c^{9/4}e^{-c}: 2.2e-3 / 3.3e-9. Observed R/(c^{3/4}e^{-c}) = 0.048, 0.092; R/(c^{9/4}e^{-c}) = 1.2e-3, 6.7e-4. Two points cannot discriminate 3/4 from 9/4 (p=1.6 lies between); exponential e^{-c} order CONFIRMED, polynomial prefactor INCONCLUSIVE (claimed 3/4 not contradicted, ratio drifts up by 2 over c 11.7->26.9).
Zero-position error (dev below 0.5 edge): 3e-4, 6.6e-7, 6.4e-11 for N=13,30,65: ~exp(-c*0.5)-like decay, consistent with remainder at fixed relative heights.
Next step if wanted: refine L zeros to 40 digits (flint Newton) to measure R at N=65, 100.
