# Davenport-Heilbronn analogue of F_lambda (dh_check)

Scripts: dh_lib.py (DH f, Lambda, critical-line zeros), dh_fe.py (FE check), dh_flam.py (literal version), dh_odd.py (faithful version), dh_count.py / dh_count2.py (zero counts), dh_arg.py (argument principle).

## 0. How T arises (derived from flam2.py)
With g(y)=sum a_j y^{2j} on [0,1] (g=0 beyond) and s=1/2+iz:
  Phi(z) = lam^s * int_{lam^-2}^{1} v^{s-1} sum_{n>=1} g(nv) dv = lam^s sum_{n<=M} n^{-s} int_{n/lam^2}^1 g(y) y^{s-1} dy
  = lam^{iz} Z_M Mh - lam^{-iz} T,  T = lam^{-1/2} sum_n int_0^1 g(n x/lam^2) x^{s-1} dx  (so S_j = sum n^{2j}).
Zeta case: Mellin of the full sum is zeta(s)*G(s); the cut tail v<lam^-2 is handled by Poisson, and because g is a prolate eigenfunction
of the finite cosine transform (c=2 pi lam^2) the dual tail is negligible, giving F = W*Xi + R.
The twisted sum with a(n) replaced in Z_M and S_j (literal recipe) is the DH analogue of the *Mellin side only*.

## 1. Poisson dual for DH (derived, checked numerically)
a(n) is ODD mod 5 (a(-n)=-a(n)); f(s)=sum a(n)n^-s. Numerics (dh_fe.py): Lambda(s)=(pi/5)^{-(s+1)/2} Gamma((s+1)/2) f(s) satisfies Lambda(s)=Lambda(1-s), root number +1 (ratio 1 to 1e-26).
For g supported on [0,1]: sum_{n>=1} a(n) g(nv) = (2/(5v)) sum_{k>=1} A_k g_s(k/(5v)),  g_s(w)=int_0^1 g(x) sin(2 pi x w) dx,
A_k = sum_r a(r) sin(2 pi k r/5) = sqrt5 * a(k) EXACTLY (checked, k=1..5, 1e-15): the dual coefficients are sqrt5*a(k) with sine (not cosine) kernel,
so the dual side carries Gamma((s+1)/2) and conductor 5.
Consequently the faithful analogue needs: (i) ODD prolate g(y)=sum a_j y^{2j+1} (eigenfunction of the finite SINE transform; odd Legendre indices in the same
Jacobi matrix, k=1,3,5,...), (ii) c = 2 pi N/5 (scale Lambda=N/5, not N), (iii) cut v0 = 1/N, n<=N, (iv) weight X^s with X^2 = N (derived from
requiring term2/term1 independent of s using Gamma duplication/reflection: condition X^2 = 5*Lambda = N).
Phi(z) = N^{s/2} sum_{n<=N} a(n) n^{-s} int_{n/N}^1 g(y) y^{s-1} dy ; F=(Phi(z)+Phi(-z))/2 (real on R, verified Im ~ 1e-400). Edge = 2c = 4 pi N/5.

## 2. Results
(a) LITERAL recipe (flam2 with a(n), even prolate, lam^2=13; dh_flam.py/dh_count.py): FAILS. 63 real zeros below 0.98*edge (X=160.1), evenly spaced 2.45=2pi/ln13
    (0.77, 9.98, 12.19, ...), vs 95 DH critical-line zeros below X; max discrepancy 42. (Control twist=False reproduces FL2 exactly.) Reason: wrong parity/Gamma factor/conductor,
    so the dual tail does not cancel and only the oscillatory lam^{+-iz} skeleton survives.
(b) FAITHFUL (odd prolate, N=lam^2=13, c=16.34, edge 32.67, X=32.02): 11 real zeros vs 12 DH line zeros (5.094,8.940,12.134,14.404,17.130,19.309 match to 1e-3; drift to 0.24 near edge).
    N=65 (c=81.68, edge 163.36, X=160.10, prec 3700 bits, 103 s): 94 real zeros of F vs 95 DH line zeros below X. Agreement 1e-3 up to t~140, then drift
    (+0.002 at 145.7, +0.023 at 152.9, +0.094 at 158.1); the 95th (160.041) is lost in the edge zone (F has 159.628 vs line 159.399 -- edge distortion). Zero gaps at 83.1->87.6
    and 112.4->116.7 are reproduced: NO real zero of F near 85.70 or 114.16 (the line has none there either).
(c) Complex zeros (argument principle in box +-0.2 around z = t -+ i(sigma-1/2), N=65): winding number 1 in each of the 4 boxes; Newton roots
    z = 85.6993485 -+ 0.3085172 i (target sigma-1/2=0.308517; dist 5e-7, |F|~1e-37) and z = 114.1633427 -+ 0.1508300 i (target 0.15083; dist 3e-7, |F|~4e-44).
    Whole strip t in [80,120], |Im z|<0.5: winding 28 = 24 real + 4 complex (exactly the two off-line DH quadruples). So F^DH has complex "eigenvalues" located at the known off-line DH zeros to 6 digits.
## 3. Where reality fails
Everything that makes F_lam real-zeroed in the zeta case is analytic structure: Mellin/Poisson/FE (F=W*Xi+R with prolate self-duality). All of that is present for DH (the construction reproduces
f(s) zeros on and OFF the line with equal accuracy, so the "Hamiltonian" machinery is faithful and does not by itself force reality). The missing ingredient is purely arithmetic: DH f has no Euler product
(a is a sum of two characters chi, chibar with a(n) not multiplicative), so the positivity / explicit-formula argument that restricts the trace functional by prime-power coefficients
(Lambda(n) >= 0 pattern; sum over zeros of cos(gamma t)/(1/4+gamma^2) = primes side) has no analogue: the "primes side" for DH is sum of a(n)-twisted terms with no sign control; the dual sum has
coefficients sqrt5*a(k) which are not nonnegative on prime powers. Hence F^DH's non-real zeros are allowed and occur. Any proof of reality for the zeta F must use the Euler product (positivity of Lambda(n)/ von Mangoldt terms),
not just FE + Poisson + prolate self-duality. Limitations: N=65 only; sample of one height range; edge zone (t>~145) distorted as for zeta; mode=lowest odd prolate only; sign/phase conventions checked only through numerics, not rigorous (no interval certification).
