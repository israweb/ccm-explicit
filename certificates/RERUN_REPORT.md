# Re-run report (round 2 of the referee process)

Every row of `tools/full.tsv` was executed again with `tools/rerun_one.sh` (private copy of `build/`, `tools/runcheck.py` comparison with the stored log). Rows are listed with the measured wall-clock time on a 2-core, 7 GB machine (up to 4 jobs in parallel, so times are inflated by up to a factor 2 compared with a single job) and the comparison mode (see `tools/runcheck.py`). "match" = comparison passed; "MISMATCH" = it did not (explained in the notes). Rows that were added in this round (scripts cited by the paper that had no row) are included.

## Findings of the re-run

* The `~` (reconstructed) commands of the first package were wrong in several places; the exact commands are now fixed in `tools/full.tsv` and the `~` marks are gone. Corrections: `g2_Mstar.py 64 96 224` (grid of the stored log; the default grid is coarser and gives only different cell counts and slightly weaker, still valid, constants), `g2_amp.py 3` (the stored log has J=3; the default J=4 was killed for memory; the default in the script is now 3, the run takes 2.5 min), `j0_lam.py 200 144`, `thm_ghat.py 5 8 13`, `thm_quasi.py 3 5 8`, `rou_passemble.py 3 7 11 19 23 1000003`.
* `fin31 ... fin63`: the stored logs were produced with `MEXTRA` = 230 (lam^2 31-37), 260 (38-45), 300 (46-51), 320 (52-53), 330 (54-55), 340 (56-57), 350 (58-59), 360 (60-61), 370 (62), 375 (63) (recovered from the "Legendre terms" count of every log; compare `certificates/finite/cert_recheck.md`). With the default `MEXTRA=90` the certificate for lam^2=63 FAILS (not all eigenvalues real and simple), i.e. the parameter is essential; the manifest commands now carry it.
* Stored logs that were not complete runs: `j0_lam.log` (crashed run ending in an AssertionError; replaced by the complete output of the re-run, first 25 lines identical), `cov_run_A0.out`/`A4.out` (stop at c <= 1e12, the rest is Lemma T; the re-run reproduces them as a prefix and continues to 1.59e19), `g2_outer_bound*.log` (split over several logs), `r12_const_O.out` (a failed run: traceback `refinement failed`; no certificate depends on it, row dropped).
* `sew_zrefine.log` was stale (V=0.2049); the re-run and `rev_rou_lowK.log` give V=0.2047 (K=53.71), the paper states 0.204. Stored log regenerated.
* Coordinator change A_4 = 2728.2 (was 2728, rounded the wrong way; certified value 2728.109): `src/rou/rev_KB_arb.py` and `src/sew/sew_zassemble.py` updated, `certificates/rou/rev_KB_arb.log` regenerated: K(100) <= 59.486131 (was 59.483951), K_R(100) <= 106.635054 (was 106.631145). `grep` over `src/` finds no other hard-coded 2728 or 59.48/106.63. Rows `remK`, `sew_zassemble`, `l4cert`, `l4ver`, `hlam` were re-run after the change. `sew_zassemble` output is byte-identical to the stored log (the pole part only enters through ratios of order 1e-114 and smaller); note that its first box [44.4,46.62] has V = -2.447 < 0 by itself (this box is covered by the refined box [45.6,46.62] of `sew_zrefine`/`rev_rou_lowK`, V = 0.2047 > 0); all other boxes have V >= 1.58 > 0 and all other margins are positive.

## Table
| row | result | runtime | mode | comparison | notes |
|---|---|---|---|---|---|
| `chi_bound` | match | 6 s | exact | identical |  |
| `chi_num` | match | 2 s | exact | identical |  |
| `covA0` | match | 87.1 min | superset | ok (output = stored log + extra lines) | stored log (123 lines) is a prefix of the fresh output: it stops at c<=1.0e12 (the range c>=1e12 is closed by Lemma T, cov_tail); the fresh run continues to lam^2=1.59e19 (151 lines, ends with '# done'), all 'fails []', E<=1.3e-14 there. Table values identical. |
| `covA4` | match | 97.2 min | superset | ok (output = stored log + extra lines) | same as covA0: stored log is a prefix (stops at c<=1e12), fresh run continues to 1.59e19 with all fails []. |
| `covB0` | match | 87 s | exact | identical |  |
| `cov_outer_consts035` | match | 11 s | file | identical (written file) |  |
| `cov_outer_consts05` | match | 9 s | file | identical (written file) |  |
| `cov_tail` | match | 1 s | file | identical (written file) |  |
| `covsum` | match | 0 s | golden | identical |  |
| `dhcount` | match | 6 s | contains | ok |  |
| `fin13` | match | 7 s | exact | identical |  |
| `fin31_33` | match | 203 s | nsublog | 3 lam2 values, identical (N, verdict) | first attempts with the default MEXTRA=90 (not the value of the stored runs): fin31_33, fin34_37, fin46_48 matched, fin63 FAILED (not all eigenvalues real/simple; same effect as documented in certificates/finite/cert_recheck.md). The stored logs were produced with MEXTRA=230 (lam^2 31-37), 260 (38-45), 300 (46-51), 320 (52-53), 330 (54-55), 340 (56-57), 350 (58-59), 360 (60-61), 370 (62), 375 (63) (recovered from the 'Legendre terms' count of each log); the manifest commands now set it. Rows below are the re-runs with that MEXTRA. |
| `fin34_37` | match | 511 s | nsublog | 4 lam2 values, identical (N, verdict) |  |
| `fin38_41` | match | 12.4 min | nsublog | 4 lam2 values, identical (N, verdict) |  |
| `fin42_45` | match | 15.6 min | nsublog | 4 lam2 values, identical (N, verdict) |  |
| `fin46_48` | match | 12.2 min | nsublog | 3 lam2 values, identical (N, verdict) |  |
| `fin49_51` | match | 23.2 min | nsublog | 3 lam2 values, identical (N, verdict) |  |
| `fin52_53` | match | 11.4 min | nsublog | 2 lam2 values, identical (N, verdict) |  |
| `fin54_55` | match | 11.8 min | nsublog | 2 lam2 values, identical (N, verdict) |  |
| `fin56_57` | match | 17.0 min | nsublog | 2 lam2 values, identical (N, verdict) |  |
| `fin58_59` | match | 23.4 min | nsublog | 2 lam2 values, identical (N, verdict) |  |
| `fin60_61` | match | 17.3 min | nsublog | 2 lam2 values, identical (N, verdict) |  |
| `fin62` | match | 28.3 min | nsublog | 1 lam2 values, identical (N, verdict) |  |
| `fin63` | match | 30.4 min | nsublog | 1 lam2 values, identical (N, verdict) |  |
| `finrig` | match | 59 s | nsubrig | lam2 checked=14 bad=[] |  |
| `finrig17` | match | 16.6 min | nsubrig | lam2 checked=14 bad=[] |  |
| `g2_Mstar` | match | 143 s | exact | identical |  |
| `g2_amp` | match | 146 s | exact | identical |  |
| `g2_ampbound` | match | 5 s | exact | identical |  |
| `g2_junction` | match | 388 s | exact | identical |  |
| `g2_outer_bound` | match | 112.3 min | superset | ok (output = stored log + extra lines) | combined stored logs g2_outer_bound{,_n4b,_n4c,_n0b}.log all reproduced (Parts 0,1; M_out(4)<=168.23, M_out(0)<=7.5929). The 3 stored lines of g2_outer_bound_n4.log / _n0.log (first discs) come from an earlier run with a smaller crude bound (B~1e6) and differ in the last digits (e.g. 0.68452 vs 0.68445); superseded, not used for M_out. |
| `g2_outer_sym` | match | 174 s | exact | identical |  |
| `g3_const` | match | 12 s | exact | identical |  |
| `g3_dft` | match | 2 s | exact | identical |  |
| `g3_final` | match | 10 s | exact | identical |  |
| `g3_quasi` | match | 9 s | exact | identical |  |
| `gapc` | match | 7 s | file | identical (written file) |  |
| `hlam` | match | 5 s | exact | identical |  |
| `j0_cmp` | match | 0 s | exact | identical |  |
| `j0_g3` | match | 33 s | exact | identical |  |
| `j0_kd` | match | 24 s | exact | identical |  |
| `j0_lam` | match | 30.7 min | exact | identical | stored log was a CRASHED run (ended with an AssertionError traceback in evalmaj after 25 lines, grid 128x64); the first 25 lines coincide with the re-run (grid 200x144 gives T<=1.83e-11, as stored), the re-run completes (46 lines, all R0=6,8 rows to c=1e15). Stored log replaced by the complete output of the re-run. |
| `j0_symb` | match | 2 s | exact | identical |  |
| `l34c` | match | 262 s | exact | identical |  |
| `l4_thmB` | match | 0 s | exact | identical |  |
| `l4cert` | match | 0 s | subset | ok |  |
| `l4ver` | match | 6 s | subset | ok |  |
| `mid_Mbound` | match | 63 s | exact | identical |  |
| `mid_formal` | match | 1 s | exact | identical |  |
| `mid_match` | match | 8 s | exact | identical |  |
| `p7_arg13` | match | 1 s | contains | ok |  |
| `p7_arg30` | match | 4 s | contains | ok |  |
| `p7_arg65` | match | 41 s | contains | ok |  |
| `partV` | match | 0 s | exact | identical |  |
| `pdGen` | match | 134 s | exact | identical |  |
| `pert3_10` | match | 163 s | superset | ok (output = stored log + extra lines) |  |
| `pert3_5` | match | 39 s | exact | identical |  |
| `pert3_7` | match | 83 s | superset | ok (output = stored log + extra lines) |  |
| `pg3_const` | match | 1 s | exact | identical |  |
| `pg3_dft` | match | 2 s | exact | identical |  |
| `pg3_final` | match | 1 s | exact | identical |  |
| `pg3_gap` | match | 11 s | exact | identical |  |
| `pg3_num` | match | 3 s | exact | identical |  |
| `pg3_quasi` | match | 13 s | exact | identical |  |
| `pg3const` | match | 1 s | exact | identical |  |
| `pg3gap` | match | 9 s | exact | identical |  |
| `pt1G` | match | 2 s | exact | identical |  |
| `pt1K` | match | 0 s | exact | identical |  |
| `pt1_G` | match | 3 s | exact | identical |  |
| `pt1_Kconst` | match | 0 s | exact | identical |  |
| `pt1_Mstar` | match | 11 s | exact | identical |  |
| `pt1_chi` | match | 4 s | exact | identical |  |
| `pt1_chi2` | match | 2 s | superset | ok (output = stored log + extra lines) |  |
| `pt1_mid` | match | 0 s | run | rc=0 |  |
| `pt1_outer_a` | match | 14.7 min | exact | identical |  |
| `pt1_outer_b` | match | 11.2 min | exact | identical |  |
| `pt2A1` | match | 17.5 min | superset | ok (output = stored log + extra lines) |  |
| `pt2A2` | match | 531 s | exact | identical |  |
| `pt2B` | match | 97 s | exact | identical |  |
| `pt2_const_G` | match | 0 s | file | identical (written file) |  |
| `pt2_const_J` | match | 78 s | file | identical (written file) |  |
| `pt2_const_M` | match | 6 s | file | identical (written file) |  |
| `pt2_const_O` | match | 9 s | file | identical (written file) |  |
| `pt2_const_P` | match | 15 s | file | identical (written file) |  |
| `pt2_mout` | match | 0 s | exact | identical |  |
| `pt2_tail` | match | 1 s | file | identical (written file) |  |
| `pt2_thmA` | match | 5 s | exact | identical |  |
| `pt2sum` | match | 0 s | golden | identical |  |
| `r12_const_J` | match | 260 s | file | identical (written file) |  |
| `r12_const_M` | match | 100.0 min | superset | ok (all 12 stored lines reproduced: n=4, rho=0.5, 0.6, 0.75; run stopped by hand in the rho=1.0 case, which is not in the stored log) | stored r12_const_M.log (n=4, rho=0.5,0.6,0.75; 12 lines) is reproduced line by line; the script's last case rho=1.0 (not in the stored log, not used) was still running after ~1.7 h under load and was stopped by hand; runtime shown is approximate. |
| `r12_const_M0` | match | 91 s | file | identical (written file) |  |
| `r12_const_P` | match | 344 s | file | identical (written file) |  |
| `r12_const_R` | match | 25 s | file | identical (written file) |  |
| `r12_run_n0` | match | 17.8 min | exact | identical |  |
| `r12_run_n4` | match | 14.1 min | exact | identical |  |
| `r12sum` | match | 0 s | golden | identical |  |
| `remK` | match | 0 s | exact | identical |  |
| `rev_mid_La` | match | 2 s | exact | identical |  |
| `rev_rou_box` | match | 1 s | exact | identical |  |
| `rev_rou_delta` | match | 78 s | exact | identical |  |
| `rev_rou_lowK` | match | 0 s | file | identical (written file) |  |
| `rouCartan` | match | 0 s | exact | identical |  |
| `rou_assemble` | match | 5 s | exact | identical |  |
| `rou_cartan` | match | 0 s | exact | identical |  |
| `rou_outer_A` | match | 69 s | file | identical (written file) | first attempt failed after 1 s: the script resumes from rou_outer_A.pkl (copied from the stored data) and wrote only '# done'; the manifest command now deletes the pkl/log first so that the run starts from scratch. |
| `rou_outer_T` | match | 1 s | file | identical (written file) |  |
| `rou_partner_A` | match | 64 s | file | identical (written file) |  |
| `rou_partner_T` | match | 2 s | file | identical (written file) |  |
| `rou_passemble` | match | 89 s | exact | identical |  |
| `rou_test_mult` | match | 1 s | run | rc=0 |  |
| `sew_A11` | match | 0 s | exact | identical |  |
| `sew_HI` | match | 1 s | exact | identical |  |
| `sew_partner_fin` | match | 40 s | file | identical (written file) |  |
| `sew_passemble` | match | 36 s | exact | identical |  |
| `sew_zassemble` | match | 0 s | exact | identical |  |
| `sew_zcr8` | match | 10 s | exact | identical |  |
| `sew_zrefine` | match | 2 s | file | identical (written file) | stored log was from an earlier K; the re-run gives V=0.2047 (= rev_rou_lowK.log, K=53.71; paper: 0.204); stored log regenerated. |
| `sub4_part2` | match | 1 s | exact | identical |  |
| `thm_Fquad` | match | 52 s | exact | identical |  |
| `thm_Rgrowth` | match | 1 s | exact | identical |  |
| `thm_WR` | match | 31 s | exact | identical |  |
| `thm_check0` | match | 34 s | exact | identical |  |
| `thm_ghat` | match | 80 s | exact | identical |  |
| `thm_hurwitz` | match | 18 s | exact | identical |  |
| `thm_jump` | match | 28 s | exact | identical |  |
| `thm_limit` | match | 4 s | exact | identical |  |
| `thm_poisson` | match | 32 s | exact | identical |  |
| `thm_poisson2` | match | 81 s | superset | ok (output = stored log + extra lines) |  |
| `thm_quasi` | match | 183 s | exact | identical | stored log has lam^2=3,5,8 only (the first run with default list 3,5,8,13 matched on these three and added lam^2=13 numbers): command now 'thm_quasi.py 3 5 8'. |
| `trEF` | match | 30 s | contains | ok |  |
| `trEstar` | match | 0 s | subset | ok |  |
| `trK_tail` | match | 0 s | exact | identical |  |
| `trReal7` | match | 1 s | exact | identical |  |
| `tr_cert2` | match | 11 s | exact | identical |  |
| `tr_cert_d` | match | 4 s | exact | identical |  |
| `tr_cert_delta` | match | 1 s | exact | identical |  |
| `tr_constants` | match | 384 s | exact | identical |  |
| `tr_constants2` | match | 148 s | exact | identical |  |
| `tr_constants3` | match | 86 s | exact | identical |  |
| `tr_realzero7` | match | 1 s | exact | identical |  |
| `trace1` | match | 22 s | exact | identical |  |
| `weil10` | match | 42 s | exact | identical |  |
| `weil13` | match | 364 s | exact | identical |  |
| `weil20` | match | 12.9 min | exact | identical |  |
| `weil5` | match | 2 s | exact | identical |  |
| `weil7` | match | 10 s | exact | identical |  |
| `wkb_B` | match | 103.6 min | run | rc=0 | mode 'run' (exit code only): sympy symbolic derivation, needs about 30 min alone and exceeded 2 h under 3-4 parallel jobs; re-run alone. |
