# Reproducibility package: interval certificates and numerical checks

This repository contains the scripts, stored logs and data behind the computer-assisted statements of the accompanying paper (`paper/main.pdf`, 63 pages; sources in `paper/`). Nothing here is a proof by itself: the paper states which inequalities are checked by machine, and this package lets you re-run them and compare the output with the logs that were produced when the paper was written.

Title, author and repository fields in `CITATION.cff` and the repository URL/DOI in the paper's "Data and code availability" section are still placeholders.

## Layout

| path | content |
|---|---|
| `src/<area>/` | Python scripts, one directory per topic (`finite`, `weil`, `fl34`, `chi`, `g3`, `j0`, `mid`, `g2`, `cov`, `r12`, `rou`, `sew`, `pg3`, `pt`, `pt1`, `pt2`, `tr`, `trace`, `thm`, `dh`, `p7`, `pert`, `gapc`, `wkb`) |
| `certificates/<area>/` | stored logs, JSON/pickle results and short `.md` notes produced by the scripts (same area names) |
| `data/` | lists of zeros used by the floating-point checks (`dh_*.json`, `p7_Fzeros_*.json`, `pt_Lzeros.json`) |
| `paper/` | LaTeX sources, `refs.bib`, `main.bbl`, compiled `main.pdf` (copied from the working tree on 2026-11-27) |
| `tools/` | `mkwork.sh` (builds the flat scratch directory `build/`), `runcheck.py` (runner and log comparator), `quick.tsv`, `full.tsv` (manifests) |

The scripts were written for one flat working directory (they open each other's pickles and logs by relative name). `tools/mkwork.sh` therefore copies `src/*`, `certificates/*` and `data/` into the untracked scratch directory `build/`; stored results in `certificates/` and `data/` are never overwritten. `build/` is not part of the repository.

## Environment

Exact environment in which `make quick` was run for this package:

* Linux 6.18 x86_64, Intel Xeon 2.10 GHz, 2 cores, 7 GB RAM
* Python 3.13.18
* `python-flint==0.9.0`, `mpmath==1.3.0`, `numpy==2.5.3`, `scipy==1.18.1`, `sympy==1.14.0` (pinned in `requirements.txt`; install with `make env`)
* `PYTHONHASHSEED=0` is set by the runner; no GPU, no network access is needed
* `make paper` additionally needs `latexmk` and a TeX Live with `amsart`, `natbib`, `cleveref`, `microtype` (tested with the TeX Live of the Debian/Ubuntu `texlive-*` packages; produces the same 63 pages)

Other versions of `python-flint` may change printed radii (ball arithmetic is version dependent) and then the log comparison fails; the paper notes that `acb.sqrt` in 0.9 overestimates radii.

## Usage

```
make env      # pip install -r requirements.txt
make quick    # about 1-2 minutes on one core: 24 representative checks against the stored logs
make full     # everything in tools/full.tsv; about 12 CPU hours (see certificates/RERUN_REPORT.md)
make paper    # latexmk -> paper/main.pdf
make clean    # remove build/ and LaTeX intermediates
```

`tools/runcheck.py <manifest> [ids...]` runs the lines of a manifest (optionally only the given ids) and prints `PASS/FAIL/WARN`, the runtime and the comparison mode. Comparison is on normalised text (timings, `real/user/sys` footers removed). Modes: `exact` (identical), `subset` (every output line occurs in the stored log), `contains` (given substrings occur), `golden` (summary tables regenerated from stored pickles equal the stored reference), `nsubrig`/`nsublog` (per-`lambda^2` verdict `N = N_sub`, "all eigenvalues real, positive and simple: True", equal to the stored table or log). `RC_TIMEOUT=<seconds>` limits each command.

## What `make quick` checks

`make quick` (24 rows) last measured 2026-11-29: 24 of 24 PASS, 209 s. All 147 rows of `full.tsv` were re-run and match the stored logs (`certificates/RERUN_REPORT.md`).

| id | claim | stored log |
|---|---|---|
| `trace1` | Sec. 6 trace functional against zeta zeros | `certificates/trace/trace1_run.log` |
| `fin13` | Prop. A.1, control run `lambda^2=13`, `N=60`, 51/51 | `certificates/finite/recheck_13.log` |
| `finrig` | Prop. A.1, `lambda^2=3..16`: real, positive, simple | `certificates/finite/nsub_rig.log` |
| `weil5` | Prop. A.2, `lambda^2=5`, `N=16..60` | `certificates/weil/cert_w_log_5.log` |
| `chi_num` | Thm 2.9 numerics | `certificates/chi/chi_num.log` |
| `pg3const`, `pg3gap` | Thm 7.5 (partner, compact zone) constants and spectral gap | `certificates/pg3/` |
| `pt1G`, `pt1K` | Thm 7.6 (partner, middle zone) constants | `certificates/pt1/` |
| `rouCartan` | Lemma 5.2 Cartan constant | `certificates/rou/rou_cartan.log` |
| `trReal7` | real zero of the partner operator, `d=7` | `certificates/tr/tr_realzero7.log` |
| `l4cert`, `l4ver` | Thm 3.3 for c >= 100 (proof in App. C, analytic Slepian bound): c-independent constants A_n, n = 0, 1, 4 (`python3 l4_cert.py 240 100`); high-precision check of the chain | `certificates/fl34/l4_cert.log`, `l4_verify.log` |
| `hlam` | Lemma (edge value of h_lambda, Sec. 2.5): h_lambda(lambda) > 0 for lambda^2 >= 23.88 | `certificates/hlam/hlam_sign.log` |
| `dhcount` | Sec. 8: 63 real zeros, 95 critical-line zeros | `data/dh_*.json` |
| `covsum`, `r12sum`, `pt2sum` | summary tables of the cover-zone runs, regenerated from the stored pickles | `certificates/{cov,r12,pt2}/*_summary.golden` |
| `remK` | Thm 3.7: `K(c)`, `K_R(c)` on `[20,40)`, `>=40`, `>=240` (87/75/53.71; 160/137/95.67) | `certificates/rou/rev_KB_arb.log` (analytic range `[100,oo)`: `A_4 = 2728.2`, `K(100) <= 59.486131`, `K_R(100) <= 106.635054`) |
| `trEstar` | Thm 7.17: `E* <= 0.031280`; Tab. 5 (`A=B <= 5.93e-10` at `lambda^2=1040`) | `certificates/tr/tr_cert.log` |
| `trEF` | Rem. 6.7: `E_F <= 0.0163` | `certificates/tr/tr_cert_F.log` |
| `partV` | Thm 7.8 / Rem. 7.9: closed forms for the partner vertical margin | `certificates/rou/rev_partner_V.log` |
| `pdGen` | Prop. 7.15 / 7.16: (P_d) for every prime `d = 3 mod 4`, `lambda_1(d)^2 = 10(ln d+20)^2` | `certificates/pd/pd_general.log` |
| `trK_tail` | Thm 7.17 for all `t >= 0` (Step T of App. C.7), (H_delta) for `d=7` | `certificates/trK/trK_tail.log` |

## Paper claim, script, log

Numbers are those of `paper/main.pdf`. "Full id" refers to `tools/full.tsv` (a superset of `quick.tsv`). Scripts are in `src/<area>/`, logs in `certificates/<area>/`. Where a row lists a directory, all scripts and logs of that area belong to the claim; the manifests list the ones that were re-run and compared.

| Paper claim | Scripts | Logs / results | Re-run by |
|---|---|---|---|
| Prop. A.1 (finite sections, `lambda^2=3..63`, `N=N_sub`; `lambda^2=62`: `N=495`, `lambda^2=63`: `N=505`; control `lambda^2=13`) | `finite/cert2_v6.py` (final version), `cert2_recheck.py`; earlier versions `ccm_arb*.py`, `cert2*.py` kept for the history | `finite/nsub_rig.log` (3..30), `nsub_rig_31_33.log` ... `nsub_rig_63.log`, `recheck_*.log`, `recheck2_62/63.log`, `margin_nsub.log`, `extra52.log`, `cert_52.log`, `cert_recheck.md` | quick `fin13`, `finrig`; full `finrig17`, `fin31_33` ... `fin63` |
| Prop. A.2 (truncated Weil form, `lambda^2=5,7,10,13,20`) | `weil/cert_w_run.py` (+ `cert_w_core.py`, `cert_w_table.py`, `cert_w_mkreport.py`) | `weil/cert_w_log_*.log`, `cert_w_res_*.json`, `cert_w_report.md` | quick `weil5`; full `weil7`, `weil10`, `weil13`, `weil20` |
| Thm 6.12 (approximating the Weil minimiser requires RH) | `weil/sub5_bridge.py`, `sub5_batch_a.sh`, `sub5_batch_b.sh`, `sub5_show.py` | `weil/sub5_log_*`, `sub5_res_*.json`, `sub5_bridge.md` | not re-run (stored logs are in an older output format) |
| Thm 3.3 / App. A(A1) (explicit Slepian bounds), Rem. 3.6 and App. A(A7) (Liouville-Green constants) | `fl34/` (`l4_*.py`, `l34_*.py`, `run_cert.py`, `grid.py`, `sc_*.py`, `lgc_*.py`) | `fl34/l4_*.log`, `l34_*.log`, `grid*.log/jsonl`, `sc*.log/jsonl`, `lgc_res.json`, `sc_const.json` | quick `l4cert`, `l4ver`; full `l4_thmB`, `l34c` |
| Lemma 2.7 (spectral gap), App. A(A2) | `gapc/gapc_cert.py`, `pg3/pg3_gap.py` | `gapc/gapc_res_*.json`, `pg3/pg3_gap.log` | quick `pg3gap` |
| Thm 2.9 (eigenvalues `chi_0, chi_4`), App. A(A3) | `chi/chi_*.py`, `pt1/pt1_chi*.py` | `chi/*.log`, `pt1/pt1_chi*.log` | quick `chi_num`; full `chi_bound`, `pt1_chi` |
| Thm 2.11 (convergence on compact sets; proof in App. C), Lemma 3.1, Prop. 4.3 | `thm/thm_*.py`, `thm/wkb*.py`, `wkb/wkb_B*.py` | `thm/thm_*.log` | full `thm_*` |
| Thm 4.10 / Cor. 4.11 (compact zone), App. A(A4) | `g3/`, `j0/` | `g3/*.log`, `j0/*.log`, `j0/*.json` | full `g3_*`, `j0_*` |
| Thm 4.12 (middle zone), Tab. 8 (`E_n`), Tab. 9; first log-coefficients of `Y_7` (App. C) | `mid/` (incl. `mid/rev_mid_La.py`), `r12/`, `cov/` | `mid/*.log` (incl. `mid/rev_mid_La.log`), `r12/*`, `cov/*` | quick `covsum`, `r12sum`; full `mid_*`, `covA0` |
| Thm 4.13, Lemma 4.14, Thm 4.15 (outer zone), App. A(A5) | `g2/`, `cov/cov_outer_consts.py`, `cov/cov_tail.py` | `g2/*`, `cov/*` | full `g2_*`, `cov_tail` |
| Thm 4.17 (lower bound and zeros of `W`), Tab. 6, 7 | combination of the above | see Tab. 6, 7 of the paper | via the rows above |
| Thm 3.7 (remainder constants `K`, `K_R`), App. A(A8) | `rou/rev_KB_arb.py` | `rou/rev_KB_arb.log` | quick `remK` |
| Lemma 5.2, Thm 5.4 (explicit Rouche), Tab. 1, 2, 3, 10; App. A(A6) | `rou/` (box assembly `rou_assemble.py`; closed forms `V(lambda)` and `eps_Pi` of Thm 5.4(1),(4): `rev_rou_box.py`; step function `delta(lambda)` of Thm 5.4(3), Tab. 1 and `ln delta <= -0.215 lambda^2/ln lambda^2`: `rev_rou_delta.py`; pole part below `lambda^2=100`: `rev_rou_lowK.py`), `sew/` (range `45.6 <= lambda^2 < 100`: `sew_zassemble.py`, `sew_zrefine.py`), `cov/` | `rou/*` (incl. `rev_rou_box_31.8_1.5.log`, `rev_rou_delta.log`, `rev_rou_lowK.log`, `rev_rou_*.pkl`), `sew/*` (`sew_zrefine.log`: box `[45.6,46.62]`, vertical margin `0.2047`, i.e. the paper's `0.204`) | quick `rouCartan`; full `rou_assemble`, `sew_*`, `rou_passemble` |
| Thm 7.3, 7.5, 7.6, 7.8, Lemma 7.7, Rem. 7.9 (partner operator) | `pg3/`, `pt1/`, `pt2/`, `rou/rou_partner.py`, `rou/rou_passemble.py`, `rou/rev_partner_V.py`, `sew/sew_partner.py` | `pg3/`, `pt1/`, `pt2/`, `sew/sew_passemble.log`, `rou/rou_passemble.log`, `rou/rev_partner_V.log` | quick `pg3const`, `pg3gap`, `pt1G`, `pt1K`, `pt2sum`, `partV`; full `pg3_*`, `pt1_*`, `pt2_*`, `pt2A1` |
| Thm 6.1 (trace formula), Tab. 12 (truncated traces `lambda^2=13`) | `trace/trace1.py`, `trace2.py`, `trace/flam*.py` | `trace/trace1_run.log`, `trace2_run.log` | quick `trace1` |
| Thm 7.14, 7.17 (difference of traces; `E* <= 0.031280`), Tab. 5 (`A=B`, certified), Rem. 6.7 (`E_F <= 0.0163`), App. C (certification of the trace constants; tail parts for `d=3,23,10^6+3`; `delta_chi` for general `d`) | `tr/tr_cert.py` (run as `python3 tr_cert.py 0.03128`), `tr/tr_cert2.py`, `tr/tr_cert_F.py`, `tr/tr_cert_d.py`, `tr/tr_cert_delta.py`, `tr/tr_lib.py` (ball arithmetic) | `tr/tr_cert.log`, `tr_cert2.log`, `tr_cert_F.log`, `tr_cert_d.log`, `tr_cert_delta.log` | quick `trEstar`, `trEF` |
| Prop. 7.15, 7.16 ((P_d) for every prime `d = 3 mod 4`) | `pd/pd_general.py` | `pd/pd_general.log` | full and quick `pdGen` |
| Thm 7.17 for all `t >= 0`, (H_delta) for `d=7` (Step T of App. C.7) | `trK/trK_tail.py` | `trK/trK_tail.log` | full and quick `trK_tail` |
| Tab. 13 (`d=7` check of `R_1`), earlier floating-point trace constants | `tr/tr_constants*.py`, `tr/tr_zero_side.py`, `tr/tr_operator.py`, `pt/` (floating point, not part of the certificates) | `tr/tr_constants*.log`, `tr/tr_zero_side_*.log`, `pt/pt_check_res.json` | quick `trReal7`; full `tr_constants*` |
| Sec. 8 (Davenport-Heilbronn test) | `dh/` | `dh/dh_check.md`, `data/dh_*.json` | quick `dhcount` |
| Partner `d=7` numerics (zeros of `F_lambda` at `lambda^2=13,30,65`, argument-principle counts); perturbation-series checks | `p7/`, `pert/` | `p7/*`, `pert/*`, `data/p7_Fzeros_*.json` | not re-run |

Rows added in the round-2 revision (every script cited by the paper has a row in `tools/full.tsv`; library modules such as `g2_common.py`, `g2_outer.py`, `rou_lib.py`, `pt2_core.py`, `r12_chain.py`, `tr_lib.py` are exercised by the rows that import them): `rev_rou_box`, `rev_rou_delta`, `rev_rou_lowK`, `sew_zrefine` (box-wise Thm 5.4), `rev_mid_La`, `tr_cert2`, `tr_cert_d`, `tr_cert_delta`, `cov_outer_consts05/035`, `cov_tail`, `pt2_tail`, `pt2_const_*`, `r12_const_*`, `r12_run_n0/n4`, `covB0`, `pt2B`, `pt2A2`, `pt1_mid`, `pt1_chi2`, `pt1_outer_a/b`, `rou_outer_A/T`, `rou_partner_A/T`, `sew_HI`, `sew_partner_fin`, `sew_passemble`, `rou_test_mult`, `gapc`, `hlam`, `p7_arg13/30/65`, `pert3_*`, `wkb_B`.

This table was assembled from the script and log names, the labels in the paper and the headers of the logs; it is a map, not an audit. The paper's Appendix A lists the certified statements in prose and is the authoritative statement of what is claimed.

## Runtime and re-run status

All rows of `tools/full.tsv` (147 after this revision) were re-run and compared to the stored logs on a 2-core, 7 GB machine; per-row runtimes, comparison results and explanations of every deviation are in `certificates/RERUN_REPORT.md` (regenerate with `tools/mkreport.sh` from `build_rows/`). Rough orders of magnitude (single job): `make quick` 1-2 min; Prop. A.1 rows `fin*` 3-30 min each (`lambda^2=62,63`: about 12 min alone, 30 min under load), the cover-zone runs `covA0`, `covA4` 1.5 h each (the stored logs are prefixes of the fresh output, see the report), `g2_outer_bound` 1.9 h, `j0_lam` 30 min, `r12_run_*`, `pt1_outer_*`, `pt2A*` 10-20 min, `rou_outer_A` about 1 min.

Rows are run in parallel and resumably with `tools/rerun_one.sh tools/full.tsv <id>` (private copy of `build/` per row, result in `build_rows/<id>.res`, skipped if present); `tools/recheck.py` re-evaluates a stored output after a comparison mode was corrected.

`make full` is not meant to be run casually; run single rows with `python3 tools/runcheck.py tools/full.tsv <id> ...` after `make` has built `build/` (`tools/mkwork.sh`).

## Known limitations

* All rows of `tools/full.tsv` were executed (round-2 re-run, `certificates/RERUN_REPORT.md`); the commands that had been reconstructed (`~` marks) were corrected there. Partial: `r12_const_M` reproduces the 12 stored lines (n=4, rho=0.5, 0.6, 0.75) but the script's extra case rho=1.0 was not finished; `wkb_B` is a long row (see the report). Not re-run: exploratory logs (below).
* Some stored logs are exploratory (earlier script versions, `finite/nsub_a.log`, `sig34.log`, `z1_recheck.log`, `fl34/grid*`, `weil/sub5_*`) and have no re-run row.
* The comparison is textual: it detects changed output, it does not re-prove anything. The correctness of Arb/`python-flint` is assumed (as in the paper).
* No Lean/formal verification is included.

## Licence and citation

Code: see `LICENSE`; citation metadata: `CITATION.cff` (placeholders for title, author and URL).

## Status of the formerly `~` rows

The `~` marks were removed in the round-2 re-run: the first package could not finish them. Findings (details in `certificates/RERUN_REPORT.md`): wrong arguments for `g2_Mstar` (64 96 224), `g2_amp` (3; J=4 exhausts memory), `j0_lam` (200 144), `thm_ghat`, `thm_quasi`, `rou_passemble`; the `fin31 ... fin63` rows need the `MEXTRA` value of the stored runs (230 ... 375; with the default 90 the lam^2=63 certificate fails); several stored logs are prefixes or crashed runs (`j0_lam.log` was replaced by the complete re-run).
