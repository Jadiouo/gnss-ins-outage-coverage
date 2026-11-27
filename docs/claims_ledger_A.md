# Claims ledger, paper A (source table for every number in the body)

> **Temporary note on this copy: the column of quoted manuscript fragments ("Claim (short quote)") of Part 2 has been removed for now, because the journal does not accept a manuscript that is already posted online; it will be restored after acceptance. All other columns are unchanged.**
>
> **Public copy of the number ledger for paper A.** Each row maps one number of the paper to the file, section or column that holds its source, so that the numbers can be checked against the shipped outputs. The copy was prepared for the code release; changes against the working copy: paths of internal working records were replaced by a plain description; Chinese-language status labels were translated; plotting scripts are named by their place in this repository (`figures/`).
>
> **Not all sources are in this repository.** The manuscript files (`draft_A_v9.md`, `supplement_A_v9.md`) are not published; the line numbers in column L and the file hashes in the first table refer to them. Sources that are named below but not shipped are listed in the Appendix at the end, grouped by reason. Numbers that depend on them can be read from the shipped aggregates but not recomputed here (see Part 5b and the README of this repository).

Rebuilt 2026-11-27 for:

| File | sha256 (first 12) | Note |
|---|---|---|
| paper_A/draft_A_v9.md | `66faeffbe7eb` | body = lines 1-258 (References start at line 259) |
| paper_A/supplement_A_v9.md | `6ef8cdaf0221` | mapped by section in Part 3, not row by row; Section Q headline tables checked in full |

Read on 2026-11-27.

The submitted manuscript differs from the two hashed files in these places only: the author block; the typesetting of subscripts and of the symbols for the coverage change; the full journal title in two reference entries; the heading and the last sentence of Section 3.3; the data-availability and code-availability statements; the note under Table 4, which is now a sentence of the text on the same line (its marker in the table is removed); an appended author biography; and, in the supplement, the header and one row of the reading-depth table of Section P.1. A line-by-line comparison of the number tokens found no difference and no line number moved, so the rows below apply to the submitted version.

**Validity.** If a later edit changes only captions or wording and no number, this ledger still applies (the line numbers in column L are then the only pointer into the manuscript, and they drift with edits). Rebuild it if a number, a table cell or the order of lines changes (the extraction scripts that built it are internal and not part of this release).

**Statistics.** The mechanical extraction finds 440 number tokens in the body (Abstract to Conclusion and Statements; the reference list is not scanned). 195 of them need no source (Part 4). The other 245 tokens, plus 21 counts written out in words (for example "ten kinds of error", "four", "six seeds"), are grouped into **189 data-bearing numbers**: one row per claim, so a range ("0.15 to 0.88"), a pair ("17 x 6") or an interval is one row. Of the rows, 125 are data or result values (Kind D) and 64 are design, protocol or process values (Kind P).

| Status | Meaning | Rows |
|---|---|---|
| checked 2026-11-18 | an internal fact check of draft v8 (record FC, not published) has a matching row whose result was "consistent" or a rounding difference; its line number is given | 146 |
| checked 2026-11-27 | checked on 2026-11-27 against the raw output named in the row (internal check script and its output record VF, not published); includes every number that v9 added or changed | 42 |
| no source found | no source found (Part 5a) | 1 |

Besides the rows above, the Section Q tables of the supplement were compared cell by cell (Part 3, last two rows). No row disagrees with its source. One row has no source (Part 5a); five rows carry a rounding remark and one a weak second-hand source (Part 5a).

**How to use.** Find the body line (column L; the column of quoted words is removed in this copy), then open the file named in the Source column (abbreviations in Part 1) at the section, line or column given; "How obtained" says whether the body copies, rounds or computes the value. The Check column says whether a number was verified on 2026-11-18 (fact check of draft v8, with its line number) or on 2026-11-27 (this ledger).

---

## Part 1. Source abbreviations

| Code | File (script that wrote it) |
|---|---|
| C2A | runs/c2_formal_20261025/report_auto.md (scripts/c2_analyze.py); `§n` is the numbered section of that report |
| C2P | runs/c2_formal_20261025/posthoc/posthoc.md (scripts/c2_posthoc.py) |
| FJ | runs/c2_formal_20261025/merged/results_formal.jsonl (per-run rows of the formal run: coverage per outage length, run statistics; 8,670 rows) |
| FB | runs/c2_formal_20261025/merged/results_base.jsonl (fault-free runs of the baseline-only seeds 1006-1011) |
| VP | runs/c2_velnis_20261031/tables/power_all.csv (scripts/c2_velnis_analyze.py; columns paired_two, paired_up per cell and detector) |
| VT | runs/c2_velnis_20261031/tables/thresholds.csv |
| VM | runs/c2_velnis_20261031/velnis.md |
| VR | runs/c2_velnis_20261031/redteam.md (scripts/c2_velnis_redteam.py); section letters (b), (c), (d) are its own |
| DP / DT | runs/c2_detectors_20261031/tables/power_all.csv / detectors.md (scripts/c2_detectors_analyze.py) |
| SU | runs/c2_supp_20261030/supp.md (scripts/c2_supp_analyze.py) |
| TS | runs/taxonomy_sens_20261118/ stability.csv, grid_long.csv, stability.md, diff_vs_20261031.md (scripts/taxonomy_sens_unrounded.py; classification of the 10-31 run was redone with unrounded inputs) |
| XS | runs/c2_crossed_20261118/crossed_se.csv and report.md (scripts/c2_crossed_se.py) |
| XI | runs/c2_crossed_20261118/intervals.csv and intervals_report.md (scripts/c2_crossed_intervals.py) |
| XSH | runs/c2_crossed_20261118/seed_share_check.txt (scripts/c2_seed_share_check.py) |
| C5 | runs/c5_stage1_20261107/report.md and result.json (scripts/c5_analyze.py) |
| RT | runs/r_est_20261024/R_table.csv (byte-identical to the copies runs/c2_formal_20261025/out_b/code/assets/R_table.csv and runs/c2_supp_20261030/assets/R_table.csv of the working repository); noise-pool statistics |
| DES | research/phase3/stage4/C2_DESIGN.md (frozen design; section numbers as in that file) |
| TAXONOMY | research/phase3/stage4/TAXONOMY.md |
| AS | paper_A/supplement_A_v9.md (Online Resource 1) |
| GRID | src/coast/c2.py `FAULT_GRID` (lines 54-66) with Section A of AS |
| FC | internal fact check of draft v8, 2026-11-18 (not published); "FC Lnn" is its file line |
| VF | internal check outputs of 2026-11-27 (not published): one line per check, id as given; VQ: Tables Q1, Q2 of AS compared cell by cell; VF2: text numbers of Section Q, cross-check of P.5 |

---

## Part 2. Data-bearing numbers in the body

Kind: D = data or result; P = design, protocol or process value. "Where" gives the section (and table or figure); L is the line in draft_A_v9.md. A row whose Value is a word ("ten", "four") is a count written out in the text.

| # | Where | L | Value | Kind | Source | How obtained | Check |
|---|---|---|---|---|---|---|---|
| A001 | Abstract | 11 | ten | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A; VF 3.1/38levels (10 families) | counted (families of FAULT_GRID) | checked 2026-11-18 (FC L39) |
| A002 | Abstract | 11 | 17 | D | FJ (drive field: 17 drives); C2A header line 3 (drives in analysis set 17) | counted | checked 2026-11-18 (FC L33) |
| A003 | Abstract | 11 | four | D | TS stability.csv (stable harmful-and-invisible families: bias drift, IMU gap, Q too small, delay 0.5 s); VF 4.4/stableHI | counted from the classification | checked 2026-11-27 |
| A004 | Abstract | 11 | 0.15 to 0.88 | D | FJ (unrounded d30: delay 0.5 s -0.1506, Q x0.1 -0.8808); C2A §3; VF ABS/range | computed: min and max loss over the harmful levels of the four kinds at T = 30 s, rounded to 2 decimals | checked 2026-11-18 (FC L34) |
| A005 | Abstract | 11 | 7% (0.0686) | D | VP nis_mean paired_two, max over delay, bias drift, IMU gap, Q-too-small levels (Q x0.1 = 0.0686); C2A §3; VF ABS/7pct | rounded from 0.0686 (power x 100) | checked 2026-11-27 |
| A006 | Abstract | 11 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A (delay) | copied | checked 2026-11-18 (FC L46) |
| A007 | §1 | 27 | 15 | P | src/coast/ekf.py header and F = np.eye(15) | copied (state dimension read from the code) | checked 2026-11-27 |
| A008 | §1 | 27 | 5% | P | DES §12.4; C2A §2 (thresholds = 5% quantiles of fault-free seed-pair differences) | copied (design value) | checked 2026-11-18 (FC L197) |
| A009 | §1 | 31 | four | D | TS stability.csv; VF 4.4/stableHI | counted | checked 2026-11-27 |
| A010 | §1 | 31 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A (delay) | copied | checked 2026-11-18 (FC L46) |
| A011 | §1 | 31 | 0.07 | D | VP nis_mean paired_two (max 0.0686, Q x0.1); C2A §3 | rounded from 0.0686 | checked 2026-11-18 (FC L35) |
| A012 | §1 | 31 | 7% | D | VP nis_mean paired_two max 0.0686; VF ABS/7pct | rounded from 0.0686 (power x 100) | checked 2026-11-27 |
| A013 | §3.1, Fig. 1 caption | 59 | 60 s | P | src/coast/c2.py run_filter(every=60.0, T_out=60); AS Section N (forks every 60 s after a burn-in) | copied | checked 2026-11-27 |
| A014 | §3.1, Fig. 1 caption | 59 | 10 s, 30 s | P | src/coast/c2.py KEEP_T; AS Section N (T in {1,...,60}; endpoints 10 and 30); DES §12.2 | copied | checked 2026-11-18 (FC L94) |
| A015 | §3.1, Table 1 | 68 | -0.10 | P | DES §6 and §12.2 (harm cut-off in the first, pre-pilot plan); FC L191 | copied (harm cut-off) | checked 2026-11-18 (FC L191, L94) |
| A016 | §3.1, Table 1 | 69 | 5% | P | DES §12.4; C2A §2 | copied (design value) | checked 2026-11-18 (FC L197) |
| A017 | §3.1, Table 1 | 70 | 0.4 | P | research/phase3/stage4/TAXONOMY.md §3.3 (not pre-registered); scripts/taxonomy_sensitivity.py (visibility cut-off) | copied (post hoc convention) | checked 2026-11-18 (FC L50, L192) |
| A018 | §3.1 | 74 | 15 | P | src/coast/ekf.py header and F = np.eye(15) | copied (state dimension read from the code) | checked 2026-11-27 |
| A019 | §3.1 | 76 | 60 s; 60 s | P | src/coast/c2.py run_filter(every=60.0, T_out=60); AS Section P.5 (Outage test) | copied | checked 2026-11-27 |
| A020 | §3.1 | 76 | 10 s, 30 s | P | src/coast/c2.py KEEP_T; AS Section N; DES §12.2 | copied | checked 2026-11-18 (FC L94) |
| A021 | §3.1 | 76 | -0.10 | P | DES §6 and §12.2 (harm cut-off in the first, pre-pilot plan); FC L191 | copied (pre-specified) | checked 2026-11-18 (FC L191) |
| A022 | §3.1 | 78 | 17 | D | FJ (drive field); C2A header; VF 3.1/drives | counted | checked 2026-11-18 (FC L33, L108) |
| A023 | §3.1 | 78 | 6; 102 | D | FJ (seeds 1000-1005 x 17 drives = 102 fault worlds, VF 3.1/seeds); DES §12.7; C2A header (fault worlds 102 of 102) | computed: 17 x 6 | checked 2026-11-18 (FC L109) |
| A024 | §3.1 | 78 | 102 | D | FB results_base.jsonl (seeds 1006-1011, 102 cal worlds; VF 3.1/baseline_only_seeds); C2A header (baseline worlds 102 of 102) | counted | checked 2026-11-18 (FC L109) |
| A025 | §3.1 | 80 | 38 | D | FJ (38 distinct fault labels, 10 families; VF 3.1/38levels); DES §12.3; AS Section A | counted (4+6+6+4+4+4+4+4+1+1) | checked 2026-11-18 (FC L33, L39) |
| A026 | §3.1 | 80 | two (8 m, 16 m) | P | DES §12.3 (8 and 16 m marked as added); AS Section A 'Added after pilot' | copied | checked 2026-11-18 (FC L96) |
| A027 | §3.1, Table 2 | 86 | 0.1 to 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied (levels 0.1, 0.2, 0.3, 0.5) | checked 2026-11-27 |
| A028 | §3.1, Table 2 | 87 | 0.5 to 16 m | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied (levels 0.5, 1, 2, 4, 8, 16) | checked 2026-11-27 |
| A029 | §3.1, Table 2 | 88 | 0.5 to 16 m | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-27 |
| A030 | §3.1, Table 2 | 89 | 5 to 120 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied (5, 15, 45, 120) | checked 2026-11-27 |
| A031 | §3.1, Table 2 | 90 | x0.1, x0.3, x3, x10 | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-27 |
| A032 | §3.1, Table 2 | 91 | x1.5 to x4; x0.5 | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied (x0.5, x1.5, x2.5, x4) | checked 2026-11-27 |
| A033 | §3.1, Table 2 | 92 | 60 s | P | src/coast/c2.py Q_WIN = 60.0; AS Section A (bias drift) | copied | checked 2026-11-27 |
| A034 | §3.1, Table 2 | 92 | k = 1, 3, 6, 16 | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-27 |
| A035 | §3.1, Table 2 | 93 | 60 s | P | src/coast/c2.py GAP_MEAN_INTERVAL = 60.0; AS Section A | copied | checked 2026-11-27 |
| A036 | §3.1, Table 2 | 93 | 0.5 to 4 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied (0.5, 1, 2, 4) | checked 2026-11-27 |
| A037 | §3.1, Table 2 | 95 | 90 deg | P | src/coast/c2.py FAULT_GRID yaw90 ('+90 deg'); AS Section A | copied | checked 2026-11-27 |
| A038 | §3.2 | 99 | 98% (100 of 102) | D | C2A §2 last line (baseline rejection rate 0.98, cal, n=102); FJ recomputation: 100 rejected, all on the low side, none in the upper tail (VF 3.2/chi2_98); AS Section E 'Nominal test' | recomputed from the stored run statistics (sum NIS ~ chi-squared with 2n degrees of freedom, 2.5% per tail); rounded | checked 2026-11-27 |
| A039 | §3.2 | 99 | 1.27 | D | C2A §1 (NIS mean 1.27, cal fault worlds); VF 3.2/nis127 (1.2740) | rounded from 1.2740 | checked 2026-11-27 |
| A040 | §3.2 | 99 | 0.041 / 0.059 | D | C2A §2 split-half table (cal, nis: one-sided 0.041, two-sided 0.059) | copied; 'close to 5%' is the author's reading | checked 2026-11-18 (FC L110) |
| A041 | §3.2 | 101 | 0.4 | P | TAXONOMY.md §3.3; scripts/taxonomy_sensitivity.py | copied (post hoc convention) | checked 2026-11-18 (FC L50, L192) |
| A042 | §3.2 | 101 | two | P | DES §5 (D2 along-track innovation mean, D3 NIS-speed correlation); AS Section E | counted | checked 2026-11-18 (FC L198) |
| A043 | §3.2 | 103 | two | P | DES §12.2 (F1), §12.4 (F2); AS Section P.3 | counted | checked 2026-11-18 (FC L193) |
| A044 | §3.2 | 103 | 20 | P | DES §12.2; C2A §6 (Holm over 20); VF 4.1/F1_8of20 | counted (10 families x 2 outage lengths) | checked 2026-11-18 (FC L113) |
| A045 | §3.2 | 103 | 0.10 | P | DES §6 and §12.2 (harm cut-off in the first, pre-pilot plan); FC L191 | copied | checked 2026-11-18 (FC L191) |
| A046 | §3.2 | 103 | 17 | P | C2A §6 (n=17); DES §12.2 | copied | checked 2026-11-18 (FC L113) |
| A047 | §3.2, Table 3 | 111 | four | D | TS stability.csv; VF 4.4/stableHI | counted | checked 2026-11-27 |
| A048 | §3.2, Table 3 | 111 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A; C2A §6 (delay 0.5 s Holm p 0.0795 / 0.2689) | copied | checked 2026-11-18 (FC L36) |
| A049 | §3.2, Table 3 | 112 | 0.4 | P | TAXONOMY.md §3.3 | copied (post hoc) | checked 2026-11-18 (FC L192) |
| A050 | §3.3 | 122 | 2026-10 to 2026-11 | P | commit history of the private development repository (first commit 2026-10-25 07:00; not published); FC L115 | read | checked 2026-11-18 (FC L115) |
| A051 | §4.1 | 130 | 0.923 | D | C2A §1 (bootstrap truth noise, cal, fault worlds, T=30: 0.923); VF 4.1/baseline (0.9228) | copied | checked 2026-11-18 (FC L116) |
| A052 | §4.1 | 130 | 0.887 at 10 s | D | C2A §1 (T=10: 0.887, gap 0.063 against 0.027 at 30 s); VF 4.1/baseline (0.8874) | computed: nominal 0.95 minus baseline coverage | checked 2026-11-18 (FC L118) |
| A053 | §4.1 | 132 | 0.15 to 0.88 | D | FJ unrounded d30 (-0.1506 ... -0.8808); C2A §3; VF ABS/range | computed: min and max loss over the harmful levels of the four kinds at T = 30 s | checked 2026-11-18 (FC L34) |
| A054 | §4.1 | 132 | 0.07 | D | VP nis_mean paired_two (0.0686 for Q x0.1); C2A §3 | rounded from 0.0686 | checked 2026-11-18 (FC L35) |
| A055 | §4.1 | 132 | -0.245 | D | C2A §3 (biasdrift:3 d30 -0.245); FJ -0.2448 (VF 4.1/k3_30) | copied | checked 2026-11-18 (FC L121) |
| A056 | §4.1 | 132 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-18 (FC L46) |
| A057 | §4.1, Fig. 2 caption | 136 | 0.00 (at most 0.07) | D | C2A §3 (PAIRED NIS two column); VP nis_mean; VF ABS/7pct | read from the table (power 0 or <= 0.07 for the harmful non-position levels) | checked 2026-11-27 |
| A058 | §4.1, Fig. 2 caption | 136 | 10 s, 30 s | P | figures/make_figs_A.py (Fig. 2 panels; T in {10, 30}) | copied | checked 2026-11-18 (FC L95) |
| A059 | §4.1, Fig. 2 caption | 136 | 0.4; -0.10 | P | figures/make_figs_A.py L174 (VIS = 0.4, HARM = -0.10); DES §6 and §12.2 (harm cut-off in the first, pre-pilot plan); FC L191 | copied | checked 2026-11-18 (FC L95) |
| A060 | §4.1 | 138 | >= 0.95 (0.951, 1.00, 1.00) | D | C2A §3 (rscale:1.5 0.95, rscale:2.5 1.00, rscale:4 1.00); VP nis_mean (0.951); VF 4.1/Rsmall>=0.95 | read; minimum over the three levels of R too small | checked 2026-11-18 (FC L124) |
| A061 | §4.1 | 140 | 10 s only | D | C2A §6 (lever:16 and offset:16 rejected at T=10 only); XS crossed_se.csv reject_cluster; VF 4.1/F1_8of20 | read (decision) | checked 2026-11-18 (FC L119) |
| A062 | §4.1 | 140 | Holm p 0.0795 (10 s), 0.2689 (30 s) | D | C2A §6 (delay:0.5 rows); XS crossed_se.csv delay:0.5 | read (decision: not rejected) | checked 2026-11-18 (FC L36) |
| A063 | §4.1 | 140 | -0.124 / -0.147 | D | C2A §6 (yaw90:1: d10 -0.124, d30 -0.147) | copied | checked 2026-11-18 (FC L120) |
| A064 | §4.1 | 140 | -0.102 | D | C2A §6 (transpose:1 d30 -0.102; FJ -0.1021); d10 -0.076 is not past the cut-off | copied | checked 2026-11-18 (FC L120) |
| A065 | §4.1 | 142 | <= 0.02 (0, 0.01, 0.02) | D | C2A §4 (delay:0.5, biasdrift:16, gap:4 paired NIS power under conservative R); AS Section J | read; maximum of the three top levels | checked 2026-11-18 (FC L123) |
| A066 | §4.2 | 146 | 0.000 | D | C2A §3 (dNIS +0.000 / -0.000 for offset:0.5 ... 16); VM ('paired difference 0.000 in every run') | read | checked 2026-11-18 (FC L125) |
| A067 | §4.2 | 148 | Delta10 vs Delta30 | D | C2A §3 (lever and offset rows) | read | checked 2026-11-18 (FC L127) |
| A068 | §4.2 | 148 | -0.882 / -0.034 | D | C2A §3 (offset:16 d10 -0.882, d30 -0.034); VF T4/offset:16 | copied | checked 2026-11-18 (FC L127) |
| A069 | §4.2 | 148 | -0.168 at 4 m; -0.028 at 2 m | D | C2A §3 (lever:4 d10 -0.168; lever:2 d10 -0.028); VF 4.2/lever<=2m | read; first level with Delta10 past -0.10 | checked 2026-11-27 |
| A070 | §4.2 | 148 | 2 to 3 m | P | none: the text calls it an inference made without measuring; the gray band edge 3.0 is hard-coded in figures/make_figs_A.py L161 | inferred (author's assumption) | no source found |
| A071 | §4.2 | 148 | 0.028 | D | C2A §3 (lever:0.5 +0.002, lever:1 -0.005, lever:2 -0.028); VF 4.2/lever<=2m | maximum absolute Delta10 over lever 0.5 to 2 m | checked 2026-11-18 (FC L126) |
| A072 | §4.2, Fig. 3 caption | 152 | lever 4 m: -0.168 / -0.003; offset 4 m: -0.268 / -0.004 | D | C2A §3 (lever:4, offset:4 d10 and d30); AS Table B; VF 4.2/lever<=2m | read; first level with Delta10 past -0.10 against Delta30 near 0 | checked 2026-11-27 |
| A073 | §4.2, Fig. 3 caption | 152 | 1.28 to 2.62 | D | XI intervals.csv (B_delta, lever and offset, 6 levels x 2 T = 24 bands; width_ratio min 1.283, max 2.617); AS Section Q.2 reading 4; VF Q2/fig3_ratio_1.3_2.6 | computed: two-way interval width / drive-clustered interval width; rounded to 1 decimal | checked 2026-11-27 |
| A074 | §4.3 | 156 | 0.00 (bias drift k=16, IMU gap 4 s) | D | C2A §6b (biasdrift:16 0, gap:4 0) | copied | checked 2026-11-18 (FC L128) |
| A075 | §4.3 | 156 | +0.270 [+0.162, +0.377] | D | C2A §6b (diff = +0.270 [95% CI +0.162, +0.377]); C2P (a) first row; XI F2_posthoc row 1 (point 0.2696) | copied | checked 2026-11-18 (FC L128) |
| A076 | §4.3 | 156 | 0 | P | definition (a power cannot be negative) | constant (floor effect) | checked 2026-11-27 |
| A077 | §4.3 | 158 | 0.5 to 4 m | P | C2P (a) (cells lever:0.5, 1, 2, 4) | copied | checked 2026-11-18 (FC L129) |
| A078 | §4.3 | 158 | +0.000 to +0.010 | D | C2P (a): matched pairs +0.000, +0.000, +0.000, +0.005; pooled +0.001; lever 4 m alone +0.010; VF 4.3/+0.000to+0.010 | read; range over the recomputed contrasts | checked 2026-11-18 (FC L129) |
| A079 | §4.3 | 158 | two | P | DES §12.3 | copied | checked 2026-11-18 (FC L96) |
| A080 | §4.4 | 162 | -0.10 | P | DES §6 and §12.2 (harm cut-off in the first, pre-pilot plan); FC L191 | copied (pre-specified) | checked 2026-11-18 (FC L191) |
| A081 | §4.4 | 162 | 0.4 | P | TAXONOMY.md §3.3 | copied (post hoc) | checked 2026-11-18 (FC L192) |
| A082 | §4.4, Table 4 caption | 164 | 10 s, 30 s | P | KEEP_T (see row L76) | copied | checked 2026-11-18 (FC L94) |
| A083 | §4.4, Table 4 | 168 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/delay:0.3 | copied (2 decimals) | checked 2026-11-18 (FC L56) |
| A084 | §4.4, Table 4 | 168 | -0.083 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/delay:0.3) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L56) |
| A085 | §4.4, Table 4 | 168 | -0.056 | D | C2A §3 (d30); FJ recomputation (VF T4/delay:0.3) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L56) |
| A086 | §4.4, Table 4 | 168 | 0.13 | D | VP nisv_mean paired_up (0.1275); VF T4/delay:0.3 | rounded from the 4-decimal value | checked 2026-11-18 (FC L56) |
| A087 | §4.4, Table 4 | 169 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/delay:0.5 | copied (2 decimals) | checked 2026-11-18 (FC L57) |
| A088 | §4.4, Table 4 | 169 | -0.177 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/delay:0.5) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L57) |
| A089 | §4.4, Table 4 | 169 | -0.151 | D | C2A §3 (d30); FJ recomputation (VF T4/delay:0.5) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L57) |
| A090 | §4.4, Table 4 | 169 | 0.60 | D | VP nisv_mean paired_up (0.5980); VF T4/delay:0.5 | rounded from the 4-decimal value | checked 2026-11-18 (FC L57) |
| A091 | §4.4, Table 4 | 170 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/biasdrift:3 | copied (2 decimals) | checked 2026-11-18 (FC L58) |
| A092 | §4.4, Table 4 | 170 | -0.100 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/biasdrift:3) | copied; rounded to 3 decimals from the unrounded value; unrounded -0.09992, see the footnote row (L181) | checked 2026-11-27 |
| A093 | §4.4, Table 4 | 170 | -0.245 | D | C2A §3 (d30); FJ recomputation (VF T4/biasdrift:3) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L58) |
| A094 | §4.4, Table 4 | 170 | 0.03 | D | VP nisv_mean paired_up (0.0294); VF T4/biasdrift:3 | rounded from the 4-decimal value | checked 2026-11-18 (FC L58) |
| A095 | §4.4, Table 4 | 171 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/biasdrift:6 | copied (2 decimals) | checked 2026-11-18 (FC L59) |
| A096 | §4.4, Table 4 | 171 | -0.339 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/biasdrift:6) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L59) |
| A097 | §4.4, Table 4 | 171 | -0.618 | D | C2A §3 (d30); FJ recomputation (VF T4/biasdrift:6) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L59) |
| A098 | §4.4, Table 4 | 171 | 0.41 | D | VP nisv_mean paired_up (0.4118); VF T4/biasdrift:6 | rounded from the 4-decimal value | checked 2026-11-18 (FC L59) |
| A099 | §4.4, Table 4 | 172 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/biasdrift:16 | copied (2 decimals) | checked 2026-11-18 (FC L60) |
| A100 | §4.4, Table 4 | 172 | -0.767 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/biasdrift:16) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L60) |
| A101 | §4.4, Table 4 | 172 | -0.875 | D | C2A §3 (d30); FJ recomputation (VF T4/biasdrift:16) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L60) |
| A102 | §4.4, Table 4 | 172 | 0.99 | D | VP nisv_mean paired_up (0.9902); VF T4/biasdrift:16 | rounded from the 4-decimal value | checked 2026-11-18 (FC L60) |
| A103 | §4.4, Table 4 | 173 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/gap:2 | copied (2 decimals) | checked 2026-11-18 (FC L61) |
| A104 | §4.4, Table 4 | 173 | -0.155 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/gap:2) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L61) |
| A105 | §4.4, Table 4 | 173 | -0.246 | D | C2A §3 (d30); FJ recomputation (VF T4/gap:2) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L61) |
| A106 | §4.4, Table 4 | 173 | 0.70 | D | VP nisv_mean paired_up (0.6961); VF T4/gap:2 | rounded from the 4-decimal value | checked 2026-11-18 (FC L61) |
| A107 | §4.4, Table 4 | 174 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/gap:4 | copied (2 decimals) | checked 2026-11-18 (FC L62) |
| A108 | §4.4, Table 4 | 174 | -0.306 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/gap:4) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L62) |
| A109 | §4.4, Table 4 | 174 | -0.423 | D | C2A §3 (d30); FJ recomputation (VF T4/gap:4) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L62) |
| A110 | §4.4, Table 4 | 174 | 0.99 | D | VP nisv_mean paired_up (0.9902); VF T4/gap:4 | rounded from the 4-decimal value | checked 2026-11-18 (FC L62) |
| A111 | §4.4, Table 4 | 175 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/qscale:0.3 | copied (2 decimals) | checked 2026-11-18 (FC L63) |
| A112 | §4.4, Table 4 | 175 | -0.517 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/qscale:0.3) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L63) |
| A113 | §4.4, Table 4 | 175 | -0.657 | D | C2A §3 (d30); FJ recomputation (VF T4/qscale:0.3) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L63) |
| A114 | §4.4, Table 4 | 175 | 0.98 | D | VP nisv_mean paired_up (0.9804); VF T4/qscale:0.3 | rounded from the 4-decimal value | checked 2026-11-18 (FC L63) |
| A115 | §4.4, Table 4 | 176 | 0.07 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0686); VF T4/qscale:0.1 | copied (2 decimals) | checked 2026-11-18 (FC L64) |
| A116 | §4.4, Table 4 | 176 | -0.799 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/qscale:0.1) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L64) |
| A117 | §4.4, Table 4 | 176 | -0.881 | D | C2A §3 (d30); FJ recomputation (VF T4/qscale:0.1) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L64) |
| A118 | §4.4, Table 4 | 176 | 0.99 | D | VP nisv_mean paired_up (0.9902); VF T4/qscale:0.1 | rounded from the 4-decimal value | checked 2026-11-18 (FC L64) |
| A119 | §4.4, Table 4 | 177 | 0.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.0000); VF T4/offset:16 | copied (2 decimals) | checked 2026-11-18 (FC L65) |
| A120 | §4.4, Table 4 | 177 | -0.882 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/offset:16) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L65) |
| A121 | §4.4, Table 4 | 177 | -0.034 | D | C2A §3 (d30); FJ recomputation (VF T4/offset:16) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L65) |
| A122 | §4.4, Table 4 | 177 | 0.00 | D | VP nisv_mean paired_up (0.0000); VF T4/offset:16 | rounded from the 4-decimal value | checked 2026-11-18 (FC L65) |
| A123 | §4.4, Table 4 | 178 | 0.54 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (0.5392); VF T4/lever:16 | copied (2 decimals) | checked 2026-11-18 (FC L66) |
| A124 | §4.4, Table 4 | 178 | -0.872 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/lever:16) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L66) |
| A125 | §4.4, Table 4 | 178 | -0.043 | D | C2A §3 (d30); FJ recomputation (VF T4/lever:16) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L66) |
| A126 | §4.4, Table 4 | 178 | 0.02 | D | VP nisv_mean paired_up (0.0196); VF T4/lever:16 | rounded from the 4-decimal value | checked 2026-11-18 (FC L66) |
| A127 | §4.4, Table 4 | 179 | 1.00 | D | C2A §3 (PAIRED NIS two column); VP nis_mean paired_two (1.0000); VF T4/rscale:4 | copied (2 decimals) | checked 2026-11-18 (FC L67) |
| A128 | §4.4, Table 4 | 179 | -0.646 | D | C2A §3 (d10); FJ recomputation of the unrounded drive-mean paired difference (VF T4/rscale:4) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L67) |
| A129 | §4.4, Table 4 | 179 | -0.442 | D | C2A §3 (d30); FJ recomputation (VF T4/rscale:4) | copied; rounded to 3 decimals from the unrounded value | checked 2026-11-18 (FC L67) |
| A130 | §4.4, Table 4 | 179 | 0.99 | D | VP nisv_mean paired_up (0.9902); VF T4/rscale:4 | rounded from the 4-decimal value | checked 2026-11-18 (FC L67) |
| A131 | §4.4, Table 4 footnote | 181 | -0.0999 (-0.09992) | D | FJ (drive mean of paired d10 for biasdrift:3: -0.099921; VF T4/footnote); TS grid_long.csv delta -0.09992106; AS Table B footnote | recomputed from per-run rows (6 seeds -> 17 drive means -> mean); rounded to 4 decimals | checked 2026-11-27 |
| A132 | §4.4, Table 4 footnote | 181 | -0.10 | P | DES §6 and §12.2 (harm cut-off in the first, pre-pilot plan); FC L191 | copied | checked 2026-11-18 (FC L191) |
| A133 | §4.4, Fig. 4 caption | 185 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-18 (FC L46) |
| A134 | §4.4, Fig. 4 caption | 185 | 10 s, 30 s | P | figures/make_figs_A_extra.py fig3_heatmap | copied | checked 2026-11-18 (FC L97) |
| A135 | §4.4, Fig. 4 caption | 185 | 18 | P | TS stability.csv / grid_long.csv (3 harm x 3 visibility x 2 thresholds = 18); VF 4.4/18settings | copied (design) | checked 2026-11-18 (FC L41, L97) |
| A136 | §4.4, Fig. 4 caption | 185 | 0.4 | P | figures/make_figs_A_extra.py (vel >= 0.4); VP nisv_mean paired_up | copied (convention) | checked 2026-11-18 (FC L97) |
| A137 | §4.4 | 187 | 18 | P | TS stability.csv / grid_long.csv; VF 4.4/18settings (1368 = 76 x 18 rows) | computed: 3 x 3 x 2 | checked 2026-11-18 (FC L41) |
| A138 | §4.4 | 187 | 76 = 38 x 2 | D | TS stability.csv (76 rows, 38 levels); VF 4.4/76_48_28 | computed: 38 x 2 | checked 2026-11-18 (FC L40) |
| A139 | §4.4 | 187 | 18 | P | TS stability.csv / grid_long.csv | copied (n_same == 18) | checked 2026-11-18 (FC L41) |
| A140 | §4.4 | 187 | 76 | D | TS stability.csv; VF 4.4/76_48_28 | counted | checked 2026-11-18 (FC L40) |
| A141 | §4.4 | 187 | 48; 28 | D | TS stability.csv (status stable 48, boundary 28; 11-18 rerun with unrounded inputs, same totals as the 10-31 run in FC); VF 4.4/76_48_28 | counted | checked 2026-11-18 (FC L40) |
| A142 | §4.4 | 189 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-18 (FC L46) |
| A143 | §4.4 | 189 | -0.15 | P | TS stability.csv / grid_long.csv (harm cut-offs -0.05, -0.10, -0.15) | copied | checked 2026-11-18 (FC L41) |
| A144 | §4.4 | 189 | 0.0006 (0.001) | D | FJ (delay:0.5 d30 -0.15064; VF 4.4/delay_margin: margin 0.00064); C2A §3 (-0.151) | computed: \|d30\| - 0.15, rounded to 3 decimals | checked 2026-11-18 (FC L130) |
| A145 | §4.4 | 189 | offset 4, 8, 16 m | D | TS stability.csv (offset:4/8/16 T=10 harmful & invisible 18/18); VF 4.4 printed list | read | checked 2026-11-18 (FC L131) |
| A146 | §4.4 | 189 | two | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A (families transpose and yaw90, one level each) | counted | checked 2026-11-27 |
| A147 | §4.4 | 191 | Delta10 | D | C2A §3 | read | checked 2026-11-18 (FC L132) |
| A148 | §5 | 197 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-18 (FC L46) |
| A149 | §5 | 199 | 95% | P | VT thresholds.csv (one-sided 95% quantile); AS Section M | copied (design) | checked 2026-11-18 (FC L98) |
| A150 | §5 | 201 | 0.60 (0.598) | D | VP nisv_mean paired_up (delay:0.5 0.598); VF T4/delay:0.5 | rounded from 0.598 | checked 2026-11-18 (FC L140) |
| A151 | §5 | 201 | 0.13 (0.1275) | D | VP nisv_mean paired_up (delay:0.3 0.1275); Table 4 | rounded | checked 2026-11-18 (FC L140) |
| A152 | §5 | 201 | 0.0000 | D | VP nis_mean paired_up (all delay, IMU-gap and bias-drift levels are 0.0000, checked for every level); VF 5/pos_vel_onesided_zero | read | checked 2026-11-27 |
| A153 | §5 | 201 | 0.07 (0.0686) | D | VP nis_mean paired_two (qscale:0.1 0.0686) | rounded | checked 2026-11-18 (FC L35) |
| A154 | §5 | 201 | 0.54 / 0.02 | D | C2A §3 (lever:16 0.54); VP nisv_mean paired_up (0.0196); Table 4 | rounded | checked 2026-11-18 (FC L140) |
| A155 | §5, Fig. 5 caption | 205 | 0.02 | D | VP nisv_mean paired_up (lever:16 0.0196) | rounded | checked 2026-11-18 (FC L140) |
| A156 | §5, Fig. 5 caption | 205 | 95% | P | VT thresholds.csv; figures/make_figs_A_extra.py fig4 | copied (design) | checked 2026-11-18 (FC L98) |
| A157 | §5, Fig. 5 caption | 205 | 0.05 | P | figures/make_figs_A_extra.py fig4 (reference line) | copied (nominal level) | checked 2026-11-18 (FC L98) |
| A158 | §5 | 207 | 5% | P | VR (one-sided 95% quantile); AS Section M | copied (design) | checked 2026-11-18 (FC L197) |
| A159 | §5 | 207 | 0.05 | D | VR section (c): delay:0.5 q97.5=6.71: 0.05 [0.00, 0.13] | copied | checked 2026-11-18 (FC L138) |
| A160 | §5 | 207 | 0.86 | D | VR section (c): delay:0.5 q90=0.41: 0.86 [0.73, 0.96] | copied | checked 2026-11-18 (FC L138) |
| A161 | §5 | 209 | 4 of 17 | D | VR section (d) 'heavy drives (4)': 05-21-MTV-1, 05-29-MTV-1, 07-08-MTV-1, 09-04-SF-2; the other 13 have 0.000 in both directions; VF 5/4of17 | counted | checked 2026-11-18 (FC L38) |
| A162 | §5 | 209 | 0.40 to 0.76 | D | VR section (b): gap:2 with A-half threshold 1.196: 0.40, B-half 0.925: 0.76; VF 5/gap2_range | copied | checked 2026-11-18 (FC L142) |
| A163 | §6 | 215 | 10 s, 30 s | D | C2A §3 (see rows L148, L132) | read | checked 2026-11-18 (FC L132) |
| A164 | §6 | 217 | 0.09; 0.61 | D | C5 report.md 'Mechanism' (rho_A 0.092, rho_b1 0.607); result.json rho; VF 6/rho (0.0919, 0.6072) | rounded to 2 decimals | checked 2026-11-18 (FC L146) |
| A165 | §6 | 219 | lag 1 | P | scripts/c2_detectors_lib.py (detector ac1); DT 'Design' item (c): lag-1 autocorrelation of the standardised position innovation | copied (parameter) | checked 2026-11-27 |
| A166 | §6 | 219 | <= 0.10 (0.098) | D | DP power_all.csv pooled_two (w30max, ac1, lb10, bias_drift, bias_chi2 over delay and IMU-gap levels: max 0.098); DT §2; VF 6/best0.10 | rounded | checked 2026-11-18 (FC L143) |
| A167 | §6 | 219 | k = 3 | D | TS stability.csv (biasdrift:3 T=30 harmful & invisible 18/18); DT §2 (biasdrift:3 five statistics 0.00 to 0.02; velocity one-sided 0.03 in VP) | read | checked 2026-11-27 |
| A168 | §6 | 219 | 24 of 25 | D | SU §3 summary ('pooled power exactly 0: 25; of those still 0 within donor: 24'); VF 6/24of25; DT §3 (25 levels with nis_mean 0) | copied | checked 2026-11-18 (FC L145) |
| A169 | §6 | 219 | 0 | D | see previous row | copied | checked 2026-11-18 (FC L145) |
| A170 | §6 | 219 | 0 | D | see previous row | copied | checked 2026-11-18 (FC L145) |
| A171 | §6 | 219 | 0.00 | D | SU §4 and AS Table I1 (power 0 for gap:2 and gap:4 under the integral resampler) | copied | checked 2026-11-18 (FC L81) |
| A172 | §6 | 221 | k > 1 | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A (k = 1 is the only level at the Q-allowed size) | copied (reference value) | checked 2026-11-27 |
| A173 | §7 | 227 | 15 | P | src/coast/ekf.py header | copied | checked 2026-11-27 |
| A174 | §7 | 227 | Spearman 0.90 | D | C5 report.md ('Spearman correlation of the d30 ordering: 0.90') | read | checked 2026-11-18 (FC L137) |
| A175 | §7 | 227 | -0.054 vs -0.151 | D | C5 report.md (delay:0.5 d30 -0.054, original -0.151); VF 7/variant_delay_third (ratio 0.36) | computed: ratio of the two coverage changes, written as 'about a third' | checked 2026-11-18 (FC L137) |
| A176 | §7 | 229 | 8 | D | RT R_table.csv (dev2020, WLS-SPAN, ALL: 21 traces, 8 dates; pixel4 11 traces + pixel4xl 10 traces); VF 7/noise_pool | copied | checked 2026-11-27 |
| A177 | §7 | 229 | 17; 11 | D | FJ (17 drives; first 10 characters of the drive names give 11 distinct dates, VF 3.1/drives); AS Section N | counted | checked 2026-11-27 |
| A178 | §7 | 229 | 6 | D | FJ (seeds 1000-1005) | counted | checked 2026-11-18 (FC L109) |
| A179 | §7 | 231 | 102 | D | FJ; XSH seed_share_check.txt | counted | checked 2026-11-18 (FC L109) |
| A180 | §7 | 231 | 17 x 6 | D | FJ; XSH | counted | checked 2026-11-18 (FC L109) |
| A181 | §7 | 231 | 102 | D | FJ | counted | checked 2026-11-18 (FC L109) |
| A182 | §7 | 231 | 1.10 to 3.11 | D | XI intervals.csv (B_delta, 76 intervals, width_ratio 1.096 to 3.107, median 1.735); AS Section Q.2 Results; VF Q2/B_ratio_1.1_3.1 | computed: two-way interval width / drive-clustered interval width; rounded to 1 decimal | checked 2026-11-27 |
| A183 | §7 | 231 | four; two | D | XI intervals.csv: B_delta side changes delay:0.5 T30, colorR:15 T10, rscale:1.5 T30, gap:1 T30 (VF Q2/reading1); power intervals colorR:15 (position NIS) and the velocity log-ratio rule at k = 6 (VF Q2/reading3); AS Section Q.2 readings 1 and 3 | counted: intervals that lay wholly on one side of -0.10 (or 0.4) and now contain it | checked 2026-11-27 |
| A184 | §7 | 231 | [-0.204, -0.099] | D | XI intervals.csv (B_delta delay:0.5 T=30: drive-clustered [-0.197, -0.107], two-way [-0.204, -0.099]); XS crossed_se.csv (Holm p 0.2689 / 0.295 / 0.490) | read | checked 2026-11-27 |
| A185 | §7 | 231 | [+0.157, +0.382] | D | XI intervals.csv F2_posthoc row 1 (two-way interval [0.1568, 0.3823]); VF Q2/F2_0.270 | read | checked 2026-11-27 |
| A186 | §7 | 231 | six | D | FJ (seeds 1000-1005) | counted | checked 2026-11-27 |
| A187 | §7 | 233 | 28 of 76 | D | TS stability.csv; VF 4.4/76_48_28 | counted | checked 2026-11-18 (FC L40) |
| A188 | §7 | 233 | 4 of 17 | D | VR section (d) | counted | checked 2026-11-18 (FC L38) |
| A189 | §8 | 239 | 0.5 s | P | src/coast/c2.py FAULT_GRID (L54-66); AS Section A | copied | checked 2026-11-18 (FC L46) |

---

## Part 3. Supplement (Online Resource 1) by section

The supplement's tables are not re-listed here. Each section is mapped to the output files and scripts that produced its numbers. "Check" says how the section was verified: FC = 2026-11-18 fact check of supplement v8 (the v9 text of Sections A to O differs from v8 only in the places named in the last column); checked 2026-11-27 = checked on 2026-11-27. Rows marked *inferred* were matched by content, not by a pointer in the file.

| Section | Content | Output file(s) | Script(s) | Check, and what changed in v9 |
|---|---|---|---|---|
| A | Fault catalog, bias-drift amplitudes | GRID (levels, definitions); C2A §5f (amplitudes 0.0155 m/s2, 1.55e-4 rad/s and the k-scaled values); DES §12.3 (levels added after the pilot) | src/coast/c2.py; scripts/c2_analyze.py (§5f) | FC L152 (amplitudes), FC L33 (38 levels); "the bug found in an earlier version" wording only |
| B | Table B: all 38 levels (power, dNIS, Delta10, Delta30, Delta60, unhealed) | C2A §3 (copied by program); FJ for unrounded values | scripts/c2_analyze.py | FC L73 (228 values compared by program, no difference); v9 adds the dagger on bias drift k = 3, Delta10 (-0.100, unrounded -0.0999): checked 2026-11-27, VF T4/footnote |
| C | Baselines, R*, ratios, share of forks not self-healed (Tables C1-C3) | C2A §1, §5, §5d, §5e | scripts/c2_analyze.py | FC L74-L76 |
| D | Innovation-gate comparison | C2A §3, §5b, §5c | scripts/c2_analyze.py | FC L77 |
| E | Detector thresholds, split-half false alarms (Table E1), nominal test | C2A §2 (thresholds, split-half, last line: nominal-test rejection 0.98); FJ (stored run statistics, for the new sentence that all 100 rejections are on the low side) | scripts/c2_analyze.py; the low-side recomputation is in the internal check script (not published) | FC L78; the v9 sentence (all 100 rejections on the low side, none in the upper tail) was recomputed: checked 2026-11-27, VF 3.2/chi2_98 |
| F | F1: all 20 hypotheses (harm test) | C2A §6; XS crossed_se.csv (columns *_cluster reproduce the table) | scripts/c2_analyze.py; scripts/c2_crossed_se.py | FC L79; the 8 of 20 rejections re-confirmed: VF 4.1/F1_8of20 |
| G | Cut-off sensitivity of the Section 4.4 classification (Table G) | TS stability.csv, grid_long.csv, stability.md (unrounded rerun, 2026-11-18); earlier 10-31 run in runs/taxonomy_sens_20261031/ (rounded inputs) | scripts/taxonomy_sens_unrounded.py (classification functions of scripts/taxonomy_sensitivity.py; cell list from scripts/taxonomy_table.py) | FC L80 (10-31 run, 76 rows). Re-done 2026-11-27: all 38 rows x 2 outage lengths of Table G compared with TS (74 cells parsed and equal, the 2 tie cells of colored R 5 s read by hand: 9/18 against 9/18, main setting N-I), totals 48/28 and 23/15, 25/13: checked 2026-11-27. v9 changes: bias drift k = 3 at 10 s is now boundary, modal N-I, 12/18; colored R 5 s tie text |
| H | Pipeline validation, initialization rule, order of events | runs/g0_20261024_mounts/out_a and out_mut (g0_report.txt); research/phase3/stage4/PROGRESS.md and the commit history of the private repository (first commit 2026-10-25 07:00); both not published | scripts/g0.py (writes g0_report.txt); mapping of the other items inferred | FC L157, L159. The sentence on the 180-degree initial-yaw default has no output behind it (FC L15, L251; not repeated in the body) |
| I | IMU gaps, resampler, irregular timestamps (Table I1) | SU (§1, §1b, §4); runs/c2_supp_20261030/out/results_*.jsonl | scripts/c2_supp.py, c2_supp_lib.py, c2_supp_analyze.py | FC L81, L160 |
| J | Sensitivity to the R setting | C2A §4 and §5 | scripts/c2_analyze.py | FC L161 |
| K | Other detectors (Table K1), unpaired version | DT §1-§4; DP power_all.csv | scripts/c2_detectors.py, c2_detectors_lib.py, c2_detectors_analyze.py | FC L82, L162; body maximum 'best power 0.10 or less' re-checked: VF 6/best0.10 |
| L | Thresholds within the donor date | SU §3; DP donor_two column | scripts/c2_supp_analyze.py; scripts/c2_detectors_analyze.py | FC L163, L145; 24 of 25 re-confirmed: VF 6/24of25 |
| M | Velocity-innovation analysis (Table M1, thresholds, held-out false alarms, red-team) | VM; VR; VP; VT; runs/c2_velnis_20261031/tables/consistency.csv | scripts/c2_velnis.py, c2_velnis_lib.py, c2_velnis_analyze.py, c2_velnis_redteam.py | FC L83-L84, L164 |
| N | Filter, simulator, detector details | src/coast/c2.py, synth.py, ekf.py; RT (21 traces, 8 dates, 1.282 / 1.318 m, 0.107 / 0.110 m/s); DES §3, §12.7-§12.8 | none (code constants) | FC L165; v9 adds 'The 17 drives come from 11 recording dates' (checked 2026-11-27, VF 3.1/drives) and 'all Pixel 4/4XL' (checked 2026-11-27, RT: 11 + 10 traces) |
| O | Second-filter check (invalid): design, Tables O1-O4, rho, diagnosis, disclosures | C5 report.md, result.json; research/phase3/stage5/C5_DESIGN.md, C5_FREEZE_MANIFEST.json, c5_v1b_diagnosis_20261109.md | scripts/c5_build_kernel.py, c5_freeze.py, c5_run.py, c5_analyze.py | FC L85-L88, L166-L171 (O.9 items 3 and 5 only partly checked, FC L171) |
| P.1-P.3 | Reading depth of cited works, literature search, history of the analysis plan | no output file: process records (DES §10-§12, PROGRESS.md, commit history; PROGRESS.md and the history are not published) | none | not numeric; the dates and counts in P.3 follow Section H. Not checked against external sources (the cited works themselves were out of scope in FC §c.2) |
| P.4 | Code names and plain wording | none | none | no data numbers |
| P.5 | Further numbers supporting the main text | each statement repeats numbers of Sections C, E, F, G, M, K, L, O named in it | none | checked 2026-11-27: every one of the 81 distinct numeric tokens of P.5 also occurs elsewhere in the supplement (VF2); the two that differ in form (+0.87, +1.30) are the rounded 0.869 / 1.299 of Section O.7 |
| Q.1 | Seeds as a crossed factor: the 20 harm hypotheses (Table Q1), what a seed shares across drives | XS crossed_se.csv and report.md §0 (sharing table); XSH | scripts/c2_crossed_se.py; scripts/c2_seed_share_check.py | checked 2026-11-27 (new section). All 20 rows of Table Q1 (mean, both standard errors, three decisions with Holm p) agree with crossed_se.csv: VQ. Text numbers (ratio 0.95 to 2.76, 2.58 / 2.76, 1.83, 1.57, 1.47, 2.35, 2.09, 1.71; Satterthwaite df 2.6 to 15.4, df = 5 smaller for 14 of 20; seed p < 0.05 in 5; 8 of 20 rejected in all three versions): VF Q1/*, VF2 |
| Q.2 | Other drive-clustered intervals recomputed with drives and seeds resampled (Table Q2, readings 1-5) | XI intervals.csv (279 rows) and intervals_report.md | scripts/c2_crossed_intervals.py | checked 2026-11-27 (new section). All 25 rows of Table Q2 matched a row of intervals.csv on estimate, both intervals and width ratio: VQ. Text numbers (76 ratios 1.10 to 3.11, median 1.73; Fig. 3 bands 1.28 to 2.62; 25 / 41 / 10 intervals; four side changes; 89 of 105 power intervals; 32 comparisons 1.01 to 1.73, r = 0.97; endpoint deviation at most 0.03): VF Q2/*, VF2. Not re-derived: the 229 / 50 split of reproduced against printed values (taken from the script's own comparison) |

---

## Part 4. Numbers that need no source

Classification rule: a token is excluded only if it is a section, table or figure number; a citation year or dataset-year label; a label ("Online Resource 1", a phone model, a fault level that names a table row, an outage length that only names the result cell it belongs to); a nominal or mathematical constant (the 95% level, 5.991, the expected NIS of 2, the reference factor 1); or an identifier (licence version). Every design value, cut-off and count stays in Part 2. Not extracted by the pattern and needing no source: the exponent in T^3 (L148, the textbook growth of an unaided position variance, marked as an inference in the text) and the subscripts of the symbols Delta10 and Delta30 in running text.

| Category (no source needed) | Tokens |
|---|---|
| section number | 46 |
| table or figure number | 39 |
| label (Online Resource 1) | 36 |
| citation year | 30 |
| label (fault level naming a Table 4 row) | 12 |
| constant (nominal 95% level) | 7 |
| label (dataset or citation year) | 5 |
| label (outage length naming a quantity in a definition; the design values are in the rows of Section 3.1) | 4 |
| constant (expected NIS of a consistent filter) | 3 |
| constant (reference factor 1 of the Q scale) | 2 |
| constant (zero power, definition) | 2 |
| label (example of a point label) | 2 |
| label (column header Delta10 / Delta30) | 2 |
| constant (chi-squared 95% quantile for two degrees of freedom) | 1 |
| constant (nominal level of the region) | 1 |
| label ('1-sided' is a name) | 1 |
| label (phone model Pixel 4/4XL) | 1 |
| identifier (licence version, CC BY 4.0) | 1 |
| **Total excluded** | **195** |

---

## Part 5. Exceptions

### 5a. Numbers with no source, a mismatch, a rounding remark, or a weak source

No body number disagrees with its source. The rows below are every case where a reader could ask.

| L | Number | Problem | Detail |
|---|---|---|---|
| 148 | "2 to 3 m" (A070) | no source (declared inference) | The text says "We infer, without having measured it". No data file holds a phone-to-antenna distance; the gray band in Fig. 3 ends at 3.0 m, hard-coded in figures/make_figs_A.py L161. Listed as a number without a source, not as an error. |
| 189 | "by only 0.001" | rounding (up) | Unrounded margin of delay 0.5 s at T = 30 s past -0.15 is 0.00064 (FJ: Delta30 = -0.15064); 0.001 is that value to three decimals. Direction and meaning are right (FC L130 made the same remark). |
| 11, 31, 132 | "0.15 to 0.88" | rounding | Unrounded losses -0.1506 (delay 0.5 s) and -0.8808 (Q x0.1); same remark as FC L34. |
| 11, 31, 132, 201 | "7%", "0.07" | rounding | Maximum position-NIS power of the four kinds is 0.0686 (Q x0.1). 0.07 and 7% are that value to 2 digits; "at most" holds. |
| 168-179 (Table 4), 181 | bias drift k = 3, Delta10 = -0.100 | rounding at a cut-off | Unrounded -0.09992; the printed -0.100 would meet the -0.10 cut-off, the unrounded value does not. The footnote of v9 says so, and Fig. 4 and Table G use the unrounded value (this was an open point in FC §0, item 2; now resolved in the text). |
| 219 | "best power 0.10 or less" | rounding | Maximum over delay and IMU-gap levels of the five statistics is 0.098 (gap 4 s, bias-state statistic); 0.10 in the 2-decimal table (DT §2). |
| 251 | "the re-release of those drives in the 2022 competition" | weak (second-hand) source | Supported by the internal progress log (not published; it records that the development drives re-released in the 2022 competition carry a WlsPosition column) and by an internal record of the Kaggle data page read on 2026-11-19; the competition page was not re-read for this ledger. Not a number row; listed because FC L148 flagged it. The licence (CC BY 4.0) is an external fact. |

### 5b. Numbers that need unpublished per-run or third-party data to reproduce

Most of the aggregate outputs named in Part 2 are in this repository; the appendix lists the ones that are not. The numbers below can be copied from those aggregates but cannot be recomputed without the files in the right column.

| Numbers (body lines) | Depends on |
|---|---|
| Coverage changes, powers, baselines, thresholds: Table 4 (L168-179, L181), L11, L31, L99, L130, L132, L136, L138, L140, L142, L146, L148, L156, L158, L189 | Per-run rows of the formal run: runs/c2_formal_20261025/merged/results_formal.jsonl and results_base.jsonl (and, behind them, the simulated worlds that need the noise pool and trajectories below). The unrounded values (-0.09992, -0.15064, 0.0686, 98% = 100 of 102, 1.274) exist only there. |
| Velocity-channel powers and false alarms: Table 4 last column, L201, L205, L207, L209, L233 | runs/c2_velnis_20261031/out/results.jsonl (per-run velocity statistics); the red-team thresholds (halves of seeds 1000-1005 / 1006-1011) need the fault-free seed runs |
| Other statistics and donor thresholds: L219 | runs/c2_detectors_20261031/out/results.jsonl; runs/c2_supp_20261030/out/results_*.jsonl (resampler runs) |
| Classification stability: L187, L189, L233, Fig. 4 | grid_long.csv / stability.csv are derived from the two files above; recomputing them needs results_formal.jsonl and detectors/results.jsonl |
| Crossed-seed recomputation: L152, L231 (1.1 to 3.1, 1.3 to 2.6, four and two intervals, +0.270 interval) | results_formal.jsonl, results_base.jsonl, the velocity and second-filter per-run files (scripts/c2_crossed_intervals.py reads all of them; 2000 bootstrap replicates with a fixed seed); seed_share_check.txt needs the drive records of the formal run |
| Noise pool and trajectory statistics: L229 (8 dates, Pixel 4/4XL), L78 (the 17 drives) | RT R_table.csv is computed from the competition WLS positions minus the SPAN reference of the development drives (Kaggle GSDC data; the WLS solution comes from the 2022 re-release and is subject to that competition's rules; not redistributed). The simulator itself also needs these residuals as the donor blocks and the SPAN trajectories (GSDC 2020, CC BY 4.0). |
| Second-filter check: L217 (0.09, 0.61), L227 (Spearman, -0.054 against -0.151) | runs/c5_stage1_20261107 per-run results and the frozen regression reference research/phase3/stage5/c5_regress_ref.json; report.md and result.json are the aggregates |
| Design values (Table 2, L59, L76, L92, L93) | none: constants in src/coast/c2.py (FAULT_GRID, run_filter, Q_WIN, GAP_MEAN_INTERVAL); released with the code |

### 5c. Figures: plotting code and data

The draft references the files below; the `_v9` figures were redrawn on 2026-11-18/19. Programs write PDF and PNG into figures/paper_A. The program names run one lower than the figure numbers of the paper (program `fig0` = Fig. 1, `fig1` = Fig. 2, `fig2` = Fig. 3, `fig3` = Fig. 4, `fig4` = Fig. 5).

| Figure | File used by the draft | Plotting code | Data source |
|---|---|---|---|
| Fig. 1 (design) | figures/paper_A/fig0_design_v9.png (.pdf) | figures/make_figs_A_extra.py, function `fig0()` (run with argument `fig0`) | Hand-drawn boxes and text, no data file. The numbers written in it (60 s, 10 s and 30 s, 5.991, 95%, -0.10) are the design values of Part 2 (rows on L59, L68, L76). |
| Fig. 2 (coverage change against position-NIS power) | figures/paper_A/fig1_coverage_vs_nis_power.png (.pdf) | figures/make_figs_A.py, block "Fig 1" | C2A §3 (columns d10, d30 and the paired two-sided NIS power), read by the program from report_auto.md; cut-offs VIS = 0.4, HARM = -0.10 hard-coded |
| Fig. 3 (position-level severity) | figures/paper_A/fig2_position_level_severity_v9.png (.pdf) | figures/make_figs_A.py, block "Fig 2" (v9 legend wording; 2026-11-19) | C2A §3 (lever and offset rows, d10 and d30 with the drive-bootstrap bands); gray band 0.45 to 3 m hard-coded (inference). The wider bands of Section Q.2 are in the caption text only (XI) |
| Fig. 4 (classification heat map) | figures/paper_A/fig3_taxonomy_heatmap_v9.png (.pdf) | figures/make_fig4_v9.py, which calls `fig3_heatmap()` of figures/make_figs_A_extra.py with GRID pointed at the new grid | TS grid_long.csv (runs/taxonomy_sens_20261118/, unrounded; 18 settings per level and T) for colors and n/18; VP nisv_mean paired_up (triangles, power >= 0.4). The program asserts that its drawn counts equal the csv counts |
| Fig. 5 (velocity channel) | figures/paper_A/fig4_velocity_channel.png (.pdf) | figures/make_figs_A_extra.py, function `fig4()` | VP power_all.csv (nis_mean paired_two; nisv_mean paired_up) |
| Submission files | paper_A/submission_figs/Fig1-Fig5 (.eps and 600 dpi .tif) | scripts/export_submission_figs.py (reads the `![Fig. N](fig/<name>.png)` lines of draft_A_v9.md and converts the sibling .pdf with pdftocairo) | the five PDFs above; re-exported on 2026-11-27 at the journal's final size (174 mm wide, Fig. 3 at 84 mm), after all five figures were redrawn with larger lettering |

All five figures were redrawn on 2026-11-27 for the final size; only the layout and the lettering changed, and the text shown in the figures was compared before and after. Their data columns (C2A §3, VP) are the ones verified in Part 2.

---

## Appendix (public copy). Source paths named in this ledger that are not in this repository

**Manuscripts (not published)**

- `paper_A/draft_A_v9.md`
- `paper_A/submission_figs/Fig1-Fig5`
- `paper_A/supplement_A_v9.md`

**Process and design records not shipped**

- `research/phase3/stage4/C2_DESIGN.md`
- `research/phase3/stage4/PROGRESS.md`
- `research/phase3/stage4/TAXONOMY.md`

**Figure files written by the plotting scripts (generated into the git-ignored folder figures/paper_A)**

- `figures/paper_A/fig0_design_v9.png`
- `figures/paper_A/fig1_coverage_vs_nis_power.png`
- `figures/paper_A/fig2_position_level_severity_v9.png`
- `figures/paper_A/fig3_taxonomy_heatmap_v9.png`
- `figures/paper_A/fig4_velocity_channel.png`

**Per-run, per-trace or per-date files derived from competition or development data, not shipped by the data rule (`*.jsonl`, `rows.jsonl`, per-trace tables, per-date tables, `c5_regress_ref.json`, `local_raw`, truth files, the per-drive listing `seed_share_check.txt`)**

- `research/phase3/stage5/c5_regress_ref.json`
- `runs/c2_crossed_20261118/seed_share_check.txt`
- `runs/c2_detectors_20261031/out/results.jsonl`
- `runs/c2_formal_20261025/merged/results_base.jsonl`
- `runs/c2_formal_20261025/merged/results_formal.jsonl`
- `runs/c2_formal_20261025/posthoc/posthoc.md`
- `runs/c2_supp_20261030/out/results_*.jsonl`
- `runs/c2_velnis_20261031/out/results.jsonl`
- `runs/g0_20261024_mounts/out_a`

**Other summary reports of the working repository that were not selected for the release (not checked for per-trace or per-date content, so left out)**

- `runs/c2_detectors_20261031/detectors.md`
- `runs/c2_supp_20261030/supp.md`
- `runs/c2_velnis_20261031/redteam.md`
- `runs/c2_velnis_20261031/velnis.md`

**Further paths named above that are not shipped (added to this appendix when the paper-A copy was cut)**

- `research/phase3/stage5/c5_v1b_diagnosis_20261109.md` (process record of the second-filter check; named in Part 3, Section O)
- `runs/c2_formal_20261025/out_b/code/assets/R_table.csv` and `runs/c2_supp_20261030/assets/R_table.csv` (byte-identical copies of the shipped `runs/r_est_20261024/R_table.csv` in the working repository)
