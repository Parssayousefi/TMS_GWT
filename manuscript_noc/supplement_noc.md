# Supplementary material

## Pipeline validation, spatial coverage, and numerical parity

All 21 primary participants contributed complete four-scan frontal (fro) and active temporoparietal control (ctr) pairings (84 primary scans; 592 contiguous volumes = 740 s per scan at TR = 1.25 s). Of 138 total scans across the 23 released OpenNeuro ds001927 v2.1.0 participants, only two scans failed pre-outcome motion screening (s017 fro restpre: maximum axis rotation 3.50° > 3.15°; s022 ctr restpre: maximum axis translation 3.11 mm > 3.0 mm). Applying a stricter ≤ 0.20 mm mean-FD threshold retained the exact same 21 participants (84 scans), confirming that every analyzed run met stringent framewise-motion standards.

Enforcing ≥ 50% functional-mask voxel overlap across every required scan retained 347 of the 454 Schaefer-400 + Tian-54 parcels (76.4%; 60,031 unordered region pairs; median minimum coverage across the 347 retained parcels = 93.7%, interquartile range 77.3%–100.0%). Excluded parcels concentrated in susceptibility-prone orbitofrontal (LIM), inferior temporal, and ventral visual cortices rather than frontoparietal or dorsal subcortical territories. Intersecting this 347-region common graph with the frozen 235-region Human Connectome Project (HCP) synergistic global workspace mask (Luppi et al., 2024; Yousefi et al., 2026) retained 169 workspace regions (71.9% of 235), distributed across modules as 52 SUB (96.3% of 54 covered subcortical parcels), 39 DMN, 35 FPN, 19 VIS, 11 DAN, 9 VAN, 3 SMN, and 1 LIM. Comparing this fixed HCP workspace mask against an independently derived TMS pretreatment workspace (restpre participant-averaged synergy-minus-redundancy node-strength ranks; 178 regions) yielded 128 shared workspace regions (Dice = .738 overall; .656 across cortical parcels; .806 within FPN; .414 within DAN), confirming close baseline correspondence with Luppi et al. (2024) and Yousefi et al. (2026) while keeping treatment inference strictly anchored to the external HCP mask.

Across 504 empirical region-pair test cases, Python Gaussian minimum-mutual-information ΦID estimates matched the original MATLAB PhiIDFull implementation across all 16 ΦID atoms within 7.55 × 10⁻¹⁵ nats. Independent R reconstructions from regional participation coefficients reproduced all cached scan-level synergy PCs, redundancy PCs, and gateway/broadcaster/tie partitions (gateways + broadcasters + ties = 169 in every scan, maximum discrepancy 2.22 × 10⁻¹⁶).

## Complete eight-network role inventory

Table S1. Within-frontal and frontal-minus-control workspace role changes across all eight canonical modules (N = 21; 16-role family).

| Network (ROIs) | Role | Frontal change [95% CI] | FWER16 p | Site contrast [95% CI] (FWER16 p) |
| --- | --- | --- | --- | --- |
| VIS (19) | Broadcasters | -0.76 [-2.51, 0.99] | .978 | -0.52 [-3.37, 2.32] (p = 1.000) |
| VIS (19) | Gateways | +0.67 [-1.11, 2.44] | .991 | +0.48 [-2.36, 3.31] (p = 1.000) |
| SMN (3) | Broadcasters | +0.05 [-0.26, 0.35] | 1.000 | +0.24 [-0.26, 0.73] (p = .977) |
| SMN (3) | Gateways | -0.05 [-0.35, 0.26] | 1.000 | -0.24 [-0.73, 0.26] (p = .977) |
| DAN (11) | Broadcasters | -0.10 [-0.70, 0.51] | 1.000 | -0.43 [-1.45, 0.60] (p = .990) |
| DAN (11) | Gateways | +0.05 [-0.57, 0.67] | 1.000 | +0.33 [-0.66, 1.32] (p = .997) |
| VAN (9) | Broadcasters | -0.38 [-1.06, 0.30] | .877 | -0.29 [-1.40, 0.83] (p = 1.000) |
| VAN (9) | Gateways | +0.52 [-0.19, 1.24] | .677 | +0.38 [-0.78, 1.55] (p = .997) |
| LIM (1) | Broadcasters | +0.00 [0.00, 0.00] | 1.000 | -0.10 [-0.23, 0.04] (p = .848) |
| LIM (1) | Gateways | +0.00 [0.00, 0.00] | 1.000 | +0.10 [-0.04, 0.23] (p = .848) |
| FPN (35) | Broadcasters | -1.62 [-2.77, -0.47] | .053 | -1.86 [-4.92, 1.20] (p = .919) |
| FPN (35) | Gateways | +1.29 [0.09, 2.48] | .240 | +1.48 [-1.71, 4.66] (p = .979) |
| DMN (39) | Broadcasters | -0.90 [-2.04, 0.23] | .629 | -0.86 [-3.35, 1.64] (p = .995) |
| DMN (39) | Gateways | +0.90 [-0.21, 2.02] | .622 | +0.86 [-1.67, 3.38] (p = .996) |
| SUB (52) | Broadcasters | +5.10 [1.60, 8.59] | .046 | +3.76 [-1.80, 9.32] (p = .882) |
| SUB (52) | Gateways | -4.95 [-8.32, -1.59] | .046 | -3.52 [-9.00, 1.95] (p = .899) |

Note. Values are participant-level mean changes in region counts with marginal 95% t confidence intervals across all N = 21 eligible participants on the 347-region / 169-workspace graph (primary50_lag1). All FWER16 p values come from a single exact two-sided studentized sign-flip maximum-|t| test across all 16 outcomes simultaneously (2²¹ = 2,097,152 sign assignments). Parentheses after each module code give the number of eligible HCP workspace regions in that module (VIS = visual; SMN = somatomotor; DAN = dorsal attention; VAN = ventral attention; LIM = limbic; FPN = frontoparietal; DMN = default mode; SUB = subcortical). Summed across the seven cortical networks, within-frontal broadcasters changed by −3.71 regions and gateways by +3.38 regions, mirroring the subcortical shift (+5.10 broadcasters, −4.95 gateways).

## Anatomical decomposition of subcortical role switches

Table S2. Subcortical anatomical sub-structure and subdivision broadcaster shifts after frontal magnetic stimulation (N = 21).

| Subcortical structure (ROIs) | Baseline Br / Gw | Frontal Br change [95% CI] | Exact p (FWER5 p) | Site Br contrast [95% CI] (exact p) |
| --- | --- | --- | --- | --- |
| Thalamus (15) | 9.60 / 5.24 | +1.71 [0.01, 3.42] | .057 (.197) | +1.67 [-0.86, 4.19] (p = .198) |
|   Ventral thalamus, vTHA (9) | 5.52 / 3.38 | +1.29 [0.18, 2.39] | .032 (—) | +1.62 [-0.14, 3.38] (p = .079) |
|   Dorsal thalamus, dTHA (6) | 4.07 / 1.86 | +0.43 [-0.41, 1.26] | .359 (—) | +0.05 [-1.13, 1.23] (p = 1.000) |
| Striatum (20) | 11.71 / 8.17 | +1.71 [-0.34, 3.77] | .107 (.388) | +1.10 [-2.23, 4.42] (p = .514) |
|   Caudate, CAU (8) | 5.21 / 2.79 | +0.81 [-0.44, 2.06] | .220 (—) | +0.86 [-0.81, 2.53] (p = .327) |
|   Putamen, PUT (8) | 4.17 / 3.74 | +0.52 [-0.67, 1.72] | .411 (—) | +0.24 [-1.51, 1.99] (p = .822) |
|   Nucleus accumbens, NAc (4) | 2.33 / 1.64 | +0.38 [0.01, 0.75] | .076 (—) | +0.00 [-0.80, 0.80] (p = 1.000) |
| Hippocampus (10) | 7.17 / 2.79 | +1.29 [-0.13, 2.70] | .084 (.349) | +0.81 [-0.98, 2.60] (p = .390) |
| Amygdala (3) | 2.12 / 0.81 | +0.38 [-0.27, 1.03] | .298 (.748) | +0.52 [-0.44, 1.49] (p = .312) |
| Globus pallidus (4) | 3.52 / 0.48 | +0.00 [-0.43, 0.43] | 1.000 (1.000) | -0.33 [-0.88, 0.21] (p = .292) |

Note. The 52 covered SUB workspace regions are partitioned into the five major Tian scale-4 anatomical structures (Thalamus, Striatum, Hippocampus, Amygdala, Globus pallidus), with indented rows showing the ventral (vTHA) and dorsal (dTHA) thalamic subdivisions and the caudate (CAU), putamen (PUT), and nucleus accumbens (NAc) striatal subdivisions. Baseline Br / Gw gives pretreatment mean broadcaster and gateway counts averaged across fro restpre and ctr restpre. Exact p values use exact two-sided 2²¹ sign-flip tests; FWER5 p adjusts across the five major subcortical structures simultaneously (omitted as — for nested subdivisions to avoid double-counting). Corresponding within-frontal gateway changes were −1.67 (Thalamus), −1.62 (Striatum), −1.29 (Hippocampus), −0.29 (Amygdala), and −0.10 (Globus pallidus). Together, thalamus, striatum, and hippocampus accounted for +4.71 of the +5.10 new subcortical broadcasters (92.4%).

## Sensitivity analyses and whole-graph information measures

Participant s011 was retained in all primary N = 21 analyses because an exhaustive forensic audit identified zero acquisition, anatomical, motion, or numerical defects: across all six runs, s011 showed low framewise displacement (0.083–0.117 mm), zero high-FD frames in all four fro/ctr scans, complete ≥ 50% coverage across all 35 FPN workspace parcels (90.0%–96.0% mean FPN mask coverage), exact cached PID recomputation (0 discrepancy across 60,031 pairs), and the cohort's highest global-signal and cerebrospinal-fluid temporal signal-to-noise ratios in ctr restpost (547.6 and 278.7, rank 21/21). Split-half decomposition of s011 ctr restpost confirmed that its elevated FPN gateway count persisted across both halves of the 740 s scan (23 gateways in 0–370 s and 25 in 370–740 s, vs. 6 and 10 in ctr restpre), ruling out a transient motion spike or mid-scan artifact (ctr restpre showed standardized DVARS > 1.5 in 19.4% of frames despite 0.083 mm mean FD, a diagnostic signal-quality flag also exceeded by three other included participants). Because synergy PC spans a narrow empirical range (0.8520–0.8551 across the cohort), a modest continuous shift in s011 ctr restpost (+0.00160 in FPN synergy PC, −0.02292 in FPN redundancy PC) shifted mean FPN rank score by +69.0 ranks, flipping 20 of 35 FPN parcels from broadcasters to gateways (28 to 8 broadcasters; 7 to 27 gateways) and creating an extreme site-contrast outlier (modified robust z = +5.17 for broadcasters and −5.40 for gateways, outside 1.5-IQR Tukey fences).

Leaving out s011 (N = 20) and running all-N = 21 exact Wilcoxon signed-rank maximum-|Z| tests provide complementary sensitivity bounds (Table S3): within-frontal FPN and SUB switches remain family-wise significant under both checks, and removing s011's control-session leverage reveals family-wise significant FPN broadcaster reductions after frontal stimulation relative to both active temporoparietal control (−3.00 regions, four-role FWER p = .010, 16-role FWER p = .042) and occipital stimulation (−2.65 regions, four-role FWER p = .041), whereas SUB site contrasts remain null across every specification (FWER p ≥ .658).

Table S3. Sensitivity, continuous participation, secondary site, and whole-graph information checks.

| Specification and outcome | Contrast (N) | Estimate [95% CI / median] | FWER p (family) |
| --- | --- | --- | --- |
| Age/sex adjusted: FPN broadcasters | Frontal (21) | -1.62 [-2.81, -0.43] | .024 (4-role) |
| Age/sex adjusted: FPN broadcasters | Frontal−control (21) | -1.86 [-4.96, 1.25] | .421 (4-role) |
| Age/sex adjusted: SUB broadcasters | Frontal (21) | +5.10 [1.41, 8.78] | .070 (16-role) |
| Age/sex adjusted: SUB gateways | Frontal (21) | -4.95 [-8.50, -1.41] | .067 (16-role) |
| Excluding s011: FPN broadcasters | Frontal (20) | -1.75 [-2.92, -0.58] | .018 (4-role) / .039 (16-role) |
| Excluding s011: SUB broadcasters | Frontal (20) | +5.35 [1.70, 9.00] | .041 (16-role) |
| Excluding s011: SUB gateways | Frontal (20) | -5.15 [-8.67, -1.63] | .041 (16-role) |
| Excluding s011: FPN broadcasters | Frontal−control (20) | -3.00 [-5.02, -0.98] | .010 (4-role) / .042 (16-role) |
| Excluding s011: FPN broadcasters | Frontal−occipital (20) | -2.65 [-4.77, -0.53] | .041 (4-role) |
| Excluding s011: FPN gateways | Frontal−occipital (20) | +2.65 [0.53, 4.77] | .043 (4-role) |
| Wilcoxon signed-rank: FPN broadcasters | Frontal (21) | median -2.0 (14/2/5) | .028 (4-role; raw .012) |
| Wilcoxon signed-rank: FPN broadcasters | Frontal−control (21) | median -2.0 (14/1/6) | .078 (4-role; raw .038) |
| Wilcoxon signed-rank: SUB broadcasters | Frontal (21) | median +5.0 (5/2/14) | .019 (16-role; raw .003) |
| Wilcoxon signed-rank: SUB gateways | Frontal (21) | median -5.0 (15/0/6) | .028 (16-role; raw .004) |
| Continuous PC: FPN redundancy PC | Frontal (21) | -0.00512 [-0.01295, 0.00271] | .347 (2-PC) |
| Continuous PC: FPN synergy PC | Frontal (21) | +0.00032 [-0.00022, 0.00086] | .414 (2-PC) |
| Continuous PC: FPN redundancy PC | Frontal−control (21) | -0.01083 [-0.02510, 0.00343] | .247 (2-PC) |
| Continuous PC: FPN synergy PC | Frontal−control (21) | -0.00013 [-0.00106, 0.00081] | .952 (2-PC) |
| Continuous PC: SUB redundancy PC | Frontal (21) | +0.00432 [-0.00294, 0.01158] | .406 (2-PC) |
| Continuous PC: SUB synergy PC | Frontal (21) | +0.00020 [-0.00029, 0.00069] | .652 (2-PC) |
| Workspace mean redundancy PC | Frontal−control (21) | -0.00587 [-0.01540, 0.00367] | .616 (4-lit) |
| Workspace mean synergy PC | Frontal−control (21) | -0.00016 [-0.00111, 0.00078] | .994 (4-lit) |
| Revised integrated information ΦR (nats) | Frontal−control (21) | +0.00188 [-0.00637, 0.01013] | .864 (2-info) |
| Information storage (nats) | Frontal−control (21) | -0.01502 [-0.12774, 0.09770] | .951 (2-info) |
| Outside-workspace source synergy (nats) | Frontal−control (21) | -0.00363 [-0.04802, 0.04075] | .997 (3-info) |
| Secondary site: DAN gateways | Occipital−control (21) | +0.71 [0.17, 1.26] | .048 (4-gw) / .055 (8-role) |
| Coverage ≥80% (239 ROIs): FPN / SUB Br | Frontal (21) | -0.10 / -0.14 | 1.000 / 1.000 (16-role) |
| Lag 2 (2.5 s): FPN / SUB Br | Frontal (21) | -1.38 / +2.95 | .600 / .672 (16-role) |

Note. Parametric estimates report mean changes and marginal 95% t confidence intervals; Wilcoxon rows report sample medians with participant sign counts (negative / zero / positive changes) and exact 2²¹ signed-rank maximum-|Z| FWER p values (with uncorrected exact Wilcoxon p in parentheses). Freedman–Lane age/sex models center age and sex on cohort means (df = 18). Whole-graph revised integrated information (ΦR) and information storage are averaged across all 60,031 pairs on primary50_lag1; outside-workspace source synergy (str + stx + sty + sts) averages over pairs strictly outside the 169-region workspace. Secondary occipital contrasts use the six-run 343-region / 168-workspace common graph (secondary50_lag1). Stricter ≥ 80% parcel coverage (primary80_lag1) retains 239 parcels and 115 workspace regions (16 FPN, 6 DAN, 31 SUB), altering the spatial estimand as well as signal stringency.

## Head-motion diagnostics

Table S4. Retained-window head motion by condition, mean (SD) across N = 21 participants.

| Condition | Mean FD (mm) | High-FD frames (%) |
| --- | --- | --- |
| Frontal before | 0.126 (0.031) | 0.55 (1.10) |
| Frontal after | 0.117 (0.026) | 0.21 (0.46) |
| Control before | 0.126 (0.033) | 0.24 (0.34) |
| Control after | 0.117 (0.028) | 0.23 (0.44) |

Note. Each scan comprises 592 contiguous volumes (740 s); high-FD frames denote FD > 0.50 mm. Paired mean FD changed by −0.0082 mm (95% CI [−0.0156, −0.0009]) in the frontal session and −0.0090 mm ([−0.0216, +0.0036]) in the control session, yielding a near-zero frontal-minus-control FD difference of +0.0008 mm ([−0.0157, +0.0172]). Descriptive Spearman correlations with paired FD changes were ρ = .36 (within-frontal) and ρ = .15 (frontal-minus-control) for FPN broadcasters, and ρ = −.23 (within-frontal) and ρ = −.19 (frontal-minus-control) for SUB broadcasters. No continuous FD covariate was included in inferential models.

## Reproducibility and analysis chronology

The dated 26 November 2026 plan preceded ΦID outcome calculation and fixed the lag-1 (1.25 s), 50%-coverage graph and whole-graph ΦR and information storage family; the common spatial graph was frozen on 28 November; the 16-role eight-network inventory was executed on 29 November; and the focused cortical, subcortical sub-structure, Wilcoxon, and s011 leave-one-out sensitivity checks were added after inspecting the initial role distributions. Upstream preprocessing used fMRIPrep 23.2.1, CONN 25b (5 WM + 5 CSF native T1-segmented aCompCor, 12 motion regressors, linear detrending, 0.008–0.09 Hz bandpass, no global-signal regression), Schaefer-400 + Tian-54 parcellation, and rsHRF v2.5 deconvolution (order-3 gamma basis, 3× temporal upsampling, AR(1), 1-SD event threshold, 24-s window, localK = 2, 50-iteration Wiener deconvolution). Every statistical test, table cell, and figure in the manuscript and this supplement is regenerated end-to-end by notebooks/Manuscript_Analysis.ipynb (python setup/run_manuscript_notebook.py).
