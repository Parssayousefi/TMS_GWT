# Supplementary material

## Pipeline validation, spatial coverage, and numerical parity

All 21 primary participants contributed complete four-scan frontal (fro) and active temporoparietal control (ctr) pairings (84 primary scans; 592 contiguous volumes = 740 s per scan at TR = 1.25 s). Of 138 total scans across the 23 released OpenNeuro ds001927 v2.1.0 participants, only two scans failed pre-outcome motion screening (s017 fro restpre: maximum axis rotation 3.50° > 3.15°; s022 ctr restpre: maximum axis translation 3.11 mm > 3.0 mm). Applying a stricter ≤ 0.20 mm mean-FD threshold retained the exact same 21 participants (84 scans), confirming that every analyzed run met stringent framewise-motion standards.

Enforcing ≥ 50% functional-mask voxel overlap across every required scan retained 347 of the 454 Schaefer-400 + Tian-54 parcels (76.4%; 60,031 unordered region pairs; median minimum coverage across the 347 retained parcels = 93.7%, interquartile range 77.3%–100.0%). Excluded parcels concentrated in susceptibility-prone orbitofrontal (LIM), inferior temporal, and ventral visual cortices rather than frontoparietal or dorsal subcortical territories. Intersecting this 347-region common graph with the frozen 235-region Human Connectome Project (HCP) synergistic global workspace mask (Luppi et al., 2024; Yousefi et al., 2026) retained 169 workspace regions (71.9% of 235), distributed across modules as 52 SUB (96.3% of 54 covered subcortical parcels), 39 DMN, 35 FPN, 19 VIS, 11 DAN, 9 VAN, 3 SMN, and 1 LIM. Comparing this fixed HCP workspace mask against an independently derived TMS pretreatment workspace (restpre participant-averaged synergy-minus-redundancy node-strength ranks; 178 regions) yielded 128 shared workspace regions (Dice = .738 overall; .656 across cortical parcels; .806 within FPN; .414 within DAN), confirming close baseline correspondence with Luppi et al. (2024) and Yousefi et al. (2026) while keeping treatment inference strictly anchored to the external HCP mask.

Across 504 empirical region-pair test cases, Python Gaussian minimum-mutual-information ΦID estimates matched the original MATLAB PhiIDFull implementation across all 16 ΦID atoms within 7.55 × 10⁻¹⁵ nats. Independent R reconstructions from regional participation coefficients reproduced all cached scan-level synergy PCs, redundancy PCs, and gateway/broadcaster/tie partitions (gateways + broadcasters + ties = 169 in every scan, maximum discrepancy 2.22 × 10⁻¹⁶).

## Complete eight-network role inventory

Table S1. Within-frontal and frontal-minus-control workspace role changes across all eight canonical modules (N = 21; 16-role family).

{{TABLES1}}

Note. Values are participant-level mean changes in region counts with marginal 95% t confidence intervals across all N = 21 eligible participants on the 347-region / 169-workspace graph (primary50_lag1). All FWER16 p values come from a single exact two-sided studentized sign-flip maximum-|t| test across all 16 outcomes simultaneously (2²¹ = 2,097,152 sign assignments). Parentheses after each module code give the number of eligible HCP workspace regions in that module (VIS = visual; SMN = somatomotor; DAN = dorsal attention; VAN = ventral attention; LIM = limbic; FPN = frontoparietal; DMN = default mode; SUB = subcortical). Summed across the seven cortical networks, within-frontal broadcasters changed by −3.71 regions and gateways by +3.38 regions, mirroring the subcortical shift (+5.10 broadcasters, −4.95 gateways).

## Anatomical decomposition of subcortical role switches

Table S2. Subcortical anatomical sub-structure and subdivision broadcaster shifts after frontal magnetic stimulation (N = 21).

{{TABLES2}}

Note. The 52 covered SUB workspace regions are partitioned into the five major Tian scale-4 anatomical structures (Thalamus, Striatum, Hippocampus, Amygdala, Globus pallidus), with indented rows showing the ventral (vTHA) and dorsal (dTHA) thalamic subdivisions and the caudate (CAU), putamen (PUT), and nucleus accumbens (NAc) striatal subdivisions. Baseline Br / Gw gives pretreatment mean broadcaster and gateway counts averaged across fro restpre and ctr restpre. Exact p values use exact two-sided 2²¹ sign-flip tests; FWER5 p adjusts across the five major subcortical structures simultaneously (omitted as — for nested subdivisions to avoid double-counting). Corresponding within-frontal gateway changes were −1.67 (Thalamus), −1.62 (Striatum), −1.29 (Hippocampus), −0.29 (Amygdala), and −0.10 (Globus pallidus). Together, thalamus, striatum, and hippocampus accounted for +4.71 of the +5.10 new subcortical broadcasters (92.4%).

## Sensitivity analyses and whole-graph information measures

Participant s011 was retained in all primary N = 21 analyses because an exhaustive forensic audit identified zero acquisition, anatomical, motion, or numerical defects: across all six runs, s011 showed low framewise displacement (0.083–0.117 mm), zero high-FD frames in all four fro/ctr scans, complete ≥ 50% coverage across all 35 FPN workspace parcels (90.0%–96.0% mean FPN mask coverage), exact cached PID recomputation (0 discrepancy across 60,031 pairs), and the cohort's highest global-signal and cerebrospinal-fluid temporal signal-to-noise ratios in ctr restpost (547.6 and 278.7, rank 21/21). Split-half decomposition of s011 ctr restpost confirmed that its elevated FPN gateway count persisted across both halves of the 740 s scan (23 gateways in 0–370 s and 25 in 370–740 s, vs. 6 and 10 in ctr restpre), ruling out a transient motion spike or mid-scan artifact (ctr restpre showed standardized DVARS > 1.5 in 19.4% of frames despite 0.083 mm mean FD, a diagnostic signal-quality flag also exceeded by three other included participants). Because synergy PC spans a narrow empirical range (0.8520–0.8551 across the cohort), a modest continuous shift in s011 ctr restpost (+0.00160 in FPN synergy PC, −0.02292 in FPN redundancy PC) shifted mean FPN rank score by +69.0 ranks, flipping 20 of 35 FPN parcels from broadcasters to gateways (28 to 8 broadcasters; 7 to 27 gateways) and creating an extreme site-contrast outlier (modified robust z = +5.17 for broadcasters and −5.40 for gateways, outside 1.5-IQR Tukey fences).

Leaving out s011 (N = 20) and running all-N = 21 exact Wilcoxon signed-rank maximum-|Z| tests provide complementary sensitivity bounds (Table S3): within-frontal FPN and SUB switches remain family-wise significant under both checks, and removing s011's control-session leverage reveals family-wise significant FPN broadcaster reductions after frontal stimulation relative to both active temporoparietal control (−3.00 regions, four-role FWER p = .010, 16-role FWER p = .042) and occipital stimulation (−2.65 regions, four-role FWER p = .041), whereas SUB site contrasts remain null across every specification (FWER p ≥ .658).

Table S3. Sensitivity, continuous participation, secondary site, and whole-graph information checks.

{{TABLES3}}

Note. Parametric estimates report mean changes and marginal 95% t confidence intervals; Wilcoxon rows report sample medians with participant sign counts (negative / zero / positive changes) and exact 2²¹ signed-rank maximum-|Z| FWER p values (with uncorrected exact Wilcoxon p in parentheses). Freedman–Lane age/sex models center age and sex on cohort means (df = 18). Whole-graph revised integrated information (ΦR) and information storage are averaged across all 60,031 pairs on primary50_lag1; outside-workspace source synergy (str + stx + sty + sts) averages over pairs strictly outside the 169-region workspace. Secondary occipital contrasts use the six-run 343-region / 168-workspace common graph (secondary50_lag1). Stricter ≥ 80% parcel coverage (primary80_lag1) retains 239 parcels and 115 workspace regions (16 FPN, 6 DAN, 31 SUB), altering the spatial estimand as well as signal stringency.

## Head-motion diagnostics

Table S4. Retained-window head motion by condition, mean (SD) across N = 21 participants.

{{TABLES4}}

Note. Each scan comprises 592 contiguous volumes (740 s); high-FD frames denote FD > 0.50 mm. Paired mean FD changed by −0.0082 mm (95% CI [−0.0156, −0.0009]) in the frontal session and −0.0090 mm ([−0.0216, +0.0036]) in the control session, yielding a near-zero frontal-minus-control FD difference of +0.0008 mm ([−0.0157, +0.0172]). Descriptive Spearman correlations with paired FD changes were ρ = .36 (within-frontal) and ρ = .15 (frontal-minus-control) for FPN broadcasters, and ρ = −.23 (within-frontal) and ρ = −.19 (frontal-minus-control) for SUB broadcasters. No continuous FD covariate was included in inferential models.

## Reproducibility and analysis chronology

The dated 26 November 2026 plan preceded ΦID outcome calculation and fixed the lag-1 (1.25 s), 50%-coverage graph and whole-graph ΦR and information storage family; the common spatial graph was frozen on 28 November; the 16-role eight-network inventory was executed on 29 November; and the focused cortical, subcortical sub-structure, Wilcoxon, and s011 leave-one-out sensitivity checks were added after inspecting the initial role distributions. Upstream preprocessing used fMRIPrep 23.2.1, CONN 25b (5 WM + 5 CSF native T1-segmented aCompCor, 12 motion regressors, linear detrending, 0.008–0.09 Hz bandpass, no global-signal regression), Schaefer-400 + Tian-54 parcellation, and rsHRF v2.5 deconvolution (order-3 gamma basis, 3× temporal upsampling, AR(1), 1-SD event threshold, 24-s window, localK = 2, 50-iteration Wiener deconvolution). Every statistical test, table cell, and figure in the manuscript and this supplement is regenerated end-to-end by notebooks/Manuscript_Analysis.ipynb (python setup/run_manuscript_notebook.py).
