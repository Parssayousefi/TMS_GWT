# Supplementary material

## Quality and numerical verification

The same 21 participants contributed all frontal/control contrasts. Two of 138 scans failed motion screening, excluding s017 and s022 from complete pairing. A 0.20-mm mean-FD gate retained the same sample and supplies no independent evidence against residual motion effects. Common 50% and 80% coverage graphs contain 347/169 and 239/115 total/workspace regions, respectively. Missing parcels were excluded, not filled with zeros.

s011 remained included despite a large control-session role change. All required scans passed QC; diagnostic review found no scan-identity or calculation error. Recomputing every cached pairwise estimate matched the stored results. Across 504 empirical cases, all 16 atoms matched original MATLAB within 7.55 × 10⁻¹⁵ nats. Independent checks reproduced role partitions, paired contrasts, and focused maximum-t results. Calculation agreement does not establish artifact-free signals.

## Focused sensitivity results

Table S1. FPN broadcaster estimates and marginal 95% confidence intervals.

{{TABLES1}}

Note. N = 21; units are region counts. Each p value uses the four-role maximum-t family (FPN/DAN gateways and broadcasters). Age/sex inference uses nuisance-residual sign flips and is approximate. Coverage and lag change separately. FPN denominators are 35 except at 80% coverage (16). Site contrast is frontal minus control change. Overlapping marginal intervals do not test differences between specifications.

## Additional analyses and motion diagnostics

Table S2. Secondary results and correction families.

{{TABLES2}}

Note. All p values use two-sided maximum-t correction. The eight-network × two-role sensitivity family gives p = .053 for the within-frontal FPN broadcaster decrease (−1.62 regions), versus p = .021 for the focused FPN/DAN family. The result therefore does not meet the 5% FWER threshold across all networks. Overlapping families are not independent confirmations. Outside source synergy is str + stx + sty + sts, distinct from Φ/ΦR. The occipital graph has 343 regions and 168 workspace regions; its DAN estimate becomes zero at 80% coverage and negative at lag two. Conditional-null normalization was not evaluated.

Table S3. Retained-window motion by condition, mean (SD).

{{TABLES3}}

Note. N = 21 per row; 592 contiguous volumes per scan. High FD means >0.50 mm. Frontal FD change was −0.0082 mm, 95% CI [−0.0156, −0.0009]; frontal-minus-control FD change was +0.0008 mm [−0.0157, 0.0172]. Spearman associations with matched broadcaster changes were .36 and .15, respectively. These are descriptive diagnostics, not evidence that motion is absent or causal. No continuous-motion covariate was fitted; all eligible participants remain included.

## Workspace correspondence and coverage

Figure S1. (A) Percentage of eligible regions within each network assigned to the fixed HCP workspace or independently estimated TMS baseline workspace on the same 347-region graph. Pretreatment frontal/control matrices were averaged within participant before group averaging. Baseline and reference masks contain 178 and 169 regions, with 128 shared (Dice = .738; cortex-only .656; FPN .806; DAN .414). Only the external mask defines outcome-analysis membership. (B) Distribution of each parcel's minimum functional-mask coverage across all 84 required scans. Vertical lines show the planned 50% and 80% thresholds. Individual parcel identities, fractions, network labels, and memberships accompany Supplementary Data 1. Overlap and coverage summaries are descriptive. VIS = visual; SMN = somatomotor; DAN = dorsal attention; VAN = salience/ventral attention; LIM = limbic; FPN = frontoparietal; DMN = default mode; SUB = subcortical.

{{FIGURES1}}

## Reproducibility and analysis chronology

The 26 November plan preceded PID outcomes and specified lag one and the 50% graph, with lag two and 80% sensitivity checks. The common graph was frozen on 28 November; the 29 November full role inventory preceded the 30 November focused family and frontal-only exploration. The added 16-role within-frontal check uses saved participant contrasts and the unchanged exact maximum-t procedure. The full inventory, chronology records, motion summaries, coverage table, processing configuration, and relevant code are included in Supplementary Data 1.

The configuration specifies rsHRF v2.5 order-3 gamma functions, 3-fold temporal upsampling, AR(1) fitting, 1-SD event threshold, 24-s response length, localK = 2, onset-search indices fix(4/dt):fix(8/dt), dt = 1.25/3 s, and 50-iteration Wiener deconvolution with toolbox defaults. Denoising preceded parcellation and deconvolution. Fixed atlas/module/workspace identities and source hashes permit exact reconstruction. Upstream imaging still requires the public data and stated software; no private psychedelic data are included.
