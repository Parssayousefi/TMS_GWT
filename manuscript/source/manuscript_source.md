# Cortico-subcortical redistribution of global workspace roles after frontal magnetic stimulation

{{FRONTMATTER}}

## Abstract

Classic psychedelics and non-invasive brain stimulation perturb large-scale brain communication, yet standard functional connectivity cannot separate redundant sharing from synergistic integration. Whether prefrontal stimulation expands cortical gateways like psychedelics or redistributes communication roles across cortico-subcortical circuits remains unknown. Using integrated information decomposition (ΦID), we analyzed paired pre- and post-stimulation resting-state functional magnetic resonance imaging in 21 healthy adults undergoing counterbalanced 1 Hz repetitive transcranial magnetic stimulation over left dorsoanterior prefrontal cortex, occipital pole, and an active superior temporal gyrus control site. Across a 347-region common graph with 169 Human Connectome Project workspace regions, nodes were classified as gateways or broadcasters from within-workspace ranks of synergy and redundancy participation coefficients (PCs). Frontal stimulation did not alter whole-graph revised integrated information (ΦR) or information storage relative to control stimulation. Instead, frontal stimulation triggered a reciprocal cortico-subcortical role switch: frontoparietal network (FPN) broadcasters decreased by 1.62 regions (95% CI [−2.77, −0.47]; four-role FWER p = .021), whereas subcortical (SUB) broadcasters increased by 5.10 ([+1.60, +8.59]; 16-role p = .046) and SUB gateways decreased by 4.95 (p = .046), driven by thalamic, striatal, and hippocampal nuclei. Full-sample site contrasts were inconclusive (FPN p = .429; SUB p = .882), but leave-one-out sensitivity excluding one control-session outlier (N = 20) confirmed both within-frontal switches (16-role p ≤ .041) and revealed site-specific FPN broadcaster reductions versus control (p = .010) and occipital (p = .041) stimulation. Focal prefrontal inhibition thus rebalances cortico-subcortical workspace roles without psychedelic-like global participation expansion.

Keywords: transcranial magnetic stimulation; integrated information decomposition; synergistic global workspace; frontoparietal network; thalamus; subcortex; synergy; redundancy

## Introduction

Pharmacological psychedelics desynchronize cortical and subcortical networks [@siegel2024], and repetitive transcranial magnetic stimulation (rTMS) modulates resting-state connectivity across distributed circuits [@beynel2020]. Comparing these perturbations requires metrics that separate *how* information is shared from *how much* regions correlate, because conventional functional connectivity collapses redundant dissemination, synergistic integration, and cortico-subcortical trade-offs onto one scale [@luppi2022; @mediano2025].

Global Neuronal Workspace Theory posits that conscious access relies on distributed frontoparietal hubs that gather specialized inputs and broadcast integrated signals brain-wide [@dehaene1998; @mashour2020]. Partial information decomposition [@williams2010] and its dynamical extension, integrated information decomposition (ΦID) [@mediano2025], formalize these operations in Gaussian time series [@barrett2015] by splitting time-lagged mutual information into persistent redundancy—equally recoverable from either source—and persistent synergy—complementary information available only jointly [@mediano2025; @luppi2022]. Using eight-module graph participation coefficients (PCs) [@guimera2005], Luppi et al. mapped a synergistic global workspace in resting-state fMRI whose *gateways* rank higher in synergy PC than redundancy PC, whereas *broadcasters* show the opposite pattern [@luppi2024]. Gateway integration collapses in anesthesia and disorders of consciousness and recovers upon awakening [@luppi2024].

Applying this ΦID taxonomy across six psychoactive drug conditions, Yousefi et al. showed that classic serotonin-2A (5-HT₂A) psychedelics—lysergic acid diethylamide (LSD), psilocybin, and mescaline—increased gateway counts in frontoparietal (FPN) and dorsal attention (DAN) networks while elevating workspace-mean redundancy PC across all conditions and synergy PC in three of four classic-psychedelic conditions [@yousefi2026]. Those shifts parallel LSD-induced 5-HT₂A-dependent sensory-somatomotor thalamocortical hyperconnectivity and associative uncoupling [@preller2018] alongside altered cortico-striato-thalamo-cortical (CSTC) effective connectivity [@preller2019].

Low-frequency (1 Hz) rTMS offers a focal perturbation to test whether prefrontal inhibition evokes comparable reorganization [@rossi2021]. Although 1 Hz rTMS is conventionally inhibitory proximally, active rTMS predominantly alters resting-state connectivity outside the stimulated network [@beynel2020]. Prefrontal TMS modulates fronto-striatal coupling and caudate dopamine release [@alkhasli2019; @strafella2001], and Castrillon et al. showed that 1 Hz rTMS over left dorsoanterior prefrontal cortex—unlike occipital or superior temporal gyrus stimulation—broadly uncoupled cortical networks [@castrillon2020]. Because prefrontal hubs anchor CSTC loops [@haber2010], dampening prefrontal nodes could either expand cortical gateways via broadened synergy PC like psychedelics, or induce a zero-sum cortico-subcortical trade-off as subcortical relays gain broadcaster rank.

We therefore applied the Luppi and Yousefi ΦID pipeline [@luppi2024; @yousefi2026] to paired pre- and post-stimulation fMRI from Castrillon et al. [@dataset2019; @castrillon2020]. Following a dated chronology, we tested whole-graph revised integrated information (ΦR) and information storage alongside FPN, DAN, and eight-network roles, decomposed subcortical shifts across thalamic, striatal, hippocampal, pallidal, and amygdalar nuclei, and evaluated active-site contrasts and outlier sensitivity.

## Method

### Dataset and participants

We reanalyzed OpenNeuro dataset ds001927 (v2.1.0), comprising 23 healthy adults who completed counterbalanced frontal, occipital, and active control 1 Hz rTMS-fMRI sessions on separate days [@dataset2019; @castrillon2020]. Resting-state fMRI (600 volumes, repetition time [TR] = 1.25 s, eyes open) was acquired before and ~6 minutes after 20 minutes of neuronavigated left-hemispheric 1 Hz rTMS (1,200 pulses, 100% resting motor threshold) targeting individualized dorsoanterior prefrontal cortex (frontal), occipital pole (occipital), or superior temporal gyrus (active control) [@castrillon2020]. Retaining participants whose four frontal and control scans all passed pre-outcome quality control yielded N = 21 adults (12 female, 9 male; mean age = 25.48 years, SD = 3.25, range = 19–32; unit of inference = participant; no subjective ratings released).

### Preprocessing, common graph, and workspace reference

Matching Luppi et al. [@luppi2024] and Yousefi et al. [@yousefi2026], data were preprocessed with fMRIPrep 23.2.1 (2-mm MNI152NLin2009cAsym; no slice-timing or field-map correction due to absent metadata) [@esteban2019]. After dropping eight initial volumes, contiguous 592-volume (740 s) runs were screened (mean framewise displacement [FD] ≤ 0.30 mm; ≤ 20% frames with FD > 0.50 mm; translation ≤ 3.0 mm; rotation ≤ 3.15°; ≥ 480 s uncensored) [@power2012], excluding two scans and two participants (s017, s022; strict ≤ 0.20 mm mean-FD screening retained the same 21 participants). CONN 25b regressed five white-matter and five cerebrospinal-fluid native T1 aCompCor components, 12 motion parameters, and linear trends with 0.008–0.09 Hz filtering and no global-signal regression or smoothing [@whitfield2012; @behzadi2007; @ciric2017]. Time series were extracted across the 454-region Schaefer-400 seven-network cortex—visual (VIS), somatomotor (SMN), dorsal attention (DAN), ventral attention (VAN), limbic (LIM), frontoparietal (FPN), and default mode (DMN)—plus Tian scale-4 subcortex (SUB; 54 regions across thalamus, striatum, hippocampus, globus pallidus, and amygdala) [@schaefer2018; @tian2020] and deconvolved with rsHRF v2.5 [@wu2013; @yousefi2026] (Supplementary Information §1, §6).

To prevent signal dropout from mimicking treatment effects, we froze a single common graph requiring ≥ 50% functional-mask overlap across all 84 primary scans (347 regions; 60,031 pairs). Workspace membership was projected without re-estimation from the external 235-region Human Connectome Project (HCP) synergistic global workspace mask [@luppi2024; @yousefi2026], retaining 169 workspace regions (35 FPN, 11 DAN, 39 DMN, 19 VIS, 9 VAN, 3 SMN, 1 LIM, 52 SUB) and validated descriptively against a pretreatment TMS baseline workspace.

### Integrated information decomposition and statistical inference

Gaussian minimum-mutual-information ΦID at lag 1 (1.25 s) quantified pairwise *revised integrated information* (ΦR) and *information storage* in nats across all 60,031 pairs [@williams2010; @barrett2015; @mediano2025; @luppi2024]. Persistent synergy and redundancy matrices supplied node-level *synergy PC* and *redundancy PC* across the eight modules (Pᵢ = 1 − Σₘ₌₁⁸ [κᵢₘ/kᵢ]², self-connections excluded) [@guimera2005]. Within the 169-region workspace, nodes with higher synergy PC rank than redundancy PC rank were classified as *gateways*, opposite ranks as *broadcasters*, and equal average ranks as *ties* [@luppi2024; @yousefi2026]. Subcortical shifts were partitioned across Tian scale-4 structures and subdivisions [@tian2020]. Conditional-null normalization was not applied [@liardi2025; @blackburne2026].

Paired within-frontal and frontal-minus-control contrasts were tested via exact two-sided studentized sign-flip maximum-|t| tests across all 2²¹ = 2,097,152 sign assignments [@winkler2014], reporting mean changes, marginal 95% t confidence intervals, and family-wise error rate (FWER) p values for the pre-specified whole-graph (2 tests) and literature (4 tests) families alongside outcome-informed exploratory four-role cortical (FPN/DAN) and 16-role eight-network families (chronology in Supplementary Information §6). Sensitivity analyses evaluated Freedman–Lane age/sex adjustment (df = 18) [@winkler2014], leave-one-out exclusion of s011 (N = 20, exact 2²⁰ sign flips across frontal, control, and occipital contrasts), all-N = 21 exact Wilcoxon signed-rank maximum-|Z| tests, continuous FPN and SUB PC families, occipital (343 regions), outside-workspace synergy, ≥ 80% coverage (239 regions), lag-2 (2.5 s), and FD Spearman (ρ) checks.

## Results

### Baseline validation and whole-graph information measures

Validating pipeline fidelity against Luppi et al. [@luppi2024] and Yousefi et al. [@yousefi2026], Python ΦID estimates matched the reference MATLAB PhiIDFull solver within 7.55 × 10⁻¹⁵ nats across 504 empirical cases, cached regional role partitions reproduced identically, and the 347-region common graph (76.4% of atlas; 169/235 HCP workspace regions) overlapped substantially with an independently derived pretreatment TMS workspace (178 regions, 128 shared; overall Dice = .738, cortex-only .656, FPN .806, DAN .414; Supplementary Information §1). Frontal stimulation did not alter whole-graph revised integrated information (ΦR: +0.00188 nats, 95% CI [−0.00637, +0.01013], FWER p = .864) or information storage (−0.01502 nats, [−0.12774, +0.09770], FWER p = .951) relative to active control stimulation (Supplementary Table S3).

### Reciprocal frontoparietal and subcortical workspace role switches

Within the frontal session, workspace roles shifted reciprocally between frontoparietal cortex and subcortex (Figures 1 and 2A; Table 1). Mean FPN broadcasters decreased by 1.62 regions from 29.29 to 27.67 (−4.63 percentage points of 35 FPN workspace regions; [−2.77, −0.47], four-role FWER p = .021; 16-role FWER p = .053), while FPN gateways rose by 1.29 from 5.62 to 6.90 ([+0.09, +2.48], four-role FWER p = .100; ties +0.33). DAN counts were unchanged (−0.10 broadcasters, p = .978; +0.05 gateways, p = 1.000).

Across the full 16-role eight-network inventory, this cortical reduction was mirrored by an opposite, family-wise significant switch in the 52-region subcortical (SUB) workspace module (30.8% of workspace; Table 1, Supplementary Table S1). After frontal stimulation, SUB broadcasters increased by 5.10 regions from 32.14 to 37.24 (+9.80 percentage points; [+1.60, +8.59], exact p = .0059, 16-role FWER p = .046) and SUB gateways decreased by 4.95 from 19.38 to 14.43 (−9.52 percentage points; [−8.32, −1.59], exact p = .0058, 16-role FWER p = .046). Summed across all seven cortical networks, broadcasters changed by −3.71 (FPN −1.62, DMN −0.90, VIS −0.76, VAN −0.38, DAN −0.10, SMN +0.05, LIM 0.00) and gateways by +3.38, confirming a coupled cortico-subcortical trade-off.

### Subcortical anatomical sub-regions and participation components

Decomposing the 52 SUB workspace regions across the five Tian scale-4 structures localized the +5.10 broadcaster gain to thalamo-striato-hippocampal relays (Figure 2C; Supplementary Table S2). Thalamus (15 regions) gained +1.71 broadcasters ([+0.01, +3.42], exact p = .057, five-structure FWER p = .197; −1.67 gateways), led by ventral thalamus (vTHA, 9 regions: +1.29, [+0.18, +2.39], exact p = .032; dorsal thalamus dTHA, 6 regions: +0.43, exact p = .359). Striatum (20 regions) gained +1.71 broadcasters ([−0.34, +3.77], exact p = .107; caudate +0.81, putamen +0.52, nucleus accumbens +0.38, exact p = .076) and hippocampus (10 regions) gained +1.29 ([−0.13, +2.70], exact p = .084), whereas amygdala (+0.38, p = .298) and globus pallidus (0.00, p = 1.000) changed minimally. Together, thalamus, striatum, and hippocampus accounted for 92.4% (+4.71/5.10) of new subcortical broadcasters.

Unlike classic psychedelics [@yousefi2026], frontal-versus-control stimulation altered neither workspace-mean redundancy PC (−0.00587, FWER p = .616) nor synergy PC (−0.00016, p = .994; Supplementary Table S3). Within-frontal continuous shifts in FPN redundancy PC (−0.00512, p = .347), FPN synergy PC (+0.00032, p = .414), SUB redundancy PC (+0.00432, p = .406), and SUB synergy PC (+0.00020, p = .652) were small and individually non-significant, indicating that discrete switches arose from opposing relative rank movements.

### Stimulation-site contrasts and sensitivity analyses

In the full sample (N = 21), direct frontal-minus-control contrasts had wide intervals crossing zero for FPN broadcasters (−1.86, [−4.92, +1.20], four-role FWER p = .429; control +0.24), FPN gateways (+1.48, p = .592), SUB broadcasters (+3.76, [−1.80, +9.32], 16-role FWER p = .882; control +1.33), and SUB gateways (−3.52, p = .899; Figure 2B, Table 1), though neither control nor occipital sessions showed within-session switches (16-role FWER p ≥ .842; Supplementary Table S3).

Trajectory inspection (Figure 1B) revealed one participant (s011) who passed every quality gate, tSNR check, and split-half stability test (Supplementary Information §4) yet shifted from 28 to 8 FPN broadcasters during active control stimulation (site-contrast modified robust z = +5.17 and −5.40). Leave-one-out sensitivity excluding s011 (N = 20; Figure 2B, Table 1, Supplementary Table S3) confirmed all within-frontal switches under full 16-role correction—FPN broadcasters (−1.75, [−2.92, −0.58], four-role p = .018, 16-role p = .039), SUB broadcasters (+5.35, 16-role p = .041), and SUB gateways (−5.15, p = .041)—and yielded significant site-specific FPN broadcaster reductions relative to both active control (−3.00, [−5.02, −0.98], four-role p = .010, 16-role p = .042; gateways +2.65, p = .040) and occipital stimulation (−2.65, [−4.77, −0.53], four-role p = .041), whereas SUB site contrasts remained null (p ≥ .658).

All-N = 21 exact Wilcoxon signed-rank tests corroborated within-frontal switches in FPN broadcasters (median −2.0, four-role FWER p = .028), SUB broadcasters (median +5.0, 16-role p = .019), and SUB gateways (median −5.0, p = .028) plus a directional FPN site difference (14/21 negative, median −2.0, exact p = .038, FWER p = .078). Freedman–Lane age/sex adjustment retained the FPN decrease (four-role p = .024; SUB 16-role p = .070 and .067), whereas effects attenuated under ≥ 80% coverage (p = 1.000) and lag 2 (FPN −1.38, SUB +2.95 broadcasters; p ≥ .576), outside-workspace synergy was null (p = .997), and small FD decreases correlated modestly with FPN (ρ = .36) and SUB (ρ = −.23) broadcaster changes (Supplementary Tables S3–S4).

## Discussion

Focal 1 Hz rTMS of left dorsoanterior prefrontal cortex reorganized functional roles within the synergistic global workspace without altering whole-graph revised integrated information (ΦR) or information storage. Rather than perturbing prefrontal cortex in isolation, stimulation induced a reciprocal cortico-subcortical trade-off: FPN broadcasters declined while subcortical broadcasters expanded across thalamic, striatal, and hippocampal nuclei across parametric, Wilcoxon, and s011 sensitivity analyses.

This reciprocity reflects both workspace composition and circuit anatomy. Because gateways and broadcasters depend on within-workspace rank differences across 117 cortical and 52 subcortical regions [@luppi2024; @yousefi2026]—and synergy PC spans a narrow band (~0.852–0.855)—modest opposing shifts in cross-module redundancy and synergy move multiple parcels across the zero-rank threshold without large univariate PC changes. Anatomically, broadcaster gains concentrated in ventral anterior and ventral posterior thalamus (vTHA) [@tian2020], striatum, and hippocampus—aligning with primate-human CSTC loop organization [@haber2010], prefrontal rTMS modulation of caudate dopamine release and fronto-striatal coupling [@strafella2001; @alkhasli2019], network-targeted rTMS modulation of cortical-hippocampal connectivity [@wang2014], and the thalamus's role as an integrative multi-network hub [@hwang2017]. In dynamic causal modeling of these scans, Castrillon et al. showed that 1 Hz frontal rTMS reduced frontal self-inhibition and uncoupled 11 of 16 cortico-cortical pathways [@castrillon2020]. As dampened prefrontal hubs lose relative redundant dissemination, interconnected thalamo-striato-hippocampal hubs rise in broadcaster rank.

Comparing these dynamics with classic psychedelics highlights a clear divergence. Psilocybin desynchronizes cortical and hippocampal networks while LSD replicates cortical desynchronization [@siegel2024]; classic psychedelics expand FPN and DAN gateways alongside workspace-mean redundancy PC and—in three of four conditions—synergy PC [@yousefi2026]; and LSD alters thalamocortical functional coupling [@preller2018] and CSTC effective connectivity via 5-HT₂A-dependent thalamo-cortical and 5-HT₂A-independent striato-thalamic pathways [@preller2019]. After 1 Hz frontal rTMS, FPN broadcasters shifted in the same direction, yet DAN and workspace-mean PCs remained flat and cortical losses mirrored subcortical broadcaster gains—indicating zero-sum cortico-subcortical redistribution rather than psychedelic-like global participation expansion.

Limitations bound causal inference. Active superior temporal gyrus stimulation was not a passive sham [@castrillon2020; @duecker2015]: s011's artifact-free control response rendered full-sample FPN site specificity inconclusive (significant at N = 20 against control and occipital targets), and SUB showed no site specificity. Role and sub-region families were outcome-informed exploratory follow-ups, subcortical fMRI carries lower SNR and single-module PC grouping (attenuating under ≥ 80% coverage), slice-timing, distortion, and conditional-null corrections [@liardi2025] were unavailable, and residual motion confounding cannot be excluded [@ciric2017]. Nevertheless, ΦID role decomposition uncovers structured cortico-subcortical reorganization invisible to whole-graph averages, providing a falsifiable circuit phenotype for preregistered, sham-controlled neuromodulation trials.

## Data availability statement

Source fMRI data are available on OpenNeuro (ds001927 v2.1.0; https://doi.org/10.18112/openneuro.ds001927.v2.1.0). Aggregate tables, figures, and the executed canonical R notebook are at https://github.com/Parssayousefi/TMS_GWT (full inventories in Supplementary Data 1); external HCP and psychedelic references were not reanalyzed.

## Ethics statement

The original study reported institutional ethics approval and written informed consent [@castrillon2020]. Secondary-use determination for these public deidentified data will be entered before submission.

## Funding

[Author declaration to be completed before submission.]

## Conflict of interest

[Author declaration to be completed before submission.]

## Author contributions

[Author contributions and author details to be supplied before submission.]

## Acknowledgments

We thank the OpenNeuro ds001927 investigators and participants. AI assistants supported verification scripting and text editing; the authors verified all code, numbers, and interpretations and take full responsibility for the manuscript.

## References

{{REFERENCES}}

## Tables

Table 1. Cortico-subcortical global workspace role switches after frontal magnetic stimulation.

{{TABLE1}}

Note. Mean changes in region counts (post minus pre; frontal minus control) with marginal 95% t confidence intervals. FWER p uses exact two-sided 2²¹ sign-flip maximum-|t| (four-role cortical family for FPN/DAN; 16-role eight-network family for SUB); right column excludes extreme control responder s011 (N = 20; 2²⁰ sign flips).

## Figure captions

Figure 1. Reciprocal individual trajectories of frontoparietal and subcortical workspace broadcasters (N = 21). (A, B) Frontoparietal network (FPN; 35 workspace regions) and (C, D) subcortical (SUB; 52 workspace regions) broadcaster counts before and after 1 Hz frontal and active control stimulation. Grey lines connect paired participant observations; black diamonds and lines indicate means (s011 control outlier in B, D: 28 to 8 FPN, 47 to 52 SUB broadcasters).

{{FIGURE1}}

Figure 2. Cortico-subcortical workspace role contrasts, Subject 11 sensitivity, and subcortical sub-structure drivers. (A) Within-frontal post-minus-pre role changes (N = 21; marginal 95% t CIs; four-role FWER p for FPN/DAN, 16-role for SUB). (B) Frontal-minus-control contrasts for the full sample (N = 21, purple circles) and excluding s011 (N = 20, open orange diamonds; FPN broadcasters four-role p = .010, 16-role p = .042). (C) Within-frontal broadcaster changes across the five Tian scale-4 subcortical structures (eligible workspace ROIs in parentheses; exact two-sided p shown).

{{FIGURE2}}
