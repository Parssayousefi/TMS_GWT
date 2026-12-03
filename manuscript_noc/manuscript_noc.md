# Focal prefrontal magnetic stimulation rebalances cortico-subcortical global workspace roles while preserving global integrated information

Article Type: Research Article

Running Title: Global workspace rebalancing after frontal TMS

Parsa Yousefi1,2,*, Zain Salamor3, Hector Taylor4, Abigail Calder1,2, and Gregor Hasler1,2,5

1 Molecular Psychiatry Lab, Faculty of Science and Medicine, University of Fribourg, Villars-sur-Glâne, Switzerland

2 Fribourg Mental Health Network, Villars-sur-Glâne, Switzerland

3 Department of Brain Sciences, Imperial College London, London, United Kingdom

4 Department of Adult Psychiatry and Psychotherapy, University Hospital of Psychiatry Zurich, Zurich, Switzerland

5 Lake Lucerne Institute, Vitznau, Switzerland

* Corresponding Author: Parsa Yousefi, Molecular Psychiatry Lab / Fribourg Mental Health Network (RFSM), Chemin du Cardinal-Journet 3, 1752 Villars-sur-Glâne, Switzerland; Email: parsa.yousefi@unifr.ch

ORCID iDs: Parsa Yousefi (0000-0003-3884-7592); Zain Salamor (0009-0006-5749-8155); Hector Taylor (0009-0002-8878-6361); Abigail Calder (0000-0001-9528-404X); Gregor Hasler (0000-0002-8311-0138)

Word Count: Main text 2,813 words | Abstract 245 words | 2 figures, 1 table, 33 references

## Abstract

Global Neuronal Workspace Theory links conscious access to frontoparietal hubs acting as integrative gateways and brain-wide broadcasters. Anesthesia collapses gateway integration and classic psychedelics expand cortical gateways and workspace-wide participation, yet how the awake workspace responds to focal prefrontal inhibition without a global conscious-state shift remains unknown. Using Gaussian integrated information decomposition, we analyzed paired pre- and post-stimulation resting-state functional magnetic resonance imaging in 21 healthy adults (OpenNeuro ds001927) receiving counterbalanced 1 Hz repetitive transcranial magnetic stimulation over left dorsoanterior prefrontal cortex, occipital pole, and superior temporal gyrus control. Across 347 common regions containing 169 external workspace nodes, gateways and broadcasters were classified from within-workspace ranks of synergy and redundancy participation coefficients. Relative to control stimulation, frontal stimulation left whole-graph revised integrated information, information storage, and workspace-mean participation coefficients unchanged. Instead, frontal stimulation triggered a reciprocal cortico-subcortical switch: frontoparietal broadcasters decreased by 1.62 regions (95% confidence interval [−2.77, −0.47], four-role family-wise error rate p = .021), while subcortical broadcasters increased by 5.10 ([+1.60, +8.59], 16-role p = .046) and subcortical gateways decreased by 4.95 (p = .046), driven by thalamus, striatum, and hippocampus. Full-sample site contrasts were inconclusive (frontoparietal p = .429; subcortical p = .882), but excluding one artifact-free control responder (20 participants) confirmed within-frontal switches (16-role p ≤ .041) and revealed site-specific frontoparietal broadcaster reductions versus control (p = .010) and occipital (p = .041) stimulation. Focal prefrontal inhibition thus induces homeostatic cortico-subcortical rebalancing that preserves global integration rather than psychedelic-like workspace expansion.

Keywords: transcranial magnetic stimulation; integrated information decomposition; synergistic global workspace; global neuronal workspace; frontoparietal network; thalamus; subcortex; synergy; redundancy

## Introduction

Global Neuronal Workspace Theory posits that conscious access relies on distributed frontoparietal hubs that gather specialized inputs and broadcast integrated signals brain-wide [1, 2]. Testing how perturbations reorganize that architecture requires separating how regions share information from how strongly they correlate, because conventional functional connectivity collapses redundant dissemination, synergistic integration, and cortico-subcortical trade-offs onto a single scale [3, 4]. Partial information decomposition [5] and its dynamical extension, integrated information decomposition (ΦID) [4], formalize these operations in Gaussian time series [6] by splitting time-lagged mutual information into persistent redundancy (equally recoverable from either source) and persistent synergy (complementary information available only jointly) [3, 4]. Using eight-module graph participation coefficients (PCs) [7], this taxonomy defines a synergistic global workspace in resting-state functional magnetic resonance imaging (fMRI) whose gateways rank higher in synergy PC than redundancy PC, whereas broadcasters show the opposite pattern [8]. In the baseline human workspace, gateways concentrate predominantly in the default mode network (DMN), whereas broadcasters coincide predominantly with the frontoparietal network (FPN), offering a quantitative bridge between Global Neuronal Workspace and integrated information frameworks [8, 9].

Global shifts in conscious state reshape this workspace in both directions. Gateway integration collapses during propofol anesthesia and disorders of consciousness and recovers upon awakening [8]. Conversely, classic serotonin-2A (5-HT₂A) psychedelics (lysergic acid diethylamide [LSD], psilocybin, and mescaline) desynchronize cortical and subcortical networks [10], expand frontoparietal (FPN) and dorsal attention (DAN) gateways, and elevate workspace-mean redundancy PC across six tested drug conditions and synergy PC in three of four classic-psychedelic conditions [9]. These shifts parallel 5-HT₂A-dependent sensory-somatomotor thalamocortical hyperconnectivity, associative uncoupling [11], and altered cortico-striato-thalamo-cortical (CSTC) effective connectivity [12].

Anesthesia and psychedelics alter consciousness globally through diffuse neuropharmacology, leaving open how the awake workspace responds when one prefrontal hub is focally inhibited without changing global conscious state. Low-frequency (1 Hz) repetitive transcranial magnetic stimulation (rTMS) offers a focal, conventionally inhibitory perturbation [13] that mainly alters connectivity outside the stimulated network [14]. Prefrontal TMS modulates fronto-striatal coupling and caudate dopamine release [15, 16], and 1 Hz rTMS over left dorsoanterior prefrontal cortex (unlike occipital or superior temporal gyrus stimulation) broadly uncouples cortical networks [17]. Because prefrontal hubs anchor CSTC loops [18], dampening prefrontal cortex tests three outcomes: (i) reduced whole-brain integrated information, (ii) psychedelic-like cortical gateway expansion via broadened synergy PC, or (iii) a zero-sum cortico-subcortical trade-off where subcortical relays gain broadcaster rank while global integration holds.

To distinguish these possibilities, we applied the Luppi and Yousefi ΦID pipeline [8, 9] to paired pre- and post-stimulation fMRI from an open-access cortical rTMS dataset [17, 19]. Following a dated chronology, we tested pre-specified whole-graph revised integrated information (ΦR) and storage alongside FPN, DAN, and eight-network roles, decomposed subcortical shifts across five structures, and evaluated site contrasts and outlier sensitivity.

## Methods and Materials

### Dataset, participants, and ethics

To test how focal inhibition perturbs an awake workspace, we reanalyzed OpenNeuro dataset ds001927 (v2.1.0), comprising 23 healthy adults across counterbalanced frontal, occipital, and active control 1 Hz rTMS-fMRI days [17, 19]. Resting-state fMRI (600 volumes, repetition time [TR] = 1.25 s, eyes open, monitored continuously via an MR-compatible infrared eye-tracking camera to verify wakefulness) was acquired before and ~6 minutes after 20 minutes of neuronavigated left-hemispheric 1 Hz rTMS (1,200 pulses, 100% resting motor threshold) targeting individualized dorsoanterior prefrontal cortex (frontal), occipital pole (occipital), or superior temporal gyrus (active control) [17]. Retaining participants whose four frontal and control scans passed pre-outcome quality control yielded N = 21 adults (12 female, 9 male; mean age = 25.48 years, SD = 3.25, range = 19–32; unit of inference = participant; no subjective or behavioral consciousness ratings released). The original study was approved by the local institutional review board, conducted in accordance with the Declaration of Helsinki, and obtained written informed consent from all participants [17]; because the present work is a non-interventional secondary analysis of publicly available, deidentified data (OpenNeuro ds001927), no additional ethics approval was required.

### Preprocessing, common graph, and workspace projection

Matching prior consciousness and psychedelic ΦID pipelines [8, 9], we preprocessed functional runs with fMRIPrep 23.2.1 (2-mm MNI152NLin2009cAsym; no slice-timing or field-map correction due to absent metadata) [20]. After dropping eight initial volumes, contiguous 592-volume (740 s) runs were screened for head motion (mean framewise displacement [FD] ≤ 0.30 mm; ≤ 20% frames with FD > 0.50 mm; translation ≤ 3.0 mm; rotation ≤ 3.15°; ≥ 480 s uncensored) [21], excluding two scans and two participants (s017, s022; strict ≤ 0.20 mm mean-FD retained the same 21 participants). CONN 25b regressed five white-matter and five cerebrospinal-fluid native T1 aCompCor components, 12 motion parameters, and linear trends with 0.008–0.09 Hz filtering and no global-signal regression or smoothing [22–24]. Time series were extracted across the 454-region Schaefer-400 seven-network cortex (visual [VIS], somatomotor [SMN], dorsal attention [DAN], ventral attention [VAN], limbic [LIM], frontoparietal [FPN], and default mode [DMN]) plus Tian scale-4 subcortex (SUB; 54 regions across thalamus, striatum, hippocampus, globus pallidus, and amygdala) [25, 26] and deconvolved with rsHRF v2.5 [9, 27] (Supplementary Material §1, §6).

To prevent signal dropout from mimicking stimulation effects, we froze a single common graph requiring ≥ 50% functional-mask overlap across all 84 primary scans (347 regions, 76.4% of atlas; 60,031 pairs). Workspace membership was projected without re-estimation from the external 235-region Human Connectome Project (HCP) workspace mask [8, 9], retaining 169 workspace regions (35 FPN, 11 DAN, 39 DMN, 19 VIS, 9 VAN, 3 SMN, 1 LIM, 52 SUB). Validating technical fidelity [8, 9], Python ΦID matched reference MATLAB PhiIDFull within 7.55 × 10⁻¹⁵ nats across 504 empirical cases, cached role partitions reproduced identically, and the 169-region HCP workspace overlapped closely with an independently derived pretreatment TMS workspace (178 regions, 128 shared; overall Dice = .738, cortex-only .656, FPN .806, DAN .414; Supplementary Material §1).

### Integrated information decomposition and statistical inference

To separate redundancy from synergy, Gaussian minimum-mutual-information ΦID at lag 1 (1.25 s) analyzed all 60,031 pairs [4–6, 8]. Each pair yielded revised integrated information (ΦR) and information storage in nats, while persistent synergy and redundancy matrices supplied node-level PCs across the eight modules (Pᵢ = 1 − Σₘ₌₁⁸ [κᵢₘ/kᵢ]², self-connections excluded) [7]. Conceptually, high synergy PC identifies gateways whose complementary joint interactions span diverse brain modules, whereas high redundancy PC identifies broadcasters disseminating shared information across modules [4, 8, 9]. Within the 169-region workspace, nodes ranking higher in synergy PC than redundancy PC were classified as gateways, opposite ranks as broadcasters, and equal average ranks as ties [8, 9]. Subcortical shifts were partitioned across Tian scale-4 structures and subdivisions [26]. Conditional-null normalization [28, 29] was omitted to maintain metric parity with prior human workspace benchmarks [8, 9].

Paired within-frontal and frontal-minus-control contrasts used exact two-sided studentized sign-flip maximum-|t| tests across all 2²¹ = 2,097,152 assignments [30]. We report mean changes, marginal 95% t confidence intervals (CIs), and family-wise error rate (FWER) p values for pre-specified whole-graph (2 tests) and literature (4 tests) families alongside outcome-informed exploratory four-role cortical (FPN/DAN) and 16-role eight-network families. Specifically, the 26 November 2026 plan preceded ΦID outcome calculation and fixed the lag-1 (1.25 s), ≥ 50%-coverage graph and whole-graph ΦR and storage family; the common spatial graph was frozen on 28 November and the 16-role eight-network inventory ran on 29 November, whereas the focused cortical (FPN/DAN), Tian scale-4 subcortical, Wilcoxon, and s011 leave-one-out checks were added as outcome-informed exploratory follow-ups (Supplementary Material §6). Sensitivity checks evaluated Freedman–Lane age/sex adjustment (df = 18) [30], leave-one-out exclusion of s011 (N = 20, exact 2²⁰ sign flips across frontal, control, and occipital contrasts), all-N = 21 exact Wilcoxon signed-rank maximum-|Z| tests, continuous FPN/SUB PCs, occipital (343 regions), outside-workspace synergy, ≥ 80% coverage (239 regions), lag-2 (2.5 s), and FD Spearman (ρ) checks.

## Results

### Whole-graph information measures remain invariant to frontal stimulation

Frontal 1 Hz rTMS did not alter whole-graph revised integrated information (ΦR: +0.00188 nats, 95% CI [−0.00637, +0.01013], FWER p = .864) or information storage (−0.01502 nats, [−0.12774, +0.09770], FWER p = .951) relative to active control stimulation (Supplementary Table S3). Likewise, unlike classic psychedelics [9], frontal-versus-control stimulation altered neither workspace-mean redundancy PC (−0.00587, FWER p = .616) nor workspace-mean synergy PC (−0.00016, p = .994; Supplementary Table S3). Yet this global invariance masked a reciprocal redistribution of communication roles inside the workspace.

### Reciprocal frontoparietal and subcortical workspace role switches

Within the frontal session, workspace roles shifted reciprocally between frontoparietal cortex and subcortex (Figures 1 and 2A; Table 1). Mean FPN broadcasters decreased by 1.62 regions from 29.29 to 27.67 (−4.63 percentage points of 35 FPN workspace regions; [−2.77, −0.47], four-role FWER p = .021; 16-role FWER p = .053), while FPN gateways rose by 1.29 from 5.62 to 6.90 ([+0.09, +2.48], four-role FWER p = .100; ties +0.33). DAN counts remained unchanged (−0.10 broadcasters, p = .978; +0.05 gateways, p = 1.000).

Across the full 16-role eight-network inventory, this cortical reduction was mirrored by an opposite, family-wise significant switch in the 52-region SUB workspace module (30.8% of workspace; Table 1, Supplementary Table S1). After frontal stimulation, SUB broadcasters increased by 5.10 regions from 32.14 to 37.24 (+9.80 percentage points; [+1.60, +8.59], exact p = .0059, 16-role FWER p = .046) and SUB gateways decreased by 4.95 from 19.38 to 14.43 (−9.52 percentage points; [−8.32, −1.59], exact p = .0058, 16-role FWER p = .046). Summed across all seven cortical networks, broadcasters changed by −3.71 (FPN −1.62, DMN −0.90, VIS −0.76, VAN −0.38, DAN −0.10, SMN +0.05, LIM 0.00) and gateways by +3.38, confirming a coupled cortico-subcortical trade-off.

### Subcortical anatomical drivers and continuous participation components

Decomposing the 52 SUB workspace regions across the five Tian scale-4 structures localized the +5.10 broadcaster gain to thalamo-striato-hippocampal relays (Figure 2C; Supplementary Table S2). Thalamus (15 regions) gained +1.71 broadcasters ([+0.01, +3.42], exact p = .057, five-structure FWER p = .197; −1.67 gateways), led by ventral thalamus (vTHA, 9 regions: +1.29, [+0.18, +2.39], exact p = .032; dorsal thalamus dTHA, 6 regions: +0.43, exact p = .359). Striatum (20 regions) gained +1.71 broadcasters ([−0.34, +3.77], exact p = .107; caudate +0.81, putamen +0.52, nucleus accumbens +0.38, exact p = .076) and hippocampus (10 regions) gained +1.29 ([−0.13, +2.70], exact p = .084), whereas amygdala (+0.38, p = .298) and globus pallidus (0.00, p = 1.000) changed minimally. Together, thalamus, striatum, and hippocampus accounted for 92.4% (+4.71/5.10) of new subcortical broadcasters.

Within-frontal continuous PC shifts were small and individually non-significant across FPN redundancy PC (−0.00512, p = .347), FPN synergy PC (+0.00032, p = .414), SUB redundancy PC (+0.00432, p = .406), and SUB synergy PC (+0.00020, p = .652). Discrete role switches therefore arose from opposing relative rank movements rather than large univariate PC shifts.

### Stimulation-site contrasts and sensitivity analyses

In the full sample (N = 21), direct frontal-minus-control contrasts had wide intervals crossing zero for FPN broadcasters (−1.86, [−4.92, +1.20], four-role FWER p = .429; control +0.24), FPN gateways (+1.48, p = .592), SUB broadcasters (+3.76, [−1.80, +9.32], 16-role FWER p = .882; control +1.33), and SUB gateways (−3.52, p = .899; Figure 2B, Table 1), though neither control nor occipital sessions showed within-session switches (16-role FWER p ≥ .842; Supplementary Table S3).

Trajectory inspection (Figure 1B) identified one participant (s011) who passed every quality gate, tSNR check, and split-half stability test (Supplementary Material §4) yet shifted from 28 to 8 FPN broadcasters during active control stimulation (site-contrast modified robust z = +5.17 and −5.40). Leave-one-out sensitivity excluding s011 (N = 20; Figure 2B, Table 1, Supplementary Table S3) confirmed all within-frontal switches under full 16-role correction (FPN broadcasters −1.75, [−2.92, −0.58], four-role p = .018, 16-role p = .039; SUB broadcasters +5.35, 16-role p = .041; SUB gateways −5.15, p = .041) and yielded site-specific FPN broadcaster reductions relative to both active control (−3.00, [−5.02, −0.98], four-role p = .010, 16-role p = .042; gateways +2.65, p = .040) and occipital stimulation (−2.65, [−4.77, −0.53], four-role p = .041), whereas SUB site contrasts remained null (p ≥ .658).

Non-parametric and demographic checks across all N = 21 participants corroborated these within-frontal switches. Exact Wilcoxon signed-rank tests confirmed FPN broadcaster decreases (median −2.0, four-role FWER p = .028), SUB broadcaster increases (median +5.0, 16-role p = .019), and SUB gateway decreases (median −5.0, p = .028), alongside a directional FPN site difference (14/21 negative, median −2.0, exact p = .038, FWER p = .078), while Freedman–Lane age and sex adjustment retained the FPN decrease (four-role p = .024; SUB 16-role p = .070 and .067). By contrast, boundary sensitivity checks showed attenuation under ≥ 80% parcel coverage (p = 1.000) and at lag 2 (FPN −1.38, SUB +2.95 broadcasters; p ≥ .576), outside-workspace synergy was null (p = .997), and small FD decreases correlated modestly with FPN (ρ = .36) and SUB (ρ = −.23) broadcaster changes (Supplementary Tables S3–S4).

## Discussion

Focal 1 Hz rTMS of left dorsoanterior prefrontal cortex preserved whole-graph revised integrated information (ΦR) and storage while rebalancing roles inside the awake synergistic global workspace. In these same scans, Castrillon et al. showed that frontal stimulation left graph-level functional integration unchanged despite widespread reductions in pairwise cortical connectivity [17]. Extending that observation into information dynamics, stimulation induced a reciprocal cortico-subcortical trade-off rather than collapsing workspace integration: FPN broadcasters declined while subcortical broadcasters expanded across thalamic, striatal, and hippocampal nuclei across parametric, Wilcoxon, and s011 sensitivity checks. This homeostatic redistribution explains how whole-brain integration stays invariant while a major prefrontal hub is transiently inhibited.

One mechanism behind this sensitivity lies in the rank-threshold geometry of role assignment. Because gateways and broadcasters reflect within-workspace rank differences across 117 cortical and 52 subcortical regions [8, 9], FPN workspace parcels are predominantly broadcasters at baseline [8, 9], and synergy PC spans a narrow band (~0.852–0.855), modest opposing shifts in cross-module redundancy and synergy readily push multiple FPN and subcortical parcels across the zero-rank threshold without large univariate PC changes. Role decomposition thus exposes structured network trade-offs hidden from whole-graph averages.

Circuit anatomy clarifies why displaced broadcaster roles concentrated subcortically. Broadcaster gains localized to ventral anterior and ventral posterior thalamus (vTHA) [26], striatum, and hippocampus, aligning with primate-human CSTC loops [18], prefrontal rTMS modulation of caudate dopamine release and fronto-striatal coupling [15, 16], cortical-hippocampal rTMS modulation [31], and the thalamus's integrative hub role [32]. In spectral dynamic causal modeling of these same scans, 1 Hz frontal rTMS reduced frontal self-inhibition and uncoupled 11 of 16 feedforward and feedback cortical pathways [17]. Classical Global Neuronal Workspace formulations emphasize long-range frontoparietal ignition and broadcast [1, 2], while information decomposition bridges that architecture to integrated information [8]. As dampened prefrontal hubs lose relative redundant dissemination, interconnected thalamo-striato-hippocampal relays gain broadcaster rank—suggesting that subcortical buffering helps preserve global integrated information and awake consciousness even when cortico-cortical coupling is broadly disrupted, so the awake workspace operates as a coupled cortico-subcortical system rather than an autonomous cortical module [12, 18, 32].

Comparing focal inhibition with pharmacological perturbations of consciousness sharpens this distinction. Anesthesia collapses gateway integration [8], psilocybin desynchronizes cortical and hippocampal networks while LSD replicates cortical desynchronization [10], and classic 5-HT₂A psychedelics shift baseline FPN broadcasters toward gateways alongside DAN gateway gains and workspace-wide redundancy and synergy PC increases, with between-drug PC topographies tracking subjective phenomenology profiles [9]. LSD likewise alters thalamocortical coupling [11] and CSTC effective connectivity via 5-HT₂A-dependent thalamo-cortical and 5-HT₂A-independent striato-thalamic pathways [12]. After 1 Hz frontal rTMS, FPN broadcasters shifted in the same direction, yet DAN counts and workspace-mean PCs stayed flat and cortical losses mirrored subcortical gains—separating zero-sum cortico-subcortical rebalancing in the awake brain from global workspace expansion during altered conscious states. Future TMS-fMRI studies pairing focal prefrontal inhibition with perceptual-threshold or metacognitive awareness tasks can test directly whether individual differences in FPN-to-ventral-thalamus rebalancing predict preserved versus degraded conscious access or subjective report.

Methodological and inferential limits bound these conclusions. First, OpenNeuro ds001927 lacks subjective reports or perceptual-awareness tasks, so our findings isolate sub-threshold circuit reorganization of the workspace substrate rather than altered conscious experience. Second, active superior temporal gyrus stimulation was not a passive sham [17, 33]: s011's artifact-free control response rendered full-sample FPN site specificity inconclusive (significant at N = 20 against control and occipital targets), and SUB showed no site specificity. Third, role and sub-region families were outcome-informed exploratory follow-ups, and subcortical fMRI carries lower signal-to-noise ratio and single-module PC grouping (attenuating under ≥ 80% coverage and lag 2). Fourth, slice-timing and distortion corrections were unavailable and residual motion confounding cannot be excluded [24]. Finally, although raw synergy and redundancy can be confounded by shifts in total mutual information across brain states [29], participation coefficients capture how synergistic and redundant strength distributes across modules rather than global magnitude alone [9]; nevertheless, conditional-null normalization [28] was omitted to maintain metric parity with prior unnormalized human workspace pipelines [8, 9], making null-normalized replication a clear next step.

## Conclusions

Although sample size, active-control variance, and absent experiential readouts bound causal inference, integrated information decomposition uncovers structured cortico-subcortical reorganization after focal prefrontal inhibition that whole-graph averages miss. Transiently dampening left prefrontal cortex reduces frontoparietal broadcasting while elevating thalamo-striato-hippocampal broadcasting, preserving global workspace integration rather than mimicking psychedelic-like expansion. Combining focal neuromodulation with information decomposition and concurrent awareness or subjective measures offers a falsifiable test of how cortical and subcortical circuits jointly sustain the global workspace of consciousness.

## Acknowledgements

We thank the OpenNeuro ds001927 investigators and participants for making the dataset publicly available. AI assistants were used to support verification scripting and text editing; the authors verified all code, numbers, and interpretations and take full responsibility for the manuscript.

## Funding

This work was supported by internal funding from the University of Fribourg.

## Data availability

Source resting-state fMRI data are available on OpenNeuro (ds001927 v2.1.0; https://doi.org/10.18112/openneuro.ds001927.v2.1.0). Aggregate tables, figures, analysis scripts, and the executed canonical R notebook are available at https://github.com/Parssayousefi/TMS_GWT (full inventories in Supplementary Data 1); external HCP and psychedelic reference cohorts were not reanalyzed.

## Conflict of interest

The authors declare no conflicts of interest.

## Author contributions

Parsa Yousefi: Conceptualization, Methodology, Software, Formal analysis, Visualization, Writing – original draft, Writing – review & editing. Zain Salamor: Writing – review & editing. Hector Taylor: Conceptualization, Writing – review & editing. Abigail Calder: Writing – review & editing. Gregor Hasler: Resources, Writing – review & editing.

## References

1. Dehaene S, Kerszberg M, Changeux JP. A neuronal model of a global workspace in effortful cognitive tasks. Proc Natl Acad Sci U S A. 1998;95:14529-14534. doi:10.1073/pnas.95.24.14529

2. Mashour GA, Roelfsema P, Changeux JP, Dehaene S. Conscious processing and the global neuronal workspace hypothesis. Neuron. 2020;105(5):776–798. doi:10.1016/j.neuron.2020.01.026

3. Luppi AI, Mediano PAM, Rosas FE, Holland N, Fryer TD, O’Brien JT, et al. A synergistic core for human brain evolution and cognition. Nat Neurosci. 2022;25(6):771–782. doi:10.1038/s41593-022-01070-0

4. Mediano PAM, Rosas FE, Luppi AI, Carhart-Harris RL, Bor D, Seth AK, et al. Toward a unified taxonomy of information dynamics via Integrated Information Decomposition. Proc Natl Acad Sci U S A. 2025;122:e2423297122. doi:10.1073/pnas.2423297122

5. Williams PL, Beer RD. Nonnegative decomposition of multivariate information. arXiv [Preprint]. 2010. arXiv:1004.2515. doi:10.48550/arXiv.1004.2515

6. Barrett AB. Exploration of synergistic and redundant information sharing in static and dynamical Gaussian systems. Phys Rev E. 2015;91:052802. doi:10.1103/PhysRevE.91.052802

7. Guimerà R, Nunes Amaral LA. Functional cartography of complex metabolic networks. Nature. 2005;433:895-900. doi:10.1038/nature03288

8. Luppi AI, Mediano PAM, Rosas FE, Allanson J, Pickard J, Carhart-Harris RL, et al. A synergistic workspace for human consciousness revealed by Integrated Information Decomposition. eLife. 2024;12:RP88173. doi:10.7554/elife.88173

9. Yousefi P, Shinozuka K, Vizeli P, Holze F, Becker AM, Muller F, et al. Psychedelics restructure the global workspace of consciousness. bioRxiv [Preprint]. 2026. Version 1. doi:10.64898/2026.09.28.755172v1

10. Siegel JS, Subramanian S, Perry D, Kay BP, Gordon EM, Laumann TO, et al. Psilocybin desynchronizes the human brain. Nature. 2024;632:131-138. doi:10.1038/s41586-024-07624-5

11. Preller KH, Burt JB, Ji JL, Schleifer CH, Adkinson BD, Stämpfli P, et al. Changes in global and thalamic brain connectivity in LSD-induced altered states of consciousness are attributable to the 5-HT2A receptor. eLife. 2018;7:e35082. doi:10.7554/eLife.35082

12. Preller KH, Razi A, Zeidman P, Stämpfli P, Friston KJ, Vollenweider FX. Effective connectivity changes in LSD-induced altered states of consciousness in humans. Proc Natl Acad Sci U S A. 2019;116:2743-2748. doi:10.1073/pnas.1815129116

13. Rossi S, Antal A, Bestmann S, Bikson M, Brewer C, Brockmöller J, et al. Safety and recommendations for TMS use in healthy subjects and patient populations, with updates on training, ethical and regulatory issues: Expert Guidelines. Clin Neurophysiol. 2021;132:269-306. doi:10.1016/j.clinph.2020.10.003

14. Beynel L, Powers JP, Appelbaum LG. Effects of repetitive transcranial magnetic stimulation on resting-state connectivity: A systematic review. Neuroimage. 2020;211:116596. doi:10.1016/j.neuroimage.2020.116596

15. Strafella AP, Paus T, Barrett J, Dagher A. Repetitive transcranial magnetic stimulation of the human prefrontal cortex induces dopamine release in the caudate nucleus. J Neurosci. 2001;21:RC157. doi:10.1523/JNEUROSCI.21-15-j0003.2001

16. Alkhasli I, Sakreida K, Mottaghy FM, Binkofski F. Modulation of Fronto-Striatal Functional Connectivity Using Transcranial Magnetic Stimulation. Front Hum Neurosci. 2019;13:190. doi:10.3389/fnhum.2019.00190

17. Castrillon G, Sollmann N, Kurcyus K, Razi A, Krieg SM, Riedl V. The physiological effects of noninvasive brain stimulation fundamentally differ across the human cortex. Sci Adv. 2020;6(5):eaay2739. doi:10.1126/sciadv.aay2739

18. Haber SN, Knutson B. The reward circuit: linking primate anatomy and human imaging. Neuropsychopharmacology. 2010;35:4-26. doi:10.1038/npp.2009.129

19. Castrillon G, Sollmann N, Kurcyus K, Razi A, Krieg SM, Riedl V. The physiological effects of non-invasive brain stimulation fundamentally differ across the human cortex. OpenNeuro [Data set]. Version 2.1.0. n.d. doi:10.18112/openneuro.ds001927.v2.1.0

20. Esteban O, Markiewicz CJ, Blair RW, Moodie CA, Isik AI, Erramuzpe A, et al. fMRIPrep: a robust preprocessing pipeline for functional MRI. Nat Methods. 2019;16:111-116. doi:10.1038/s41592-018-0235-4

21. Power JD, Barnes KA, Snyder AZ, Schlaggar BL, Petersen SE. Spurious but systematic correlations in functional connectivity MRI networks arise from subject motion. Neuroimage. 2012;59:2142-2154. doi:10.1016/j.neuroimage.2011.10.018

22. Whitfield-Gabrieli S, Nieto-Castanon A. CONN: A functional connectivity toolbox for correlated and anticorrelated brain networks. Brain Connect. 2012;2:125-141. doi:10.1089/brain.2012.0073

23. Behzadi Y, Restom K, Liau J, Liu TT. A component based noise correction method (CompCor) for BOLD and perfusion based fMRI. Neuroimage. 2007;37:90-101. doi:10.1016/j.neuroimage.2007.04.042

24. Ciric R, Wolf DH, Power JD, Roalf DR, Baum GL, Ruparel K, et al. Benchmarking of participant-level confound regression strategies for the control of motion artifact in studies of functional connectivity. Neuroimage. 2017;154:174-187. doi:10.1016/j.neuroimage.2017.03.020

25. Schaefer A, Kong R, Gordon EM, Laumann TO, Zuo XN, Holmes AJ, et al. Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. Cereb Cortex. 2018;28:3095-3114. doi:10.1093/cercor/bhx179

26. Tian Y, Margulies DS, Breakspear M, Zalesky A. Topographic organization of the human subcortex unveiled with functional connectivity gradients. Nat Neurosci. 2020;23:1421-1432. doi:10.1038/s41593-020-00711-6

27. Wu GR, Liao W, Stramaglia S, Ding JR, Chen H, Marinazzo D. A blind deconvolution approach to recover effective connectivity brain networks from resting state fMRI data. Med Image Anal. 2013;17:365-374. doi:10.1016/j.media.2013.01.003

28. Liardi A, Rosas FE, Carhart-Harris RL, Blackburne G, Bor D, Mediano PAM. Null models for comparing information decomposition across complex systems. PLoS Comput Biol. 2025;21:e1013629. doi:10.1371/journal.pcbi.1013629

29. Blackburne G, Liardi A, Mallaroni P, McAlpine R, Carhart-Harris R, Timmermann C, et al. Psychedelics restructure information in the human brain. bioRxiv [Preprint]. 2026. Version 2. doi:10.64898/2026.10.01.755915v2

30. Winkler AM, Ridgway GR, Webster MA, Smith SM, Nichols TE. Permutation inference for the general linear model. Neuroimage. 2014;92:381-397. doi:10.1016/j.neuroimage.2014.01.060

31. Wang JX, Rogers LM, Gross EZ, Ryals AJ, Dokucu ME, Brandstatt KL, et al. Targeted enhancement of cortical-hippocampal brain networks and associative memory. Science. 2014;345:1054-1057. doi:10.1126/science.1252900

32. Hwang K, Bertolero MA, Liu WB, D'Esposito M. The Human Thalamus Is an Integrative Hub for Functional Brain Networks. J Neurosci. 2017;37:5594-5607. doi:10.1523/JNEUROSCI.0067-17.2017

33. Duecker F, Sack AT. Rethinking the role of sham TMS. Front Psychol. 2015;6:210. doi:10.3389/fpsyg.2015.00210

Table 1. Cortico-subcortical global workspace role switches after frontal magnetic stimulation.

| Workspace role (ROIs) | Frontal change [95% CI] | Frontal FWER p | Site contrast, N = 21 [95% CI] | No-s011 site contrast, N = 20 |
| --- | --- | --- | --- | --- |
| FPN broadcasters (35) | -1.62 [-2.77, -0.47] | .021 | -1.86 [-4.92, 1.20] (p = .429) | -3.00 (p = .010) |
| FPN gateways (35) | +1.29 [0.09, 2.48] | .100 | +1.48 [-1.71, 4.66] (p = .592) | +2.65 (p = .040) |
| SUB broadcasters (52) | +5.10 [1.60, 8.59] | .046 | +3.76 [-1.80, 9.32] (p = .882) | +4.20 (p = .658) |
| SUB gateways (52) | -4.95 [-8.32, -1.59] | .046 | -3.52 [-9.00, 1.95] (p = .899) | -3.90 (p = .873) |
| DAN broadcasters (11) | -0.10 [-0.70, 0.51] | .978 | -0.43 [-1.45, 0.60] (p = .682) | -0.55 (p = .537) |
| DAN gateways (11) | +0.05 [-0.57, 0.67] | 1.000 | +0.33 [-0.66, 1.32] (p = .784) | +0.45 (p = .639) |

Note. Mean changes in region counts (post minus pre; frontal minus control) with marginal 95% t confidence intervals. FWER p uses exact two-sided 2²¹ sign-flip maximum-|t| (four-role cortical family for FPN/DAN; 16-role eight-network family for SUB); right column excludes extreme control responder s011 (N = 20; 2²⁰ sign flips).

Figure 1. Reciprocal individual trajectories of frontoparietal and subcortical workspace broadcasters (N = 21). (A, B) Frontoparietal network (FPN; 35 workspace regions) and (C, D) subcortical (SUB; 52 workspace regions) broadcaster counts before and after 1 Hz frontal and active control stimulation. Grey lines connect paired participant observations; black diamonds and lines indicate means (s011 control outlier in B, D: 28 to 8 FPN, 47 to 52 SUB broadcasters).

![Figure 1 workspace role trajectories](figures/Figure_1_workspace_role_trajectories.png)

Figure 2. Cortico-subcortical workspace role contrasts, Subject 11 sensitivity, and subcortical sub-structure drivers. (A) Within-frontal post-minus-pre role changes (N = 21; marginal 95% t CIs; four-role FWER p for FPN/DAN, 16-role for SUB). (B) Frontal-minus-control contrasts for the full sample (N = 21, purple circles) and excluding s011 (N = 20, open orange diamonds; FPN broadcasters four-role p = .010, 16-role p = .042). (C) Within-frontal broadcaster changes across the five Tian scale-4 subcortical structures (eligible workspace ROIs in parentheses; exact two-sided p shown).

![Figure 2 cortico subcortical contrasts](figures/Figure_2_cortico_subcortical_contrasts.png)
