# Cortico-subcortical redistribution of global workspace roles after frontal magnetic stimulation

Brief Research Report

Main text: 2,243 words | Abstract: 243 words | 2 figures and 1 table

## Abstract

Classic psychedelics and non-invasive brain stimulation perturb large-scale brain communication, yet standard functional connectivity cannot separate redundant sharing from synergistic integration. Whether prefrontal stimulation expands cortical gateways like psychedelics or redistributes communication roles across cortico-subcortical circuits remains unknown. Using integrated information decomposition (ΦID), we analyzed paired pre- and post-stimulation resting-state functional magnetic resonance imaging in 21 healthy adults undergoing counterbalanced 1 Hz repetitive transcranial magnetic stimulation over left dorsoanterior prefrontal cortex, occipital pole, and an active superior temporal gyrus control site. Across a 347-region common graph with 169 Human Connectome Project workspace regions, nodes were classified as gateways or broadcasters from within-workspace ranks of synergy and redundancy participation coefficients (PCs). Frontal stimulation did not alter whole-graph revised integrated information (ΦR) or information storage relative to control stimulation. Instead, frontal stimulation triggered a reciprocal cortico-subcortical role switch: frontoparietal network (FPN) broadcasters decreased by 1.62 regions (95% CI [−2.77, −0.47]; four-role FWER p = .021), whereas subcortical (SUB) broadcasters increased by 5.10 ([+1.60, +8.59]; 16-role p = .046) and SUB gateways decreased by 4.95 (p = .046), driven by thalamic, striatal, and hippocampal nuclei. Full-sample site contrasts were inconclusive (FPN p = .429; SUB p = .882), but leave-one-out sensitivity excluding one control-session outlier (N = 20) confirmed both within-frontal switches (16-role p ≤ .041) and revealed site-specific FPN broadcaster reductions versus control (p = .010) and occipital (p = .041) stimulation. Focal prefrontal inhibition thus rebalances cortico-subcortical workspace roles without psychedelic-like global participation expansion.

Keywords: transcranial magnetic stimulation; integrated information decomposition; synergistic global workspace; frontoparietal network; thalamus; subcortex; synergy; redundancy

## Introduction

Pharmacological psychedelics desynchronize cortical and subcortical networks (1), and repetitive transcranial magnetic stimulation (rTMS) modulates resting-state connectivity across distributed circuits (2). Comparing these perturbations requires metrics that separate how information is shared from how much regions correlate, because conventional functional connectivity collapses redundant dissemination, synergistic integration, and cortico-subcortical trade-offs onto one scale (3, 4).

Global Neuronal Workspace Theory posits that conscious access relies on distributed frontoparietal hubs that gather specialized inputs and broadcast integrated signals brain-wide (5, 6). Partial information decomposition (7) and its dynamical extension, integrated information decomposition (ΦID) (4), formalize these operations in Gaussian time series (8) by splitting time-lagged mutual information into persistent redundancy—equally recoverable from either source—and persistent synergy—complementary information available only jointly (3, 4). Using eight-module graph participation coefficients (PCs) (9), Luppi et al. mapped a synergistic global workspace in resting-state fMRI whose gateways rank higher in synergy PC than redundancy PC, whereas broadcasters show the opposite pattern (10). Gateway integration collapses in anesthesia and disorders of consciousness and recovers upon awakening (10).

Applying this ΦID taxonomy across six psychoactive drug conditions, Yousefi et al. showed that classic serotonin-2A (5-HT₂A) psychedelics—lysergic acid diethylamide (LSD), psilocybin, and mescaline—increased gateway counts in frontoparietal (FPN) and dorsal attention (DAN) networks while elevating workspace-mean redundancy PC across all conditions and synergy PC in three of four classic-psychedelic conditions (11). Those shifts parallel LSD-induced 5-HT₂A-dependent sensory-somatomotor thalamocortical hyperconnectivity and associative uncoupling (12) alongside altered cortico-striato-thalamo-cortical (CSTC) effective connectivity (13).

Low-frequency (1 Hz) rTMS offers a focal perturbation to test whether prefrontal inhibition evokes comparable reorganization (14). Although 1 Hz rTMS is conventionally inhibitory proximally, active rTMS predominantly alters resting-state connectivity outside the stimulated network (2). Prefrontal TMS modulates fronto-striatal coupling and caudate dopamine release (15, 16), and Castrillon et al. showed that 1 Hz rTMS over left dorsoanterior prefrontal cortex—unlike occipital or superior temporal gyrus stimulation—broadly uncoupled cortical networks (17). Because prefrontal hubs anchor CSTC loops (18), dampening prefrontal nodes could either expand cortical gateways via broadened synergy PC like psychedelics, or induce a zero-sum cortico-subcortical trade-off as subcortical relays gain broadcaster rank.

We therefore applied the Luppi and Yousefi ΦID pipeline (10, 11) to paired pre- and post-stimulation fMRI from Castrillon et al. (17, 19). Following a dated chronology, we tested whole-graph revised integrated information (ΦR) and information storage alongside FPN, DAN, and eight-network roles, decomposed subcortical shifts across thalamic, striatal, hippocampal, pallidal, and amygdalar nuclei, and evaluated active-site contrasts and outlier sensitivity.

## Method

### Dataset and participants

We reanalyzed OpenNeuro dataset ds001927 (v2.1.0), comprising 23 healthy adults who completed counterbalanced frontal, occipital, and active control 1 Hz rTMS-fMRI sessions on separate days (17, 19). Resting-state fMRI (600 volumes, repetition time [TR] = 1.25 s, eyes open) was acquired before and ~6 minutes after 20 minutes of neuronavigated left-hemispheric 1 Hz rTMS (1,200 pulses, 100% resting motor threshold) targeting individualized dorsoanterior prefrontal cortex (frontal), occipital pole (occipital), or superior temporal gyrus (active control) (17). Retaining participants whose four frontal and control scans all passed pre-outcome quality control yielded N = 21 adults (12 female, 9 male; mean age = 25.48 years, SD = 3.25, range = 19–32; unit of inference = participant; no subjective ratings released).

### Preprocessing, common graph, and workspace reference

Matching Luppi et al. (10) and Yousefi et al. (11), data were preprocessed with fMRIPrep 23.2.1 (2-mm MNI152NLin2009cAsym; no slice-timing or field-map correction due to absent metadata) (20). After dropping eight initial volumes, contiguous 592-volume (740 s) runs were screened (mean framewise displacement [FD] ≤ 0.30 mm; ≤ 20% frames with FD > 0.50 mm; translation ≤ 3.0 mm; rotation ≤ 3.15°; ≥ 480 s uncensored) (21), excluding two scans and two participants (s017, s022; strict ≤ 0.20 mm mean-FD screening retained the same 21 participants). CONN 25b regressed five white-matter and five cerebrospinal-fluid native T1 aCompCor components, 12 motion parameters, and linear trends with 0.008–0.09 Hz filtering and no global-signal regression or smoothing (22, 23, 24). Time series were extracted across the 454-region Schaefer-400 seven-network cortex—visual (VIS), somatomotor (SMN), dorsal attention (DAN), ventral attention (VAN), limbic (LIM), frontoparietal (FPN), and default mode (DMN)—plus Tian scale-4 subcortex (SUB; 54 regions across thalamus, striatum, hippocampus, globus pallidus, and amygdala) (25, 26) and deconvolved with rsHRF v2.5 (11, 27) (Supplementary Information §1, §6).

To prevent signal dropout from mimicking treatment effects, we froze a single common graph requiring ≥ 50% functional-mask overlap across all 84 primary scans (347 regions; 60,031 pairs). Workspace membership was projected without re-estimation from the external 235-region Human Connectome Project (HCP) synergistic global workspace mask (10, 11), retaining 169 workspace regions (35 FPN, 11 DAN, 39 DMN, 19 VIS, 9 VAN, 3 SMN, 1 LIM, 52 SUB) and validated descriptively against a pretreatment TMS baseline workspace.

### Integrated information decomposition and statistical inference

Gaussian minimum-mutual-information ΦID at lag 1 (1.25 s) quantified pairwise revised integrated information (ΦR) and information storage in nats across all 60,031 pairs (4, 7, 8, 10). Persistent synergy and redundancy matrices supplied node-level synergy PC and redundancy PC across the eight modules (Pᵢ = 1 − Σₘ₌₁⁸ [κᵢₘ/kᵢ]², self-connections excluded) (9). Within the 169-region workspace, nodes with higher synergy PC rank than redundancy PC rank were classified as gateways, opposite ranks as broadcasters, and equal average ranks as ties (10, 11). Subcortical shifts were partitioned across Tian scale-4 structures and subdivisions (26). Conditional-null normalization was not applied (28, 29).

Paired within-frontal and frontal-minus-control contrasts were tested via exact two-sided studentized sign-flip maximum-|t| tests across all 2²¹ = 2,097,152 sign assignments (30), reporting mean changes, marginal 95% t confidence intervals, and family-wise error rate (FWER) p values for the pre-specified whole-graph (2 tests) and literature (4 tests) families alongside outcome-informed exploratory four-role cortical (FPN/DAN) and 16-role eight-network families (chronology in Supplementary Information §6). Sensitivity analyses evaluated Freedman–Lane age/sex adjustment (df = 18) (30), leave-one-out exclusion of s011 (N = 20, exact 2²⁰ sign flips across frontal, control, and occipital contrasts), all-N = 21 exact Wilcoxon signed-rank maximum-|Z| tests, continuous FPN and SUB PC families, occipital (343 regions), outside-workspace synergy, ≥ 80% coverage (239 regions), lag-2 (2.5 s), and FD Spearman (ρ) checks.

## Results

### Baseline validation and whole-graph information measures

Validating pipeline fidelity against Luppi et al. (10) and Yousefi et al. (11), Python ΦID estimates matched the reference MATLAB PhiIDFull solver within 7.55 × 10⁻¹⁵ nats across 504 empirical cases, cached regional role partitions reproduced identically, and the 347-region common graph (76.4% of atlas; 169/235 HCP workspace regions) overlapped substantially with an independently derived pretreatment TMS workspace (178 regions, 128 shared; overall Dice = .738, cortex-only .656, FPN .806, DAN .414; Supplementary Information §1). Frontal stimulation did not alter whole-graph revised integrated information (ΦR: +0.00188 nats, 95% CI [−0.00637, +0.01013], FWER p = .864) or information storage (−0.01502 nats, [−0.12774, +0.09770], FWER p = .951) relative to active control stimulation (Supplementary Table S3).

### Reciprocal frontoparietal and subcortical workspace role switches

Within the frontal session, workspace roles shifted reciprocally between frontoparietal cortex and subcortex (Figures 1 and 2A; Table 1). Mean FPN broadcasters decreased by 1.62 regions from 29.29 to 27.67 (−4.63 percentage points of 35 FPN workspace regions; [−2.77, −0.47], four-role FWER p = .021; 16-role FWER p = .053), while FPN gateways rose by 1.29 from 5.62 to 6.90 ([+0.09, +2.48], four-role FWER p = .100; ties +0.33). DAN counts were unchanged (−0.10 broadcasters, p = .978; +0.05 gateways, p = 1.000).

Across the full 16-role eight-network inventory, this cortical reduction was mirrored by an opposite, family-wise significant switch in the 52-region subcortical (SUB) workspace module (30.8% of workspace; Table 1, Supplementary Table S1). After frontal stimulation, SUB broadcasters increased by 5.10 regions from 32.14 to 37.24 (+9.80 percentage points; [+1.60, +8.59], exact p = .0059, 16-role FWER p = .046) and SUB gateways decreased by 4.95 from 19.38 to 14.43 (−9.52 percentage points; [−8.32, −1.59], exact p = .0058, 16-role FWER p = .046). Summed across all seven cortical networks, broadcasters changed by −3.71 (FPN −1.62, DMN −0.90, VIS −0.76, VAN −0.38, DAN −0.10, SMN +0.05, LIM 0.00) and gateways by +3.38, confirming a coupled cortico-subcortical trade-off.

### Subcortical anatomical sub-regions and participation components

Decomposing the 52 SUB workspace regions across the five Tian scale-4 structures localized the +5.10 broadcaster gain to thalamo-striato-hippocampal relays (Figure 2C; Supplementary Table S2). Thalamus (15 regions) gained +1.71 broadcasters ([+0.01, +3.42], exact p = .057, five-structure FWER p = .197; −1.67 gateways), led by ventral thalamus (vTHA, 9 regions: +1.29, [+0.18, +2.39], exact p = .032; dorsal thalamus dTHA, 6 regions: +0.43, exact p = .359). Striatum (20 regions) gained +1.71 broadcasters ([−0.34, +3.77], exact p = .107; caudate +0.81, putamen +0.52, nucleus accumbens +0.38, exact p = .076) and hippocampus (10 regions) gained +1.29 ([−0.13, +2.70], exact p = .084), whereas amygdala (+0.38, p = .298) and globus pallidus (0.00, p = 1.000) changed minimally. Together, thalamus, striatum, and hippocampus accounted for 92.4% (+4.71/5.10) of new subcortical broadcasters.

Unlike classic psychedelics (11), frontal-versus-control stimulation altered neither workspace-mean redundancy PC (−0.00587, FWER p = .616) nor synergy PC (−0.00016, p = .994; Supplementary Table S3). Within-frontal continuous shifts in FPN redundancy PC (−0.00512, p = .347), FPN synergy PC (+0.00032, p = .414), SUB redundancy PC (+0.00432, p = .406), and SUB synergy PC (+0.00020, p = .652) were small and individually non-significant, indicating that discrete switches arose from opposing relative rank movements.

### Stimulation-site contrasts and sensitivity analyses

In the full sample (N = 21), direct frontal-minus-control contrasts had wide intervals crossing zero for FPN broadcasters (−1.86, [−4.92, +1.20], four-role FWER p = .429; control +0.24), FPN gateways (+1.48, p = .592), SUB broadcasters (+3.76, [−1.80, +9.32], 16-role FWER p = .882; control +1.33), and SUB gateways (−3.52, p = .899; Figure 2B, Table 1), though neither control nor occipital sessions showed within-session switches (16-role FWER p ≥ .842; Supplementary Table S3).

Trajectory inspection (Figure 1B) revealed one participant (s011) who passed every quality gate, tSNR check, and split-half stability test (Supplementary Information §4) yet shifted from 28 to 8 FPN broadcasters during active control stimulation (site-contrast modified robust z = +5.17 and −5.40). Leave-one-out sensitivity excluding s011 (N = 20; Figure 2B, Table 1, Supplementary Table S3) confirmed all within-frontal switches under full 16-role correction—FPN broadcasters (−1.75, [−2.92, −0.58], four-role p = .018, 16-role p = .039), SUB broadcasters (+5.35, 16-role p = .041), and SUB gateways (−5.15, p = .041)—and yielded significant site-specific FPN broadcaster reductions relative to both active control (−3.00, [−5.02, −0.98], four-role p = .010, 16-role p = .042; gateways +2.65, p = .040) and occipital stimulation (−2.65, [−4.77, −0.53], four-role p = .041), whereas SUB site contrasts remained null (p ≥ .658).

All-N = 21 exact Wilcoxon signed-rank tests corroborated within-frontal switches in FPN broadcasters (median −2.0, four-role FWER p = .028), SUB broadcasters (median +5.0, 16-role p = .019), and SUB gateways (median −5.0, p = .028) plus a directional FPN site difference (14/21 negative, median −2.0, exact p = .038, FWER p = .078). Freedman–Lane age/sex adjustment retained the FPN decrease (four-role p = .024; SUB 16-role p = .070 and .067), whereas effects attenuated under ≥ 80% coverage (p = 1.000) and lag 2 (FPN −1.38, SUB +2.95 broadcasters; p ≥ .576), outside-workspace synergy was null (p = .997), and small FD decreases correlated modestly with FPN (ρ = .36) and SUB (ρ = −.23) broadcaster changes (Supplementary Tables S3–S4).

## Discussion

Focal 1 Hz rTMS of left dorsoanterior prefrontal cortex reorganized functional roles within the synergistic global workspace without altering whole-graph revised integrated information (ΦR) or information storage. Rather than perturbing prefrontal cortex in isolation, stimulation induced a reciprocal cortico-subcortical trade-off: FPN broadcasters declined while subcortical broadcasters expanded across thalamic, striatal, and hippocampal nuclei across parametric, Wilcoxon, and s011 sensitivity analyses.

This reciprocity reflects both workspace composition and circuit anatomy. Because gateways and broadcasters depend on within-workspace rank differences across 117 cortical and 52 subcortical regions (10, 11)—and synergy PC spans a narrow band (~0.852–0.855)—modest opposing shifts in cross-module redundancy and synergy move multiple parcels across the zero-rank threshold without large univariate PC changes. Anatomically, broadcaster gains concentrated in ventral anterior and ventral posterior thalamus (vTHA) (26), striatum, and hippocampus—aligning with primate-human CSTC loop organization (18), prefrontal rTMS modulation of caudate dopamine release and fronto-striatal coupling (15, 16), network-targeted rTMS modulation of cortical-hippocampal connectivity (31), and the thalamus's role as an integrative multi-network hub (32). In dynamic causal modeling of these scans, Castrillon et al. showed that 1 Hz frontal rTMS reduced frontal self-inhibition and uncoupled 11 of 16 cortico-cortical pathways (17). As dampened prefrontal hubs lose relative redundant dissemination, interconnected thalamo-striato-hippocampal hubs rise in broadcaster rank.

Comparing these dynamics with classic psychedelics highlights a clear divergence. Psilocybin desynchronizes cortical and hippocampal networks while LSD replicates cortical desynchronization (1); classic psychedelics expand FPN and DAN gateways alongside workspace-mean redundancy PC and—in three of four conditions—synergy PC (11); and LSD alters thalamocortical functional coupling (12) and CSTC effective connectivity via 5-HT₂A-dependent thalamo-cortical and 5-HT₂A-independent striato-thalamic pathways (13). After 1 Hz frontal rTMS, FPN broadcasters shifted in the same direction, yet DAN and workspace-mean PCs remained flat and cortical losses mirrored subcortical broadcaster gains—indicating zero-sum cortico-subcortical redistribution rather than psychedelic-like global participation expansion.

Limitations bound causal inference. Active superior temporal gyrus stimulation was not a passive sham (17, 33): s011's artifact-free control response rendered full-sample FPN site specificity inconclusive (significant at N = 20 against control and occipital targets), and SUB showed no site specificity. Role and sub-region families were outcome-informed exploratory follow-ups, subcortical fMRI carries lower SNR and single-module PC grouping (attenuating under ≥ 80% coverage), slice-timing, distortion, and conditional-null corrections (28) were unavailable, and residual motion confounding cannot be excluded (24). Nevertheless, ΦID role decomposition uncovers structured cortico-subcortical reorganization invisible to whole-graph averages, providing a falsifiable circuit phenotype for preregistered, sham-controlled neuromodulation trials.

## Data availability statement

Source fMRI data are available on OpenNeuro (ds001927 v2.1.0; https://doi.org/10.18112/openneuro.ds001927.v2.1.0). Aggregate tables, figures, and the executed canonical R notebook are at https://github.com/Parssayousefi/TMS_GWT (full inventories in Supplementary Data 1); external HCP and psychedelic references were not reanalyzed.

## Ethics statement

The original study reported institutional ethics approval and written informed consent (17). Secondary-use determination for these public deidentified data will be entered before submission.

## Funding

[Author declaration to be completed before submission.]

## Conflict of interest

[Author declaration to be completed before submission.]

## Author contributions

[Author contributions and author details to be supplied before submission.]

## Acknowledgments

We thank the OpenNeuro ds001927 investigators and participants. AI assistants supported verification scripting and text editing; the authors verified all code, numbers, and interpretations and take full responsibility for the manuscript.

## References

1. Siegel JS, Subramanian S, Perry D, Kay BP, Gordon EM, Laumann TO, et al. Psilocybin desynchronizes the human brain. Nature (2024) 632:131-138. doi: 10.1038/s41586-024-07624-5

2. Beynel L, Powers JP, Appelbaum LG. Effects of repetitive transcranial magnetic stimulation on resting-state connectivity: A systematic review. Neuroimage (2020) 211:116596. doi: 10.1016/j.neuroimage.2020.116596

3. Luppi AI, Mediano PAM, Rosas FE, Holland N, Fryer TD, O’Brien JT, et al. A synergistic core for human brain evolution and cognition. Nat Neurosci (2022) 25:771–782. doi: 10.1038/s41593-022-01070-0

4. Mediano PAM, Rosas FE, Luppi AI, Carhart-Harris RL, Bor D, Seth AK, et al. Toward a unified taxonomy of information dynamics via Integrated Information Decomposition. Proc Natl Acad Sci U S A (2025) 122:e2423297122. doi: 10.1073/pnas.2423297122

5. Dehaene S, Kerszberg M, Changeux JP. A neuronal model of a global workspace in effortful cognitive tasks. Proc Natl Acad Sci U S A (1998) 95:14529-14534. doi: 10.1073/pnas.95.24.14529

6. Mashour GA, Roelfsema P, Changeux JP, Dehaene S. Conscious processing and the global neuronal workspace hypothesis. Neuron (2020) 105:776–798. doi: 10.1016/j.neuron.2020.01.026

7. Williams PL, Beer RD. Nonnegative decomposition of multivariate information. arXiv [preprint] (2010) arXiv:1004.2515. doi: 10.48550/arXiv.1004.2515

8. Barrett AB. Exploration of synergistic and redundant information sharing in static and dynamical Gaussian systems. Phys Rev E (2015) 91:052802. doi: 10.1103/PhysRevE.91.052802

9. Guimerà R, Nunes Amaral LA. Functional cartography of complex metabolic networks. Nature (2005) 433:895-900. doi: 10.1038/nature03288

10. Luppi AI, Mediano PAM, Rosas FE, Allanson J, Pickard J, Carhart-Harris RL, et al. A synergistic workspace for human consciousness revealed by Integrated Information Decomposition. eLife (2024) 12:RP88173. doi: 10.7554/elife.88173

11. Yousefi P, Shinozuka K, Vizeli P, Holze F, Becker AM, Muller F, et al. Psychedelics restructure the global workspace of consciousness. bioRxiv [preprint] (2026). Version 1. doi: 10.64898/2026.09.28.755172v1

12. Preller KH, Burt JB, Ji JL, Schleifer CH, Adkinson BD, Stämpfli P, et al. Changes in global and thalamic brain connectivity in LSD-induced altered states of consciousness are attributable to the 5-HT2A receptor. eLife (2018) 7:e35082. doi: 10.7554/eLife.35082

13. Preller KH, Razi A, Zeidman P, Stämpfli P, Friston KJ, Vollenweider FX. Effective connectivity changes in LSD-induced altered states of consciousness in humans. Proc Natl Acad Sci U S A (2019) 116:2743-2748. doi: 10.1073/pnas.1815129116

14. Rossi S, Antal A, Bestmann S, Bikson M, Brewer C, Brockmöller J, et al. Safety and recommendations for TMS use in healthy subjects and patient populations, with updates on training, ethical and regulatory issues: Expert Guidelines. Clin Neurophysiol (2021) 132:269-306. doi: 10.1016/j.clinph.2020.10.003

15. Alkhasli I, Sakreida K, Mottaghy FM, Binkofski F. Modulation of Fronto-Striatal Functional Connectivity Using Transcranial Magnetic Stimulation. Front Hum Neurosci (2019) 13:190. doi: 10.3389/fnhum.2019.00190

16. Strafella AP, Paus T, Barrett J, Dagher A. Repetitive transcranial magnetic stimulation of the human prefrontal cortex induces dopamine release in the caudate nucleus. J Neurosci (2001) 21:RC157. doi: 10.1523/JNEUROSCI.21-15-j0003.2001

17. Castrillon G, Sollmann N, Kurcyus K, Razi A, Krieg SM, Riedl V. The physiological effects of noninvasive brain stimulation fundamentally differ across the human cortex. Sci Adv (2020) 6:eaay2739. doi: 10.1126/sciadv.aay2739

18. Haber SN, Knutson B. The reward circuit: linking primate anatomy and human imaging. Neuropsychopharmacology (2010) 35:4-26. doi: 10.1038/npp.2009.129

19. Castrillon G, Sollmann N, Kurcyus K, Razi A, Krieg SM, Riedl V. The physiological effects of non-invasive brain stimulation fundamentally differ across the human cortex. OpenNeuro [dataset]. Version 2.1.0 (n.d.). doi: 10.18112/openneuro.ds001927.v2.1.0

20. Esteban O, Markiewicz CJ, Blair RW, Moodie CA, Isik AI, Erramuzpe A, et al. fMRIPrep: a robust preprocessing pipeline for functional MRI. Nat Methods (2019) 16:111-116. doi: 10.1038/s41592-018-0235-4

21. Power JD, Barnes KA, Snyder AZ, Schlaggar BL, Petersen SE. Spurious but systematic correlations in functional connectivity MRI networks arise from subject motion. Neuroimage (2012) 59:2142-2154. doi: 10.1016/j.neuroimage.2011.10.018

22. Whitfield-Gabrieli S, Nieto-Castanon A. CONN: A functional connectivity toolbox for correlated and anticorrelated brain networks. Brain Connect (2012) 2:125-141. doi: 10.1089/brain.2012.0073

23. Behzadi Y, Restom K, Liau J, Liu TT. A component based noise correction method (CompCor) for BOLD and perfusion based fMRI. Neuroimage (2007) 37:90-101. doi: 10.1016/j.neuroimage.2007.04.042

24. Ciric R, Wolf DH, Power JD, Roalf DR, Baum GL, Ruparel K, et al. Benchmarking of participant-level confound regression strategies for the control of motion artifact in studies of functional connectivity. Neuroimage (2017) 154:174-187. doi: 10.1016/j.neuroimage.2017.03.020

25. Schaefer A, Kong R, Gordon EM, Laumann TO, Zuo XN, Holmes AJ, et al. Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. Cereb Cortex (2018) 28:3095-3114. doi: 10.1093/cercor/bhx179

26. Tian Y, Margulies DS, Breakspear M, Zalesky A. Topographic organization of the human subcortex unveiled with functional connectivity gradients. Nat Neurosci (2020) 23:1421-1432. doi: 10.1038/s41593-020-00711-6

27. Wu GR, Liao W, Stramaglia S, Ding JR, Chen H, Marinazzo D. A blind deconvolution approach to recover effective connectivity brain networks from resting state fMRI data. Med Image Anal (2013) 17:365-374. doi: 10.1016/j.media.2013.01.003

28. Liardi A, Rosas FE, Carhart-Harris RL, Blackburne G, Bor D, Mediano PAM. Null models for comparing information decomposition across complex systems. PLoS Comput Biol (2025) 21:e1013629. doi: 10.1371/journal.pcbi.1013629

29. Blackburne G, Liardi A, Mallaroni P, McAlpine R, Carhart-Harris R, Timmermann C, et al. Psychedelics restructure information in the human brain. bioRxiv [preprint] (2026). Version 2. doi: 10.64898/2026.10.01.755915v2

30. Winkler AM, Ridgway GR, Webster MA, Smith SM, Nichols TE. Permutation inference for the general linear model. Neuroimage (2014) 92:381-397. doi: 10.1016/j.neuroimage.2014.01.060

31. Wang JX, Rogers LM, Gross EZ, Ryals AJ, Dokucu ME, Brandstatt KL, et al. Targeted enhancement of cortical-hippocampal brain networks and associative memory. Science (2014) 345:1054-1057. doi: 10.1126/science.1252900

32. Hwang K, Bertolero MA, Liu WB, D'Esposito M. The Human Thalamus Is an Integrative Hub for Functional Brain Networks. J Neurosci (2017) 37:5594-5607. doi: 10.1523/JNEUROSCI.0067-17.2017

33. Duecker F, Sack AT. Rethinking the role of sham TMS. Front Psychol (2015) 6:210. doi: 10.3389/fpsyg.2015.00210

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
