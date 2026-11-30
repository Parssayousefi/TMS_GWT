# Fewer frontoparietal workspace broadcasters after frontal magnetic stimulation

Brief Research Report

Main text: 3,534 words | Abstract: 208 words | 2 figures and 1 table

## Abstract

Psychedelics alter the distribution of redundant and synergistic interactions across an information-defined global workspace. Whether nonpharmacological stimulation produces related changes in workspace communication roles remains unresolved. We applied integrated information decomposition to an open, within-participant resting-state functional magnetic resonance imaging dataset acquired before and after frontal, occipital, and active temporoparietal control stimulation. Twenty-one participants passed the analysis quality criteria. A common graph contained 347 regions, including 169 regions from an independently defined Human Connectome Project workspace. Regions were classified as gateways or broadcasters using established relative synergy and redundancy participation ranks. After frontal stimulation, frontoparietal-network broadcaster counts decreased by 1.62 regions (95% confidence interval [−2.77, −0.47]; maximum-t family-wise p = .021 across four focused network-role outcomes). Age and sex adjustment retained this association (p = .024). However, the frontal-versus-control difference was uncertain (−1.86 regions, confidence interval [−4.92, 1.20]; p = .429). The exploratory within-frontal result diminished under stricter coverage and remained negative but imprecise at a longer lag. Neither graph-averaged integration nor storage showed a supported site contrast. Participation-component analyses did not establish a general increase in synergy. These findings identify a possible frontoparietal role redistribution after frontal stimulation, with limited evidence for stimulation-site specificity. They motivate distinguishing candidate workspace-role similarities from shared changes in underlying information processing.

Keywords: transcranial magnetic stimulation; integrated information decomposition; global workspace; frontoparietal network; redundancy; synergy; resting-state fMRI

## Introduction

Comparing psychedelic drugs with nonpharmacological brain stimulation requires measures that can distinguish changes in communication organization from changes in overall connectivity. Similar network descriptions can conceal different underlying processes: information may become more widely shared, more dependent on joint activity, or redistributed among regions without a corresponding change in a whole-graph average. A common information-theoretic framework could help identify which features of a psychedelic-associated network configuration are also accessible through a focal perturbation. The relevant first question is whether the interventions show related measurable changes, before attributing those changes to a shared mechanism or clinical consequence.

Global neuronal workspace theory provides one account of how information becomes available to distributed cognitive systems. Its central proposal concerns access and broadcasting across interacting processors, rather than activity in a single anatomical location (1). Resting-state imaging offers an indirect way to investigate the organization that could support these interactions. Such measurements do not establish conscious access to particular content, but can characterize communication properties of candidate workspace regions. This distinction is especially relevant when comparing an intervention associated with marked subjective effects with stimulation delivered in a conventional resting-state experiment.

Information decomposition separates statistical dependence into components that conventional correlation does not distinguish. Redundancy denotes information accessible from either source, whereas synergy denotes information accessible only when sources are considered jointly. Integrated information decomposition (ΦID) extends this distinction across time, describing how information available in the past is represented in the future (2). In human imaging, synergistic interactions have been associated with higher-order association systems, while redundant interactions are prominent in modular sensorimotor systems (3). The approach therefore provides complementary descriptors of brain organization rather than a single scale from less to more connectivity.

Luppi et al. identified a synergistic workspace and proposed complementary gateway and broadcaster roles based on the distribution of synergistic and redundant interactions across networks (4). Building on this framework, Yousefi et al. reported increased gateway assignments in frontoparietal and dorsal attention networks under classic psychedelics (5). Their preprint also distinguished role assignments from mean participation: redundancy participation increased across all six drug conditions, including MDMA and amphetamine, whereas synergy participation increased in three of four classic-psychedelic conditions. These are changes in the distribution of interactions across networks, not simply increases in total redundant or synergistic information. Moreover, the regional patterns of both participation measures distinguished drug classes. The findings motivate testing several related features of communication organization without assuming that any one feature uniquely identifies psychedelic action.

An open multisite stimulation experiment offers a useful setting for this comparison. Castrillon et al. applied the same low-frequency protocol at frontal, occipital, and temporoparietal control sites. Their analysis found widespread connectivity reductions after frontal stimulation and contrasting effects after occipital stimulation (6). The design permits paired assessment of each participant's response at more than one active site. Applying workspace-role measures to these recordings can ask whether a frontal perturbation is followed by a redistribution resembling aspects of the psychedelic findings, while retaining an experimental comparison that separates a frontal-session change from a differential effect of frontal stimulation.

We therefore reanalyzed this dataset using the information-decomposition and role definitions developed by Luppi and Yousefi. The original analysis question concerned frontal-versus-control changes in redundancy-corrected integration and information storage. Exploratory follow-up examined frontoparietal-network (FPN) and dorsal-attention-network (DAN) gateway and broadcaster counts, alongside their participation components. We distinguished three claims: a change following frontal stimulation, a change that differs from the active control condition, and correspondence with the published psychedelic pattern. Keeping these claims separate allows a potentially informative role-level finding to be evaluated without presuming either a psychedelic-like brain state or a receptor-specific explanation.

The literature motivates a directional expectation for role redistribution more directly than for graph-averaged information. Increased FPN gateway assignments would be compatible with the psychedelic observations, whereas ΦR and storage can reflect several combinations of information components. We retained two-sided tests to accommodate departures from the pharmacological pattern: a network might change its relative role without showing the workspace-wide participation increases observed under drugs.

## Method

### Dataset and study design

We analyzed OpenNeuro dataset ds001927, version 2.1.0 (7). The release contains 23 participants with frontal, occipital, and temporoparietal control sessions, each including resting-state imaging before and after stimulation. The original report describes counterbalanced sessions on separate days without specifying exact intervals. All targets were left-hemispheric, localized from individual pretreatment independent-component maps matched to template networks, and stimulated under neuronavigation. Stimulation comprised 1,200 pulses at 1 Hz over 20 minutes at 100% of resting motor threshold. Poststimulation imaging began approximately six minutes later. The frontal target was dorsoanterior prefrontal cortex, associated with the salience network in the original atlas; occipital and control targets were the occipital pole and superior temporal gyrus. The control received active stimulation (6).

The source study reported institutional ethics approval and written informed consent. This secondary analysis used publicly released, deidentified data and involved no new participant contact or intervention. Eligibility for the main analysis required all four frontal and control scans to pass the same quality criteria. Twenty-one participants were retained, comprising 12 female and nine male participants as recorded in the public metadata, with a mean age of 25.48 years (SD = 3.25; range = 19–32). Each participant contributed one paired contrast; scans and region pairs were not treated as independent observations. The public release did not provide subjective-experience scores for an imaging–phenomenology analysis.

### Preprocessing and quality control

Each resting scan contained 600 volumes acquired at a repetition time of 1.25 s. We used fMRIPrep 23.2.1 for anatomical preprocessing, motion correction, functional-to-anatomical registration, and normalization to MNI152NLin2009cAsym space at 2-mm resolution (8). A common within-participant anatomical reference was constructed from usable structural images. One visibly truncated anatomical image was omitted from reference construction, with that participant's functional scans assessed independently. Anatomical extraction, tissue segmentation, and registration were reviewed before downstream analysis. Slice-timing and susceptibility-distortion correction were not performed because the release lacked the necessary timing, phase-encoding, readout, and field-map information.

We removed eight initial volumes and evaluated the remaining contiguous series. Scan eligibility required mean framewise displacement (FD) no greater than 0.30 mm, no more than 20% of frames exceeding 0.50 mm FD, translation no greater than 3 mm, rotation no greater than 3.15°, and at least 480 s of retained data. Scattered frames were not deleted and rejoined, preserving temporal adjacency for lagged analysis. Of 138 scans, 136 passed motion screening; failures excluded two participants from the required frontal–control pairing. The analyzed scans retained 592 volumes, equivalent to 740 s. A stricter mean-FD criterion of 0.20 mm retained the same participants.

CONN denoising included five white-matter and five cerebrospinal-fluid components, motion parameters and their derivatives, linear detrending, and 0.008–0.09 Hz filtering, without global-signal regression or additional spatial smoothing (9, 10). Denoising preceded extraction of regional signals using Schaefer-400 seven-network cortex plus Tian scale-4 subcortex (54 regions); subcortical regions formed the eighth participation module (11, 12). Regional signals then underwent rsHRF MATLAB v2.5 deconvolution using order-3 gamma functions, a 1-SD event threshold, 24-s response length, and iterative Wiener deconvolution at TR = 1.25 s (5, 13). Exact settings, processing order, resource identities, and file hashes are supplied in Supplementary Data 1. Finite values, variance, retained length, and deconvolution outputs were checked before information decomposition.

### Common spatial graph and external workspace

To avoid interpreting missing signal as an intervention effect, we fixed one common parcel set before outcome estimation. The 26 November plan required at least 50% functional-mask overlap in every frontal and control scan from every retained participant. This study-specific majority-coverage rule balances within-parcel support against a common usable graph; it is not a validated universal cutoff. The resulting graph contained 347 regions and 60,031 unordered, nonself pairs, identical across primary conditions. Inferior signal loss was already present in acquired functional images. Supplementary Figure S1 shows coverage distributions; Supplementary Data 1 lists all parcel identities, network labels, coverage fractions, and fixed workspace membership.

Workspace membership came from the frozen 235-region Human Connectome Project reference used in the Yousefi analysis. Intersecting this reference with the common graph retained 169 workspace regions, including 35 FPN and 11 DAN regions. Treatment data did not determine this reference mask. Participation was calculated using connections to all 347 eligible regions, with roles assigned within the 169-region workspace. For descriptive quality assessment only, we also derived a baseline workspace from participant-averaged frontal and control pretreatment matrices and compared it with the coverage-matched reference. This baseline estimate was not substituted into the outcome analysis.

### Information measures and workspace roles

We estimated Gaussian minimum-mutual-information ΦID at a one-sample lag (1.25 s) using the established estimator (2, 4). Persistent redundancy, rtr, and persistent synergy, sts, supplied the participation matrices. Primary information outcomes were redundancy-corrected integration, ΦR, and storage. For each regional pair, ΦR was joint past–future mutual information minus each region's own past–future mutual information, plus rtr. Storage, one of six information-processing modes, was rtr + xtx + yty + sts; xtx and yty denote information unique to the same region at both times. Quantities were averaged across the common pair set in nats and are distinct from a single multivariate measure of the entire brain.

For each node and interaction matrix, the participation coefficient was one minus the sum of squared fractions of its connection weight allocated to the eight atlas modules. Larger values indicate a more even distribution across modules. Self-connections were excluded. Within the fixed workspace, synergy and redundancy participation coefficients were ranked separately using average ranks for ties. A positive synergy-minus-redundancy rank difference defined a gateway; a negative difference defined a broadcaster; zero was retained as a tie (5). Counts therefore partition the same eligible regions into three categories. Gateway increases and broadcaster decreases are related outcomes, and changing ties can prevent their magnitudes from matching exactly. We additionally summarized mean participation across the workspace and within its FPN component. These ratios and ranks are not conditional-null normalization of ΦID atoms; conditional-null normalization was not evaluated here.

The separation of workspace membership and within-workspace role assignment was maintained throughout. Membership is a fixed external spatial label in the treatment analysis; a change from broadcaster to gateway therefore changes a region's assigned role without adding it to, or removing it from, the analyzed workspace. Baseline workspace estimation instead used the difference between ranked mean synergistic and redundant connection strengths, following the reference procedure, with positive differences identifying candidate workspace regions. Averaging pretreatment matrices within participants before averaging across participants gave each person equal weight. Dice coefficients describe membership overlap on identical eligible atlas regions.

### Statistical analysis

For each participant, the main experimental contrast was frontal post-minus-pre change minus control change. Frontal post-minus-pre change was also estimated separately; it describes a session change that can include influences shared with other sessions. The dated 26 November plan specified the primary ΦR/storage family and main coverage/lag choices before PID estimation. On 29 November, an exploratory 16-outcome network-role analysis followed the initial PID results. The focused FPN/DAN four-role family and frontal-only comparisons were added on 30 November after inspecting those results, motivated by the Yousefi findings. Thus the focused analysis was outcome-informed exploration, not external preregistration. Its family comprised FPN and DAN gateways and broadcasters, separately for frontal-only and frontal-versus-control contrasts. Broader correction-family sensitivity checks are reported in Supplementary Table S2.

Inference used two-sided, studentized participant sign flips and the maximum absolute t statistic across outcomes within each family. The same sign was applied to all outcomes from a participant, preserving their dependence. All 2,097,152 sign assignments were enumerated. This procedure requires symmetric participant contrasts under the null; it does not reconstruct the original treatment-allocation randomization (14). We report mean changes, marginal 95% t confidence intervals, and family-wise corrected p values. Marginal intervals are not simultaneous intervals, so their exclusion of zero need not imply significance after correction. The four-outcome family controls focused network-role comparisons within a contrast, not the entire collection of exploratory analysis choices.

The full eight-network inventory is retained in Supplementary Data 1. Other families comprised FPN/DAN gateway changes plus workspace-average participation, and the two FPN participation components. Occipital comparisons retained their joint-site families. All eligible participants remained included, including one with a large control-session role change. Sensitivities examined centered age/sex predictors, stricter motion screening, 80% coverage, and a two-sample lag. Covariate-adjusted tests used nuisance-residual sign flips with refitting and the same maximum-t families; finite-sample validity is approximate because nuisance effects are estimated (14). Condition-level motion summaries and Spearman associations between FD and role changes were descriptive diagnostics; no continuous FD covariate was added.

Numerical validation compared all 16 atoms in 504 empirical cases with the original MATLAB implementation (maximum absolute discrepancy 7.55 × 10⁻¹⁵ nats). Independent calculations reproduced participation ranks, role partitions, paired contrasts, and focused maximum-t values. Full recomputation also matched the influential participant's cached pairwise estimates. These checks validate calculation and data identity without establishing artifact-free recordings.

## Results

### Coverage and baseline workspace correspondence

The common graph retained 76.4% of the original atlas and 71.9% of the fixed workspace. The independently derived baseline workspace contained 178 regions, sharing 128 with the 169-region covered reference (Dice = .738). Cortical-only Dice was .656; agreement was higher for the FPN (Dice = .806) than the DAN (.414). These descriptive overlaps indicate recognizable but incomplete correspondence with the reference organization (Supplementary Figure S1). They do not demonstrate identical workspace boundaries, nor do differences among session overlaps establish an intervention effect.

### Information outcomes and focused role changes

The primary frontal-versus-control contrast was +0.001881 nats for ΦR, with a 95% confidence interval of [−0.006370, 0.010133] and corrected p = .864. Storage changed by −0.015023 nats, with an interval of [−0.127744, 0.097697] and corrected p = .951. Thus neither primary information outcome supported a differential frontal response (Table 1). These intervals accommodate changes in either direction and do not establish equivalence between stimulation sites.

Within the frontal session, mean FPN broadcaster count decreased from 29.29 to 27.67, a change of −1.62 regions, 95% CI [−2.77, −0.47], focused maximum-t p = .021 (Figures 1 and 2). This corresponds to a decrease of 4.63 percentage points among the 35 eligible FPN workspace regions. FPN gateways increased from 5.62 to 6.90, a change of +1.29, 95% CI [0.09, 2.48], but this increase was unsupported after the same four-outcome correction (p = .100). Mean tied classifications increased by 0.33, reconciling the unequal broadcaster and gateway changes. DAN changes were small: +0.05 gateways and −0.10 broadcasters, with corrected p values of 1.000 and .978.

The active-control comparison did not establish frontal specificity. FPN broadcaster count increased by 0.24 during the control session, giving a frontal-minus-control change of −1.86 regions, 95% CI [−4.92, 1.20], corrected p = .429. The corresponding gateway contrast was +1.48, 95% CI [−1.71, 4.66], corrected p = .592. DAN gateway and broadcaster contrasts were +0.33 and −0.43, respectively, and were also unsupported (Figure 2). The direct comparisons remain uncertain despite the within-frontal broadcaster association.

### Participation components and sensitivity analyses

Workspace-average redundancy and synergy participation showed no supported frontal-versus-control effect (corrected p = .616 and .994; Table 1). Within FPN workspace regions, redundancy participation descriptively decreased from 0.7748 to 0.7697 after frontal stimulation, while synergy participation increased from 0.8528 to 0.8531. Neither component was independently supported within the two-component family (corrected p = .347 and .414). Their frontal-versus-control contrasts were also unsupported (p = .247 and .952). Consequently, the role-count result cannot be presented as a demonstrated decrease in redundancy participation or increase in synergy participation.

Age and sex adjustment retained the within-frontal association (−1.62 regions, 95% CI [−2.81, −0.43], p = .024), without supporting its site contrast (p = .421). Stricter motion screening retained the same sample and results. At 80% coverage, the graph contained 239 regions, including 115 workspace and 16 FPN workspace regions; broadcaster change was −0.10, 95% CI [−0.97, 0.78], p = .989. At lag two, the estimate remained negative and similar in magnitude (−1.38), with a wider interval [−3.05, 0.29] and p = .224. This loss of significance does not establish a difference between lags. All sensitivity intervals appear in Supplementary Table S1; the broader and secondary inventories appear in Supplementary Table S2 and accompanying data.

Mean FD decreased by 0.008 mm after frontal stimulation and 0.009 mm after control stimulation. Its frontal change correlated descriptively with broadcaster change (Spearman ρ = .36; site-contrast ρ = .15). These diagnostics leave residual motion confounding unresolved (Supplementary Table S3).

The secondary occipital-versus-control comparison suggested a DAN gateway increase of 0.71 regions. Its corrected p value was .048 in the four-test family spanning two networks and two active-site gateway comparisons, but .055 when both roles were included in the eight-test family. The estimate became zero with stricter coverage and reversed direction at lag two. We therefore retained it as an uncertain secondary observation, rather than a second confirmation of a common network response. The broader network-role families did not establish the frontal-versus-control FPN effect either.

## Discussion

This exploratory reanalysis identified fewer FPN workspace broadcasters after frontal stimulation under the main specification. The association survived the focused FPN/DAN maximum-t correction and age/sex adjustment. Its direction is compatible with the gateway-like shift described under psychedelics; its difference from the active-control response remains uncertain. Neither primary information outcome nor participation-component tests established the broader psychedelic pattern. The result is therefore a candidate correspondence in assigned workspace roles, with unresolved specificity and mechanism.

Counts, participation, and information amount describe different properties. Broadcasters have redundancy participation ranks exceeding synergy participation ranks. A region can cross this boundary because either rank changes or because other regions change their ordering. Fewer broadcasters need not imply less total redundancy or less causal output. Small participation changes can move several regions across a rank boundary, but the unsupported component tests prevent identifying a single driving process. The category counts and continuous components should therefore be interpreted together.

The candidate reduction concerns approximately one to two of 35 eligible FPN workspace regions. It does not imply that the entire FPN changes functional identity. Participation and ranks depend on the covered graph: rescaling counts to the original 235-region workspace would not restore missing information. Comparison with the preprint is therefore most defensible in direction and measurement definition, rather than absolute count magnitude.

Yousefi et al. reported increased FPN and DAN gateway assignments alongside drug-dependent participation changes (5). Our estimates point toward fewer FPN broadcasters and more gateways, but the gateway increase is unsupported after correction and DAN changes are small. Nor do our mean-participation results reproduce the broadly increased redundancy participation under pharmacological interventions. Different interventions might approach related role configurations through different constituent changes, but these data do not establish a shared multivariate signature. No statistical comparison of TMS and psychedelic effect maps was performed.

The original connectivity analysis provides physiological context: its dynamic causal model inferred reduced frontal self-inhibition and disruption of feedforward and feedback pathways, including uncoupling of 11 of 16 modeled connections (6). This is another analysis of the same recordings. Uniform weakening of a node's connections would leave its participation coefficient unchanged, so relating these findings to our role assignments requires altered relative connection patterns, not reduced connectivity alone.

Preller et al. found that ketanserin blocked LSD-associated connectivity and subjective effects, supporting 5-HT₂A involvement in those responses (15). This does not establish that every workspace change requires psychedelic administration. TMS provides a nonpharmacological perturbation, but endogenous receptor signaling remains active and no receptor blockade was performed here. Our findings therefore cannot establish 5-HT₂A independence, a shared neurochemical mechanism, or a psychedelic-like subjective state.

The active-control comparison constrains causal interpretation. A change at one site and an unsupported change at another do not establish different site effects; the direct contrast has a wide interval crossing zero. The eligible participant with a large control-session change remains included. Conversely, the unsupported contrast does not show that the control response fully explains the frontal association. Its differential size and specificity remain unresolved.

Spatial coverage and temporal scale further qualify interpretation. Using the same graph prevents changing parcel availability from mechanically creating a pre–post difference, but does not recover omitted regions or guarantee reliable retained signals. The stricter graph changes both the FPN denominator and the connections entering participation; its smaller estimate limits generalization beyond the main graph. The longer-lag estimate remains negative, with uncertainty overlapping the main estimate. These results do not identify an optimal coverage threshold or establish temporal-scale specificity.

Further limitations include the modest sample and sensitivity of rank-based counts to classification boundaries. Focused family-wise correction does not account for outcome-informed selection or every analysis considered. Motion decreased during the frontal session and covaried modestly with the role change, so passing scan-level QC does not eliminate residual confounding. Gaussian estimation, deconvolution assumptions, absent conditional-null normalization, and missing metadata for slice-timing and distortion correction also constrain interpretation. Finally, no subjective or clinical outcome was available, and this healthy-participant experiment does not test therapeutic efficacy or combined psychedelic–TMS treatment.

For psychedelic medicine and neuromodulation, the immediate contribution is a common measurement framework. Workspace-role changes can be compared alongside connectivity and behavioral outcomes without treating them as biomarkers of clinical benefit or psychological flexibility. Even replication would require additional evidence before increased gateway assignments could be interpreted as therapeutically desirable.

A direct FPN-role test with stronger spatial coverage and a prospectively specified active-control comparison is the useful next step. Measuring both participation and categorical roles would help distinguish interaction changes from classification-boundary effects; subjective measures and receptor manipulation address separate experiential and mechanistic questions. The present analysis contributes a specific candidate: fewer FPN broadcaster assignments after frontal stimulation under the stated exploratory specification.

## Data availability statement

The imaging data are publicly available from OpenNeuro as ds001927, version 2.1.0 (https://doi.org/10.18112/openneuro.ds001927.v2.1.0). Supplementary Data 1 contains the scalar result inventories used for this report and the corresponding analysis and figure-preparation scripts. The project repository is https://github.com/Parssayousefi/TMS_GWT. The previously published psychedelic and Human Connectome Project analyses were used as literature and fixed-reference inputs; their participant data were not reanalyzed or redistributed.

## Ethics statement

The original investigators reported institutional review board approval and written informed consent. The present work is a secondary analysis of publicly released, deidentified recordings. The responsible institution's determination concerning this secondary analysis must be entered by the authors before submission.

## Funding

[Author declaration to be completed before submission.]

## Conflict of interest

[Author declaration to be completed before submission.]

## Author contributions

[Author contributions and author details to be supplied before submission.]

## Acknowledgments

We acknowledge the investigators and participants who made the source dataset available. OpenAI Codex (GPT-6, OpenAI, accessed November 30, 2026; https://openai.com/codex/) assisted with manuscript drafting and code for report preparation and reviewer diagnostics. Figures were plotted programmatically from retained analysis outputs. The authors retain responsibility for scientific interpretation, factual accuracy, and the final submitted text.

## References

1. Mashour GA, Roelfsema P, Changeux JP, Dehaene S. Conscious processing and the global neuronal workspace hypothesis. Neuron (2020) 105:776–798. doi: 10.1016/j.neuron.2020.01.026

2. Mediano PAM, Rosas FE, Luppi AI, Carhart-Harris RL, Bor D, Seth AK, et al. Toward a unified taxonomy of information dynamics via Integrated Information Decomposition. Proc Natl Acad Sci U S A (2025) 122:e2423297122. doi: 10.1073/pnas.2423297122

3. Luppi AI, Mediano PAM, Rosas FE, Holland N, Fryer TD, O’Brien JT, et al. A synergistic core for human brain evolution and cognition. Nat Neurosci (2022) 25:771–782. doi: 10.1038/s41593-022-01070-0

4. Luppi AI, Mediano PAM, Rosas FE, Allanson J, Pickard J, Carhart-Harris RL, et al. A synergistic workspace for human consciousness revealed by Integrated Information Decomposition. eLife (2024) 12:RP88173. doi: 10.7554/elife.88173

5. Yousefi P, Shinozuka K, Vizeli P, Holze F, Becker AM, Muller F, et al. Psychedelics restructure the global workspace of consciousness. bioRxiv [preprint] (2026). Version 1. doi: 10.64898/2026.09.28.755172v1

6. Castrillon G, Sollmann N, Kurcyus K, Razi A, Krieg SM, Riedl V. The physiological effects of noninvasive brain stimulation fundamentally differ across the human cortex. Sci Adv (2020) 6:eaay2739. doi: 10.1126/sciadv.aay2739

7. Castrillon G, Sollmann N, Kurcyus K, Razi A, Krieg SM, Riedl V. The physiological effects of non-invasive brain stimulation fundamentally differ across the human cortex. OpenNeuro [dataset]. Version 2.1.0 (n.d.). doi: 10.18112/openneuro.ds001927.v2.1.0

8. Esteban O, Markiewicz CJ, Blair RW, Moodie CA, Isik AI, Erramuzpe A, et al. fMRIPrep: a robust preprocessing pipeline for functional MRI. Nat Methods (2019) 16:111-116. doi: 10.1038/s41592-018-0235-4

9. Whitfield-Gabrieli S, Nieto-Castanon A. CONN: A functional connectivity toolbox for correlated and anticorrelated brain networks. Brain Connect (2012) 2:125-141. doi: 10.1089/brain.2012.0073

10. Behzadi Y, Restom K, Liau J, Liu TT. A component based noise correction method (CompCor) for BOLD and perfusion based fMRI. Neuroimage (2007) 37:90-101. doi: 10.1016/j.neuroimage.2007.04.042

11. Schaefer A, Kong R, Gordon EM, Laumann TO, Zuo XN, Holmes AJ, et al. Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. Cereb Cortex (2018) 28:3095-3114. doi: 10.1093/cercor/bhx179

12. Tian Y, Margulies DS, Breakspear M, Zalesky A. Topographic organization of the human subcortex unveiled with functional connectivity gradients. Nat Neurosci (2020) 23:1421-1432. doi: 10.1038/s41593-020-00711-6

13. Wu GR, Liao W, Stramaglia S, Ding JR, Chen H, Marinazzo D. A blind deconvolution approach to recover effective connectivity brain networks from resting state fMRI data. Med Image Anal (2013) 17:365-374. doi: 10.1016/j.media.2013.01.003

14. Winkler AM, Ridgway GR, Webster MA, Smith SM, Nichols TE. Permutation inference for the general linear model. Neuroimage (2014) 92:381-397. doi: 10.1016/j.neuroimage.2014.01.060

15. Preller KH, Burt JB, Ji JL, Schleifer CH, Adkinson BD, Stämpfli P, et al. Changes in global and thalamic brain connectivity in LSD-induced altered states of consciousness are attributable to the 5-HT2A receptor. eLife (2018) 7:e35082. doi: 10.7554/eLife.35082

Table 1. Frontal versus active-control changes in integration, storage, and workspace-average participation.

| Outcome | Estimate | 95% CI | FWER p | Family size |
| --- | --- | --- | --- | --- |
| Integration ΦR | +0.00188 | [-0.00637, 0.01013] | .864 | 2 |
| Information storage | -0.01502 | [-0.12774, 0.09770] | .951 | 2 |
| Redundancy participation | -0.00587 | [-0.01540, 0.00367] | .616 | 4 |
| Synergy participation | -0.00016 | [-0.00111, 0.00078] | .994 | 4 |

Note. Values are within-participant differences in post-minus-pre changes, with frontal minus control defining the sign. N = 21. Confidence intervals are marginal 95% t intervals. Integration and storage use the two-outcome primary maximum-t family. Participation measures use the four-outcome literature family that also includes FPN and DAN gateway contrasts. Units for integration and storage are nats; participation coefficients are dimensionless. These families address different questions and are not independent confirmation of a shared effect.

Figure 1. Individual FPN workspace-role counts before and after stimulation. (A, B) Broadcaster counts during frontal and active temporoparietal control sessions. (C, D) Gateway counts during the same sessions. Each line joins one participant's pre–post observations; small horizontal offsets separate overlapping observations. Black diamonds show condition means. All 21 participants and the same 35 eligible FPN workspace regions are included in each panel. Within-frontal broadcaster change survives the focused four-role correction, but its direct comparison with control does not. The figure displays participant variability rather than four separate tests of significance.

![Figure 1 individual FPN roles](figures/Figure_1_individual_FPN_roles.png)

Figure 2. Focused workspace-role estimates distinguish change following frontal stimulation from a differential site response. (A) Frontal post-minus-pre change. (B) Frontal change minus control change. Points are means of participant-level contrasts; bars are marginal 95% t confidence intervals. Displayed p values are two-sided maximum-t family-wise values across the four roles within each panel. A confidence interval excluding zero is not equivalent to a corrected significant result. FPN = frontoparietal network; DAN = dorsal attention network. The same 21 participants contribute to both contrasts; panels are not independent experiments.

![Figure 2 focused role contrasts](figures/Figure_2_focused_role_contrasts.png)
