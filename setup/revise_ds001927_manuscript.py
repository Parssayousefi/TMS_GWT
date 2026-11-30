"""Apply the bounded manuscript-only review response to a separate revision."""
from pathlib import Path
import hashlib
import json
import shutil

ROOT=Path(__file__).resolve().parents[1]
OLD=ROOT/'manuscript/ds001927_brief_report/20261130'
OUT=ROOT/'manuscript/ds001927_brief_report/20261130_revised'
EVIDENCE=ROOT/'output/ds001927_review_response_20261130'

def main():
    text=(OLD/'manuscript_source.md').read_text(encoding='utf-8')
    blocks=text.split('\n\n')
    changed=[]
    def replace(prefix,new):
        ids=[i for i,b in enumerate(blocks) if b.startswith(prefix)]
        assert len(ids)==1,(prefix,ids)
        i=ids[0]
        changed.append({'paragraph':prefix,'old_words':len(blocks[i].split()),'new_words':len(new.split())})
        blocks[i]=new

    replace('Psychedelics alter the distribution',
        'Psychedelics alter the distribution of redundant and synergistic interactions across an information-defined global workspace. Whether nonpharmacological stimulation produces related changes in workspace communication roles remains unresolved. We applied integrated information decomposition to an open, within-participant resting-state functional magnetic resonance imaging dataset acquired before and after frontal, occipital, and active temporoparietal control stimulation. Twenty-one participants passed the analysis quality criteria. A common graph contained 347 regions, including 169 regions from an independently defined Human Connectome Project workspace. Regions were classified as gateways or broadcasters using established relative synergy and redundancy participation ranks. After frontal stimulation, frontoparietal-network broadcaster counts decreased by 1.62 regions (95% confidence interval [−2.77, −0.47]; maximum-t family-wise p = .021 across four focused network-role outcomes). Age and sex adjustment retained this association (p = .024). However, the frontal-versus-control difference was uncertain (−1.86 regions, confidence interval [−4.92, 1.20]; p = .429). The exploratory within-frontal result had p = .053 across all 16 network-role outcomes, diminished under stricter coverage, and remained negative but imprecise at a longer lag. Neither graph-averaged integration nor storage showed a supported site contrast. Participation-component analyses did not establish a general increase in synergy. These findings identify a possible frontoparietal role redistribution after frontal stimulation, with limited evidence for stimulation-site specificity. They distinguish correspondence in workspace-role assignments from correspondence in the information-processing changes underlying those assignments.')
    replace('The literature motivates a directional expectation',
        'The literature motivates a directional expectation for role redistribution more directly than for graph-averaged information. Increased FPN gateway assignments would be compatible with the psychedelic observations, whereas ΦR and storage can reflect several combinations of information components. We retained two-sided tests to accommodate departures from the pharmacological pattern: a network might change its relative role without showing the workspace-wide participation increases observed under drugs.')
    replace('We analyzed OpenNeuro dataset',
        'We analyzed OpenNeuro dataset ds001927, version 2.1.0 [@dataset2019]. The release contains 23 participants with frontal, occipital, and temporoparietal control sessions, each including resting-state imaging before and after stimulation. Sessions were counterbalanced on separate days; exact intersession intervals were unavailable. All targets were left-hemispheric, localized from individual pretreatment independent-component maps matched to template networks, and stimulated under neuronavigation. Stimulation comprised 1,200 pulses at 1 Hz over 20 minutes at 100% of resting motor threshold. Poststimulation imaging began approximately six minutes later. The frontal target was dorsoanterior prefrontal cortex, associated with the salience network in the original atlas; occipital and control targets were the occipital pole and superior temporal gyrus. The control received active stimulation [@castrillon2020].')
    replace('CONN denoising included',
        'CONN denoising included five white-matter and five cerebrospinal-fluid components, motion parameters and their derivatives, linear detrending, and 0.008–0.09 Hz filtering, without global-signal regression or additional spatial smoothing [@whitfield2012; @behzadi2007]. Denoising preceded extraction of regional signals using Schaefer-400 seven-network cortex plus Tian scale-4 subcortex (54 regions); subcortical regions formed the eighth participation module [@schaefer2018; @tian2020]. Regional signals then underwent rsHRF MATLAB v2.5 deconvolution using order-3 gamma functions, a 1-SD event threshold, 24-s response length, and iterative Wiener deconvolution at TR = 1.25 s [@wu2013; @yousefi2026]. Exact settings, processing order, resource identities, and file hashes are supplied in Supplementary Data 1. Finite values, variance, retained length, and deconvolution outputs were checked before information decomposition.')
    replace('To avoid interpreting missing signal',
        'To avoid interpreting missing signal as an intervention effect, we fixed one common parcel set before outcome estimation. The 26 November plan required at least 50% functional-mask overlap in every frontal and control scan from every retained participant. This study-specific majority-coverage rule balances within-parcel support against a common usable graph; it is not a validated universal cutoff. The resulting graph contained 347 regions and 60,031 unordered, nonself pairs, identical across primary conditions. Inferior signal loss was already present in acquired functional images. Supplementary Figure S1 shows coverage distributions; Supplementary Data 1 lists all parcel identities, network labels, coverage fractions, and fixed workspace membership.')
    replace('We estimated Gaussian minimum-mutual-information',
        'We estimated Gaussian minimum-mutual-information ΦID at a one-sample lag (1.25 s) using the established estimator [@mediano2025; @luppi2024]. Persistent redundancy, rtr, and persistent synergy, sts, supplied the participation matrices. Primary information outcomes were redundancy-corrected integration, ΦR, and storage. For each regional pair, ΦR was joint past–future mutual information minus each region\'s own past–future mutual information, plus rtr. Storage, one of six information-processing modes, was rtr + xtx + yty + sts; xtx and yty denote information unique to the same region at both times. Quantities were averaged across the common pair set in nats and are distinct from a single multivariate measure of the entire brain.')
    replace('For each participant, the main experimental contrast',
        'For each participant, the main experimental contrast was frontal post-minus-pre change minus control change. Frontal post-minus-pre change was also estimated separately; it describes a session change that can include influences shared with other sessions. The dated 26 November plan specified the primary ΦR/storage family and main coverage/lag choices before PID estimation. On 29 November, an exploratory 16-outcome network-role analysis followed the initial PID results. The focused FPN/DAN four-role family and frontal-only comparisons were added on 30 November after inspecting those results, motivated by the Yousefi findings. Thus the focused analysis was outcome-informed exploration, not external preregistration. Its family comprised FPN and DAN gateways and broadcasters, separately for frontal-only and frontal-versus-control contrasts. We additionally report the within-frontal broadcaster result across all 16 network-role outcomes.')
    replace('The broader eight-network role inventory',
        'The full eight-network inventory is retained in Supplementary Data 1. Other families comprised FPN/DAN gateway changes plus workspace-average participation, and the two FPN participation components. Occipital comparisons retained their joint-site families. All eligible participants remained included, including one with a large control-session role change. Sensitivities examined centered age/sex predictors, stricter motion screening, 80% coverage, and a two-sample lag. Covariate-adjusted tests used nuisance-residual sign flips with refitting and the same maximum-t families; finite-sample validity is approximate because nuisance effects are estimated [@winkler2014]. Condition-level motion summaries and Spearman associations between FD and role changes were descriptive diagnostics; no continuous FD covariate was added.')
    replace('Numerical validation compared',
        'Numerical validation compared all 16 atoms in 504 empirical cases with the original MATLAB implementation (maximum absolute discrepancy 7.55 × 10⁻¹⁵ nats). Independent calculations reproduced participation ranks, role partitions, paired contrasts, and focused maximum-t values. Full recomputation also matched the influential participant\'s cached pairwise estimates. These checks validate calculation and data identity without establishing artifact-free recordings.')
    prefix='Within the frontal session, mean FPN broadcaster'
    old=next(b for b in blocks if b.startswith(prefix))
    replace(prefix,old.replace('This corresponds to a decrease', 'The same within-frontal result had p = .053 across all 16 network-role outcomes. This corresponds to a decrease'))
    replace('Age and sex adjustment retained',
        'Age and sex adjustment retained the within-frontal association (−1.62 regions, 95% CI [−2.81, −0.43], p = .024), without supporting its site contrast (p = .421). Stricter motion screening retained the same sample and results. At 80% coverage, the graph contained 239 regions, including 115 workspace and 16 FPN workspace regions; broadcaster change was −0.10, 95% CI [−0.97, 0.78], p = .989. At lag two, the estimate remained negative and similar in magnitude (−1.38), with a wider interval [−3.05, 0.29] and p = .224. This loss of significance does not establish a difference between lags. All sensitivity intervals appear in Supplementary Table S1; the broader and secondary inventories appear in Supplementary Table S2 and accompanying data.\n\nMean FD decreased by 0.008 mm after frontal stimulation and 0.009 mm after control stimulation. Its frontal change correlated descriptively with broadcaster change (Spearman ρ = .36; site-contrast ρ = .15). These diagnostics leave residual motion confounding unresolved (Supplementary Table S3).')
    replace('This exploratory reanalysis identified fewer',
        'This exploratory reanalysis identified fewer FPN workspace broadcasters after frontal stimulation under the main specification. The association survived focused correction and age/sex adjustment, but not the broader 16-role correction. Its direction is compatible with the gateway-like shift described under psychedelics; its difference from the active-control response remains uncertain. Neither primary information outcome nor participation-component tests established the broader psychedelic pattern. The result is therefore a candidate correspondence in assigned workspace roles, with unresolved specificity and mechanism.')
    replace('The distinction between counts, participation',
        'Counts, participation, and information amount describe different properties. Broadcasters have redundancy participation ranks exceeding synergy participation ranks. A region can cross this boundary because either rank changes or because other regions change their ordering. Fewer broadcasters need not imply less total redundancy or less causal output. Small participation changes can move several regions across a rank boundary, but the unsupported component tests prevent identifying a single driving process. The category counts and continuous components should therefore be interpreted together.')
    replace('The size of the candidate effect',
        'The candidate reduction concerns approximately one to two of 35 eligible FPN workspace regions. It does not imply that the entire FPN changes functional identity. Participation and ranks depend on the covered graph: rescaling counts to the original 235-region workspace would not restore missing information. Comparison with the preprint is therefore most defensible in direction and measurement definition, rather than absolute count magnitude.')
    replace('The relation to Yousefi et al.',
        'Yousefi et al. reported increased FPN and DAN gateway assignments alongside drug-dependent participation changes [@yousefi2026]. Our estimates point toward fewer FPN broadcasters and more gateways, but the gateway increase is unsupported after correction and DAN changes are small. Nor do our mean-participation results reproduce the broadly increased redundancy participation under pharmacological interventions. Different interventions might approach related role configurations through different constituent changes, but these data do not establish a shared multivariate signature. No statistical comparison of TMS and psychedelic effect maps was performed.')
    replace('The original connectivity analysis offers',
        'The original connectivity analysis provides physiological context: its dynamic causal model inferred reduced frontal self-inhibition and disruption of feedforward and feedback pathways, including uncoupling of 11 of 16 modeled connections [@castrillon2020]. This is another analysis of the same recordings. Uniform weakening of a node\'s connections would leave its participation coefficient unchanged, so relating these findings to our role assignments requires altered relative connection patterns, not reduced connectivity alone.')
    replace('The receptor interpretation requires',
        'Preller et al. found that ketanserin blocked LSD-associated connectivity and subjective effects, supporting 5-HT₂A involvement in those responses [@preller2018]. This does not establish that every workspace change requires psychedelic administration. TMS provides a nonpharmacological perturbation, but endogenous receptor signaling remains active and no receptor blockade was performed here. Our findings therefore cannot establish 5-HT₂A independence, a shared neurochemical mechanism, or a psychedelic-like subjective state.')
    replace('The active-control condition materially',
        'The active-control comparison constrains causal interpretation. A change at one site and an unsupported change at another do not establish different site effects; the direct contrast has a wide interval crossing zero. The eligible participant with a large control-session change remains included. Conversely, the unsupported contrast does not show that the control response fully explains the frontal association. Its differential size and specificity remain unresolved.')
    replace('Spatial coverage and temporal scale',
        'Spatial coverage and temporal scale further qualify interpretation. Using the same graph prevents changing parcel availability from mechanically creating a pre–post difference, but does not recover omitted regions or guarantee reliable retained signals. The stricter graph changes both the FPN denominator and the connections entering participation; its smaller estimate limits generalization beyond the main graph. The longer-lag estimate remains negative, with uncertainty overlapping the main estimate. These results do not identify an optimal coverage threshold or establish temporal-scale specificity.')
    replace('Several additional limits define',
        'Further limitations include the modest sample and sensitivity of rank-based counts to classification boundaries. Focused family-wise correction does not account for outcome-informed selection or every analysis considered. Motion decreased during the frontal session and covaried modestly with the role change, so passing scan-level QC does not eliminate residual confounding. Gaussian estimation, deconvolution assumptions, absent conditional-null normalization, and missing metadata for slice-timing and distortion correction also constrain interpretation. Finally, no subjective or clinical outcome was available, and this healthy-participant experiment does not test therapeutic efficacy or combined psychedelic–TMS treatment.')
    replace('For the intersection of psychedelic medicine',
        'For psychedelic medicine and neuromodulation, the immediate contribution is a common measurement framework. Workspace-role changes can be compared alongside connectivity and behavioral outcomes without treating them as biomarkers of clinical benefit or psychological flexibility. Even replication would require additional evidence before increased gateway assignments could be interpreted as therapeutically desirable.')
    replace('For subsequent work, the useful target',
        'A direct FPN-role test with stronger spatial coverage and a prospectively specified active-control comparison is the useful next step. Measuring both participation and categorical roles would help distinguish interaction changes from classification-boundary effects; subjective measures and receptor manipulation address separate experiential and mechanistic questions. The present analysis contributes a specific candidate: fewer FPN broadcaster assignments after frontal stimulation under the stated exploratory specification.')
    text='\n\n'.join(blocks)
    text=text.replace('Points are participant means;', 'Points are means of participant-level contrasts;')
    text=text.replace('They distinguish correspondence in workspace-role assignments from correspondence in the information-processing changes underlying those assignments.',
                      'They motivate distinguishing candidate workspace-role similarities from shared changes in underlying information processing.')
    text=text.replace('Sessions were counterbalanced on separate days; exact intersession intervals were unavailable.',
                      'The original report describes counterbalanced sessions on separate days without specifying exact intervals.')
    text=text.replace('assisted with manuscript drafting and report-preparation code.',
                      'assisted with manuscript drafting and code for report preparation and reviewer diagnostics.')
    (OUT/'manuscript_source.md').write_text(text,encoding='utf-8')

    supplement='''# Supplementary material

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

Note. Values are two-sided maximum-t FWER p values. The 16-role family includes both roles across eight networks. Families overlap and are not independent confirmations. Outside source synergy is str + stx + sty + sts, distinct from Φ/ΦR. The occipital graph has 343 regions and 168 workspace regions; its DAN estimate becomes zero at 80% coverage and negative at lag two. Conditional-null normalization was not evaluated.

Table S3. Retained-window motion by condition, mean (SD).

{{TABLES3}}

Note. N = 21 per row; 592 contiguous volumes per scan. High FD means >0.50 mm. Frontal FD change was −0.0082 mm, 95% CI [−0.0156, −0.0009]; frontal-minus-control FD change was +0.0008 mm [−0.0157, 0.0172]. Spearman associations with matched broadcaster changes were .36 and .15, respectively. These are descriptive diagnostics, not evidence that motion is absent or causal. No continuous-motion covariate was fitted; all eligible participants remain included.

## Workspace correspondence and coverage

Figure S1. (A) Percentage of eligible regions within each network assigned to the fixed HCP workspace or independently estimated TMS baseline workspace on the same 347-region graph. Pretreatment frontal/control matrices were averaged within participant before group averaging. Baseline and reference masks contain 178 and 169 regions, with 128 shared (Dice = .738; cortex-only .656; FPN .806; DAN .414). Only the external mask defines outcome-analysis membership. (B) Distribution of each parcel's minimum functional-mask coverage across all 84 required scans. Vertical lines show the planned 50% and 80% thresholds. Individual parcel identities, fractions, network labels, and memberships accompany Supplementary Data 1. Overlap and coverage summaries are descriptive. VIS = visual; SMN = somatomotor; DAN = dorsal attention; VAN = salience/ventral attention; LIM = limbic; FPN = frontoparietal; DMN = default mode; SUB = subcortical.

{{FIGURES1}}

## Reproducibility and analysis chronology

The 26 November plan preceded PID outcomes and specified lag one and the 50% graph, with lag two and 80% sensitivity checks. The common graph was frozen on 28 November; the 29 November full role inventory preceded the 30 November focused family and frontal-only exploration. The added 16-role within-frontal check uses saved participant contrasts and the unchanged exact maximum-t procedure. The full inventory, chronology records, motion summaries, coverage table, processing configuration, and relevant code are included in Supplementary Data 1.

The configuration specifies rsHRF v2.5 order-3 gamma functions, 3-fold temporal upsampling, AR(1) fitting, 1-SD event threshold, 24-s response length, localK = 2, onset-search indices fix(4/dt):fix(8/dt), dt = 1.25/3 s, and 50-iteration Wiener deconvolution with toolbox defaults. Denoising preceded parcellation and deconvolution. Fixed atlas/module/workspace identities and source hashes permit exact reconstruction. Upstream imaging still requires the public data and stated software; no private psychedelic data are included.
'''
    (OUT/'supplement_source.md').write_text(supplement,encoding='utf-8')
    data=OUT/'supplementary_data/reviewer_response'
    data.mkdir(parents=True,exist_ok=True)
    for p in EVIDENCE.iterdir():
        if p.is_file():shutil.copy2(p,data/p.name)
    chronology=data/'analysis_chronology'
    chronology.mkdir(exist_ok=True)
    for rel in ['docs/DS001927_SITE_COMPARISON_PLAN_20261126.md',
                'PROVENANCE/ds001927_preprocessing_20261126/common_coverage_freeze_20261128.json',
                'PROVENANCE/ds001927_preprocessing_20261126/workspace_role_followup_plan_20261129.json',
                'PROVENANCE/ds001927_preprocessing_20261126/focused_followup_20261130.json']:
        shutil.copy2(ROOT/rel,chronology/Path(rel).name)
    configuration={'software':{'fmriprep':'23.2.1','MATLAB':'R2025a','rsHRF':'MATLAB v2.5'},
        'order':['fMRIPrep normalization/motion correction','trim initial volumes and gate scans','CONN denoise and filter','extract parcel signals','rsHRF deconvolution','Gaussian MMI PhiID','fixed-reference workspace roles'],
        'rsHRF':{'TR':1.25,'name':'Gamma functions','order':3,'T':3,'T0':1,'dt':1.25/3,'AR_lag':1,'thr':1,'len_seconds':24,'localK':2,
                 'lag_indices':'fix(4/dt):fix(8/dt)','wiener_MaxIter':50,'wiener_smoothing_and_lowpass':'toolbox defaults, TR supplied'},
        'atlas':'Schaefer2018_400Parcels_7Networks_order_Tian_Subcortex_S4',
        'modules':'seven cortical networks; all 54 Tian scale-4 subcortical parcels in the eighth SUB module',
        'workspace':'Frozen hcp_rest_workspace_mask.npy, 235/454; covered labels and memberships exported in parcel_coverage_and_workspace.csv',
        'intersession_timing':'Original paper reports separate days; precise intervals unavailable in reviewed source materials.',
        'stimulation_source':'https://doi.org/10.1126/sciadv.aay2739',
        'source_sha256':{}}
    for rel in ['reruns/ds001927_20261126/pipeline/scripts/preprocessing/step02_hrf_deconvolution_matlab.m',
                'reruns/ds001927_20261126/pipeline/configs/dataset_configs.yaml',
                'pipeline/atlases/roi_to_network_mapping.csv',
                'pipeline/atlases/Schaefer2018_400Parcels_7Networks_order_Tian_Subcortex_S4_label.txt',
                'pipeline/results/group_analysis/hcp/rest/hcp_rest_workspace_mask.npy']:
        configuration['source_sha256'][rel]=hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()
    (data/'processing_configuration.json').write_text(json.dumps(configuration,indent=2),encoding='utf-8')
    shutil.copy2(ROOT/'reruns/ds001927_20261126/pipeline/scripts/preprocessing/step02_hrf_deconvolution_matlab.m',data/'step02_hrf_deconvolution_matlab.m')
    for name in ['prepare_ds001927_review_response.py','revise_ds001927_manuscript.py']:
        shutil.copy2(ROOT/'setup'/name,OUT/'supplementary_data/code_snapshot'/name)
    (OUT/'revision_log.json').write_text(json.dumps({'source_sha256':hashlib.sha256((OLD/'manuscript_source.md').read_bytes()).hexdigest(),
        'changes':changed,'numerical_policy':'Existing estimates and p values unchanged. New broader-family p and descriptive motion values are identified. Table precision intentionally reduced.',
        'interpretation_correction':'Longer-lag uncertainty no longer treated as evidence of an effect difference.',
        'pending_author_only_fields':['byline and affiliations','funding','conflicts','contributions','institutional secondary-analysis ethics determination']},indent=2),encoding='utf-8')

if __name__=='__main__':main()
