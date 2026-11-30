# ds001927 processing, 27–29 November 2026

## Complete cohort and first results, verified 29 November

The full downstream queue completed at **13:16:06 Zurich on 28 November**:
23 participants and 136 motion-passing scans, with no pending or held
participants. All completed batches have validated promoted regional signals
and HRF outputs. The two excluded scans remain s017/FRO/pre and s022/CTR/pre;
21 participants therefore contribute complete four-scan primary contrasts.
Those same 21 also have complete six-scan secondary data. The other passing
scans from the two excluded participants were processed but were not substituted
into the complete-case comparisons.

The raw PID analysis completed at **13:17:44 Zurich**. It includes all 16 atoms
at lags 1 and 2, the two primary endpoints, bounded secondary families,
stricter motion/coverage checks and primary leave-one-participant-out analyses.
All 504 empirical two-region cases matched the original MATLAB estimator,
maximum absolute error 7.55e-15 nats. All 126 analyzed signal hashes are distinct
and matched their released inputs on recheck; all frozen analysis-source hashes
also matched. Independently reconstructed primary contrasts, exact sign-flip
p-values and pair-level summaries agree with the saved results.

Neither primary site effect is supported: PhiR +0.001881 nats, family-wise
p=.8642; storage -0.015023 nats, p=.9509. The raw workspace-role follow-up on
29 November found no corrected network-role effect. Full results, comparison
with Yousefi, coverage limits and verification receipts are in the
[new results note](DS001927_PID_WORKSPACE_RESULTS_20261129.md).
Conditional-null normalization remains pending; no such job is claimed to
be running. The participant-processing queue has finished, rather than stalled.

The supervisor recovered from a temporary Windows status-file sharing error
at 11:11 on 28 November. A guard log also contains a restart message after a
successful exit because its process exit-code field was blank. These log
messages do not override the completed batch receipts or final validated
outputs. The historical snapshots below describe earlier states, not the
current queue.

## Full-cohort queue and PID handoff, 28 November, 10:38 Zurich

All 23 participants have now received a limited visual review of native
extraction/GM, standard-space anatomy and the six BOLD references, with the
source hashes verified. No gross extraction failure was apparent in the
displayed planes. Inferior frontal and temporal dropout varies across runs;
these reviews permit denoising and do not substitute for signal/coverage gates.
The existing motion exclusions remain: s017/FRO/pre and s022/CTR/pre. The queue
processes all 136 passing scans, including the other scans from these two people.

The s002/s003 batch finished at 09:08:22, taking 17 min 58 s. Together with the
s001 pilot, 18 scans from three participants have validated regional signals,
deconvolution and HRF outputs. s004/s005 started at 10:11. At 10:22 a persistent
supervisor adopted that live batch and selected all 23 participants, skipping
only checksum-verified completed work. Subsequent two-person batches launch
automatically. The supervisor uses up to 12 CONN/HRF workers and four input/output
workers, lowering MATLAB concurrency when another project needs RAM. A separate
24-worker hyperventilation job was observed at 10:30; the workstation is shared.

s004/s005 completed at 10:36:57 (25 min 53 s under the shared load). The
supervisor verified/promoted all 60 files, cleaned the batch scratch without
warnings and automatically started s006/s007 at 10:37:23 with 12 workers.
The current total is five completed participants / 30 scans; 18 participants
and 106 motion-passing scans remain downstream. At the two observed batch
durations, about 3–5 further hours is a reasonable estimate for the initial
full-cohort PID comparisons, conditional on resource/licence availability and
the remaining QC gates. This is an estimate, not a completed result.

The supervisor prevents automatic system sleep while it runs. A guard restarts
an unexpectedly exited supervisor up to twice and re-adopts its identified live
child. Known temporary MATLAB licence failures receive up to three batch
attempts with five-minute backoff. Unknown or QC failures hold the affected
participants while independent work continues; no threshold is relaxed and PID
does not silently omit held participants. A `PAUSE` file in the supervisor's log
directory prevents the next batch; it does not interrupt an active batch.
This is not a guarantee against a shutdown, an unavailable VPN, or a persistent
software failure. Status/heartbeat files make those conditions inspectable.

Completed batches keep source BIDS/fMRIPrep images, regional signals, HRFs,
logs, manifests, output hashes and an archived CONN project. After validating
all five promoted files per scan, only that batch's regenerable CONN input,
intermediate-image/project scratch and temporary directories are removed.
Resolved absolute paths are restricted to the named E: batch and linked paths
are rejected. Orphan MATLAB display helpers are restricted to completed TMS
batches and require both their OS and declared parents to be absent. Other
projects' live MATLAB sessions are preserved.

The coverage set was frozen at 10:27, before empirical PID outcomes:

| Analysis | Participants | Regions | Unordered pairs | HCP workspace regions |
| --- | ---: | ---: | ---: | ---: |
| FRO versus CTR, >=50% in every required scan | 21 | 347 | 60,031 | 169 |
| Same comparison, >=80% sensitivity | 21 | 239 | 28,441 | 115 |
| Six-run secondary comparison, >=50% | 21 | 343 | 58,653 | 168 |

The main set contains 54 visual, 58 somatomotor, 36 dorsal-attention,
46 salience/ventral-attention, 1 limbic, 39 control, 60 default-mode and
53 subcortical parcels. Thus it spans major systems but has particularly poor
limbic representation; results must be described as covering the analyzed
parcels, not the entire brain or a complete global workspace.

`setup/run_ds001927_pid.py --wait` is queued behind the full-cohort release.
It uses the existing vectorized Gaussian MMI implementation to retain all
16 atoms and calculate the storage endpoint absent from the original five
matrix outputs. This is a separately recorded analysis adapter; the original
MATLAB estimator and preprocessing helpers remain unchanged. A synthetic
347-region/592-time-point benchmark computed 60,031 pairs in 0.214 s, excluding
I/O and startup. Across 64 two-region cases at lags 1 and 2, all atoms matched
the original two-argument MATLAB `PhiIDFull` to maximum error 9.99e-16 nats.
Empirical results still require new MATLAB parity checks throughout this cohort.

After validating the complete signal inventory, the automatic analysis runs
the fixed two-primary-endpoint family, 12 secondary mode contrasts, the two
Aachen-motivated synergy contrasts, stricter FD/coverage and lag sensitivities,
and leave-one-participant-out tests. It enumerates all participant sign patterns,
with a participant as the unit of inference and no continuous FD covariate.
Conditional-null normalization remains a separate pending step. No empirical
PID findings were available when this update was written.

Twenty-two focused tests pass, including an independent exhaustive reference
for the maximum-t inference, within-person contrast construction, process-ID
reuse, output checksums, missing outputs, safe cleanup, adaptive worker counts
and the prior QC/geometry guards. A synthetic end-to-end handoff also verifies
the smaller OCC coverage set and the exact declared test-family inventories.
A controlled supervisor-only restart was recovered automatically without
interrupting or duplicating the live MATLAB batch. Cleanup was exercised on
the two completed batches and their promoted outputs reverified afterwards.
Live status files:

- `logs/ds001927_downstream_20261127/full_cohort_20261128/status.json`
- `output/ds001927_pid_20261128/status.json`
- `PROVENANCE/ds001927_preprocessing_20261126/common_coverage_freeze_20261128.json`

## Recovery and current status, 28 November, 08:47 Zurich

All 23 participants finished fMRIPrep by 17:49 Zurich on 27 November. All
138 scans have derivative QC receipts, with 136 passing the configured motion
gate. Only s017/FRO/pre and s022/CTR/pre fail. Twenty-one participants meet
the four-scan primary motion criteria, both configured and strict. These are
motion-eligible counts, not final anatomical/signal inclusion decisions.

The six s001 CONN scans completed successfully at 17:01 on 27 November, but
the new adapter incorrectly required the cleaned outputs to retain fMRIPrep's
97×115×97 array dimensions. Production `Setup.voxelresolution=1` instead uses
CONN's saved 91×109×91 analysis-reference grid. Array shape alone does not
identify the anatomical template or imply a new normalization. The waiting
s002/s003 dispatcher consequently stopped, and no downstream computation ran
overnight after that failure.

The repaired check reads the actual CONN project, verifies scan identities,
TR=1.25 s and all 592 retained volumes, and compares each export's dimensions
and affine to its saved analysis reference. All six copied exports match
their direct denoised files by SHA256 and their full payloads are finite and
nonempty. Canonical atlas resampling by world coordinates preserves all 454
labels; the atlas itself remains the NLin2009cAsym atlas. CONN's export header
has a zero temporal zoom, so acquisition TR is verified against the saved
project and propagated manifest rather than inferred from that header.

The narrow recovery preserves the original failure receipts and resumes at
parcellation. All six regional arrays are 592×454, finite and nonconstant.
rsHRF completed all six scans at 08:46:52 and passed final signal, HRF and
TR-dependent lag checks. Deconvolved signals differ from both their inputs and
simple z-scores; 30 verified output files were promoted to the isolated dataset
branch. The replacement s002/s003 dispatcher is live; the validated pilot
dependency is satisfied and it now checks CPU/RAM headroom before dispatching
12 workers. No production numerical script or QC
threshold changed. Twelve targeted adapter/dispatch tests pass, including
rejection of a wrong affine, wrong volume count and mismatched grid.

Current recovery evidence:

- `PROVENANCE/ds001927_preprocessing_20261126/downstream_pilot_s001_grid_recovery_20261128.json`
- `logs/ds001927_downstream_20261127/pilot_s001/conn_output_validation.json`
- `logs/ds001927_downstream_20261127/pilot_s001/status.json`
- `logs/ds001927_downstream_20261127/reviewed_s002_s003_20261128_queue/status.json`

Remaining work includes the other participants' anatomical review and
denoising/deconvolution, common coverage and signal release, then the planned
PID comparisons. This recovery is not a completed full-cohort analysis.

## CPU resource recovery, 28 November

Sixteen leftover `MATLABWindow.exe` display processes were consuming most of
the workstation CPU after all MATLAB computation had ended. For every process,
both its OS parent and declared MATLAB parent were absent, and no MATLAB session
was live. Only those individually verified display processes were terminated;
no data files or MATLAB compute processes were changed. A subsequent two-second
host sample fell to 14.4% CPU. The earlier high utilization therefore included
wasted display-process activity and was not evidence of useful pipeline
throughput. The exact process identities and checks are recorded in
`PROVENANCE/ds001927_preprocessing_20261126/orphan_matlab_display_cleanup_20261128.json`.
Future resource checks should distinguish live numerical workers from orphan
display processes before increasing concurrency.

After CPU headroom returned, the s002/s003 dispatcher automatically started
the 12-scan batch at 08:50:24 Zurich. Its current phase is input preparation,
followed by 12-worker CONN and rsHRF; inference remains gated.

## Parallel downstream processing, 16:57 Zurich

fMRIPrep has completed for 21/23 participants including the two pilots; s021
is running and s023 is queued. No preprocessing container was restarted to
change its CPU allocation. The six reviewed s001 scans are now progressing
through CONN in six separate MATLAB workers, concurrently with fMRIPrep.
Their logs have passed segmentation and reached ROI import. MATLAB, Signal,
Wavelet and Parallel Computing licences were available through the VPN.

The new adapter `setup/run_ds001927_downstream.py` calls the copied production
CONN-input and parcellation helpers, and runs execution copies of the CONN and
rsHRF scripts. Only runtime paths and worker counts change in those MATLAB
copies; reverse replacement reproduces the source bytes. All 104 unchanged
helpers and three staged settings-only scripts pass the source checks. Each
scan must have an anatomical-review receipt and pass the existing motion gate
for the exact retained contiguous window. No new censoring or group-level
motion regression is introduced. Parcellated and deconvolved outputs are
validated before checksum-verified promotion to the isolated dataset branch.

The s002 and s003 native extraction, standard-space alignment and six-run BOLD
montages have also been inspected and their source hashes verified. Their
inferior signal loss remains a coverage limitation. These reviews permit
denoising for signal QC, not PID inference. A bounded queue will start their
12-scan batch with 12 CONN/HRF workers only after the s001 pilot validates,
fMRIPrep completes, no ds001927 container remains active, and sufficient CPU
and memory are available. A failure or renewed user pause stops dispatch.
The remaining cohort is not automatically approved by this queue.

At 16:55 Zurich, a two-second host measurement was 99.8% CPU with 125.9 GiB
available RAM during the overlap. This is instantaneous utilization, not a
measured end-to-end speedup. Docker reports container activity only; the MATLAB
workers run on Windows. No GPU execution was added to the production pipeline.

Ten targeted tests pass, covering motion/window rejection, scan identity,
unchanged MATLAB numerical definitions, dependency completion, user pause and
resource limits. The real 12-scan preflight also passes. End-to-end signal/HRF
validation is still pending while the pilot runs. The live states are:

- `logs/ds001927_downstream_20261127/pilot_s001/status.json`
- `logs/ds001927_downstream_20261127/reviewed_s002_s003_queue/status.json`
- `PROVENANCE/ds001927_preprocessing_20261126/cohort_queue.json`

The fMRIPrep queue's historical `no_downstream_analysis_started` field is not a
live downstream-processing tracker. No PID outcomes have been calculated;
common regional coverage and denoised/deconvolved signal release remain
required before the planned information-decomposition comparison.

## Earlier restart at 14:03 Zurich

The user explicitly resumed the five unprocessed participants after a pause
to free the workstation. The sequential queue restarted at 14:03 Zurich time
with s018; s019, s020, s021 and s023 follow automatically. One participant is
processed at a time, with the same pinned fMRIPrep image and acquisition/QC
settings. The local `cohort_queue.json` is the live status; Git stores a
point-in-time copy.

Before this restart, 18/23 participants had completed fMRIPrep: the two pilots
and s002–s017. All 108 expected scans have complete derivatives. Of those,
106 pass the primary scan-motion gate, and 16 participants have all four
passing FRO/CTR scans required for the main contrast. This is motion
eligibility, not a completed anatomical or downstream signal release. At that
restart, ds001927 denoising, deconvolution and PID analysis had not started.

## Why the queue stopped

At 05:15 Zurich time, s017 finished fMRIPrep successfully, but the queue
misread the QC command's exit status. The QC command returns 0 when every scan
passes motion, 3 for complete files with motion exclusions/review, and 2 for
incomplete/invalid files. The original queue accepted 0/1, so it incorrectly
reported incomplete derivatives when the valid exclusion returned 3.

s017's frontal baseline has maximum-axis rotation 3.4996 degrees, exceeding
the unchanged 3.15-degree limit. That scan and the participant's main FRO/CTR
contrast remain excluded. The earlier s022 control-baseline exclusion also
remains. The bug was in orchestration, not an altered motion threshold or
image-processing calculation.

## Recovery and checks

The completed s017 container identity and successful exit were verified. A
fresh QC command in a separate audit folder returned the expected 3; all six
run identities, confound hashes, motion values and inclusion decisions matched
the original receipt exactly. Missing review figures were generated, without
rerunning fMRIPrep or automatically approving anatomy.

The runner now validates the exit code against the QC receipt, accepts a
complete motion-exclusion result, and continues to stop on missing files,
crashes or inconsistent receipts. It saves successful fMRIPrep completion
before subsequent QC checks. Explicit resumption verifies the original subject
selection, completed prefix, input hashes and completion receipts; it refuses
active/unreconciled queues and uses an exclusive process lock. Eight regression
tests passed, plus the real s017 QC-command check. No production numerical
script, existing-cohort result or frozen HCP input was changed.

The pause/failure snapshots are retained in
`PROVENANCE/ds001927_preprocessing_20261126/`. The recovery receipt is
`qc_exit_recovery_20261127.json`; `cohort_queue.json` records the resumed runner
hash and remaining participants. Reproduction helpers:
`setup/run_ds001927_cohort.py`, `setup/reconcile_ds001927_qc_stop.py`, and
`setup/test_run_ds001927_cohort.py`.
