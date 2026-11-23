# Experiment index and traceability

Updated: **23 November 2026 (Europe/London)**. This is the main navigation file.
Remote status means the last output pasted by Jaime, not live monitoring.


## B extension scope: maximum800,000 genotyped (23 November)

User keeps existing pedigree n1m and requests B5-B10:g25k/50k/100k/200k/500k/800k.
No1m-genotyped case. Updated docs/experiment_B_OPT003_plan.md and
reports/B_extension_plan_20261123/scenarios.csv. These are planned scenarios;
bundle09 only supports completed B1-B4, not the extension. Missing genotype
values must be coherently transmitted/replayed and original10k overlap verified.
Prepared cache payload at800k:298.02GiB centered,447.03GiB raw integer+centered,
excluding other memory. Resource/storage feasibility unresolved; no extension
bundle or remote jobs submitted. Full Li cache available for reuse.

## Full B1-B4 scientifically passed (23 November)

Job62660508: all20 prepared/reduced workers and within-scenario checks passed.
User-transcribed evidence: reports/B_full_results_20261123/.
Fixed n1m,m50k; g500/2000/5000/10000,5 same-seed fresh-process repetitions.
Median totals70.074/82.836/98.032/133.087s, peakRSS4260.727/4931.336/7144.977/11352.156MiB.
Totals include genotype/solver preparation,Hutch++,PCA; cached full Li cost excluded.
Checks are within-scenario reproducibility, not exact-PCA accuracy or across-g equality.
Higher g25k-200k not tested; need additional genotype inputs/resource pilots.
Original raw measurements/session files still need download. Single paper PDF updated.
This supersedes pending full-output statuses below.

## Full B1-B4 scheduler completion (23 November 15:16)

Job62660508 finished exit0 on node1i25. Whole-job wallclock00:44:03,
maxRSS11.979G. Await study/full/PASSED,summary.csv,measurements.csv and
repeat_checks.csv before reporting scenario medians or scientific acceptance.
Record reports/B_preparation_20261123/full_completion.json.
This supersedes queued status below. No new submission is needed.

## Full B1-B4 submitted (23 November 14:31:55)

Job62660508, last user-pasted qstat state qw (queued). Twenty sequential
prepared/reduced workers: g500/2000/5000/10000 times five same-seed repetitions,
n1m/m50k fixed, saved Li reused. No higher g sizes submitted. Do not resubmit.
Root09_B_n1m_genotyped_20261123, logB_genotyped.o62660508.
Completion outputs: study/full/PASSED, summary.csv, measurements.csv,
repeat_checks.csv. Record reports/B_preparation_20261123/full_submission.json.
This supersedes earlier statements that the full phase was unsubmitted.

## B4 pilot scientifically passed (23 November)

User supplied PASSED, summary, checks and preparation times for job62638433.
Evidence: reports/B_pilot_results_20261123/ (transcriptions, not original downloads).
Both variants reduced+CHOLMOD: reference620.266s, prepared134.197s (4.622x),
including genotype preparation56.321s; one run per variant, not medians.
PeakRSS21059.391/11352.336MiB; retained18208/internal8208, one dCHMsimpl factor.
Gx/Hx errors4.341e-16/2.490e-16; subspace2.776e-14; IDs/RNG equal.
Full Li preparation7159.086s, separate and saved for reuse.
Next authorized manual command from09 root: bash validation/eddie_B/submit.sh full.
B1-B4 g500/2000/5000/10000, five same-seed prepared/reduced runs each.
Higher genotyped counts are not included. No full-phase job ID yet.
This supersedes pending/queued entries below.

## B pilot scheduler completion received (23 November 14:00)

Job62638433 completed with exit0 on node1i25, wallclock02:16:15,
maxRSS20.564G. This is the whole-job elapsed time, not one method's PCA time.
Scientific validation and per-method results are awaiting user exports of
study/pilot/PASSED, summary.csv, checks.csv, and study/preparation/timings.csv.
Do not claim numerical acceptance or speedup from scheduler exit0 alone.
Full B1-B4 has not been submitted. Record:
`reports/B_preparation_20261123/completion.json`.
This supersedes the queued status in historical entries below.

## Manuscript Methods revised from the supplied text (23 November)

Single current paper document: `paper/methodology_working_draft.pdf`.
It includes revised Methods and verified results up to one million pedigree animals.
The superseded methods-only PDF is archived at
`paper/archive/materials_methods_revised_20261123.pdf`; do not present it as
an alternative current document. Sources: `paper/main_draft.tex`,
`paper/methods.tex`, and `paper/results_verified.tex`.
Revision notes: `paper/materials_methods_revision_20261123.md`.

Corrections include inverse-factor order/orientation, the correlated-metafounder
factor convention, and the dimensionally consistent implemented HX algorithm.
Twelve references are recorded. Small ordinary/metafounder factor checks passed
with errors below 3e-16. These are notation checks, not new scalability runs.
Scientific package code and Eddie jobs were unchanged. B pilot62638433 remains
last observed queued; no B results have been supplied. The older writing entry
below describes the initial draft and is superseded by this revision.

## Manuscript writing workspace created (23 November)

User requests ongoing paper/methodology writing. English folder paper/:methodology_working_draft.pdf(6pages),methods.tex,results_verified.tex,references.bib,main_draft.tex,README.md implementation map,evidence_register.csv,research_log.csv,decisions_and_missing_evidence.md,source_audit.md,provenance.json. LaTeX/bibliography compile passed;citationsresolved,OPT003tablecheckedagainstCSV,resultsPDFpagevisuallyinspected. It is a WORKING methods/results excerpt,not a finished paper;no experiments or scientific codechanged.

Important paper points:U*lambda coordinates differ from conventional U*sqrt(lambda);lambda/trace spectral proportions are not empirical variances ofU*lambda. Trace parameter50=17sketch+33residualrandomvectors,upto67logicalvectorproducts. OldA timing includes fullLi,OPT003 total excludes sharedLi;do not conflate. Exactauxiliaryreduction/CHOLMOD has prior literature;no noveltyclaim. A depth increases withn. Latest rawEddieCSVs/session details stillneedcollection;independentseedHutch++accuracy pending. B62638433 lastobservedqueued;no B resultclaimed. Primaryreferences verifiedforHalko2011,Meyer2021,VanRaden2008,Masuda2017,Stranden2017,Chen2008;publisherMasuda fulltextretrievalunavailable,metadataverified. Main sourcecommits3f1fbc4/44af2a2. Next writing updates should append research_log.csv and update only verified result sections with provenance.

## B pilot submitted: job62638433 (23 November11:43:39)

User extracted09_B_n1m_genotyped_20261123 and submitted pilot. Last pasted qstat:qw,not yet running. Do not resubmit. macOS LIBARCHIVE.xattr.com.apple.provenance tar warnings did not prevent extraction/checksum verification/submission. Job log B_genotyped.o62638433 under09 root. First preparation computes and saves fullLi if no valid shared cache exists; known inbreeding cost can take hours. Pilot B4:n1m/g10k/m50k,reference versus prepared genomic,both reduced solver. Check study/pilot/PASSED,summary.csv,checks.csv and study/preparation/timings.csv after completion. Full B1-B4 phase not submitted; gate on pilot success. Submission record reports/B_preparation_20261123/submission.json.

## Experiment B ready to start: bundle09 (23 November)

User requests starting B tests in Eddie. Prepared output/09_B_n1m_genotyped_20261123.tar.gz, SHA256159a42d1d9d9ce0eb3d8fb7b7a4f5a2fdb819cf7e2ea2cd8c2bebdf965c90898;source012e04f. NOT SUBMITTED. Reuses original02 savedmillionpedigree and A1g10k/m50k genotypes; existing OPT003 versioned library checked, no installation. Pilot B4:g10k,n1m,m50k,one reference-genomic and one prepared-genomic run,BOTH reducedsolver;fullrow1moutputs and numerical/resource gates. Main cost first phase may be known~2h46m inbreeding to compute fullLiONCE; saves validated sparseLi +nestedrawgenotypeinputs under parent shared_inputs/B_n1m_A_20261117/. Durable stage START/END messages. Later phases readLi,neverrecompute.

From extracted09 root: bash validation/eddie_B/submit.sh pilot. Only after study/pilot/PASSED: bash validation/eddie_B/submit.sh full runs all B1–B4(g500,2000,5000,10000),5freshprocessreps each,20sequentialworkers. Onejobperphase64G/8h,EAemail. These gsubsets are nested WITHIN originalA1cohort usingseed500123,originalvalues/IDs preserved. B5–B8(g25k–200k) require additional transmitted genotypes and memorypilots; notsubmitted. No new pedigree/marker/genotype values simulated in09. B4numericalcomparison notoldrepeatedMasuda/fullCholesky. Worker/pairchecker frozenfrom65754e8.

Final archive local test:pilot2workers+full20workers passed at n1000,g5/20/50/100,m80. Li creation and exactreuse,nestedID/valuepreservation,and4fakeqsubguards passed. Evidence reports/B_preparation_20261123/. Localtimings are not largeperformanceforecasts. Pilot outputs study/pilot/{PASSED,summary.csv,checks.csv}; preparation study/preparation/timings.csv;full study/full/{PASSED,summary.csv,repeat_checks.csv}. The new cache is active input:do not remove in cleanup. No new remote job ID yet; await user's submission output.

## OPT003 Eddie completed: matched A1 improvement (23 November)

User pasted PASSED+summary+12checks from job62620969, exit0,node1i25,November21 12:32:33–15:03:03,wall2h30m30s,RSS19.565GiB. All18workers/12pairs passed. Saved transcription/provenance in reports/OPT003_eddie_results_20261123/. n20k/g10k/m50k,seed123,3freshprocessreps percell. Cached-full reference575.163s/19.14GiB,blocked518.796s/3.72GiB,prepared91.158s/8.36GiB. Reduced reference572.154s/15.39GiB,blocked525.277s/3.73GiB,prepared90.683s/8.37GiB. Prepared totals include55–56s genotype preparation; ~6.31x speedup (~84.15%less time) versus each reference. Cache RAM exceeds rawblocking but is below reference. Gx fixed7vectorprobe reduced62.23->2.502s; not cumulative PCA function time. Max pairerror2.529e-14(subspace),scores4.266e-15; IDs/RNG/solverclass/dimensions match. Prepared solverdifference0.475s is small relativeIQR; no strong additional reduction-speed claim atn20k.

Raw per-worker measurements/session files and shared_setup.csv not yet collected locally; transcription is not a raw export. Li excluded from algorithm totals and recorded separately. Current prepared speedup is NOT an inbreeding optimization. Next recommended confirmation:n1m,reducedonly,matchedgenomicvariants,savedfullLi; avoid expensive fullCholesky. No new job submitted. Meeting PDFs still predate OPT003 and need updating before presentation. Earlier NOT SUBMITTED/deployed statements below are historical and superseded by this completion.

## Ready OPT003 Eddie analyses: bundle08 (21 November)

User requests preparing the next tests. New frozen archive output/08_A1_OPT003_genomic_20261121.tar.gz, SHA256 e4e7c8c1f0cb18780eebd74e30b3d4c0c5b42bd1fd59847dffe011f9681a0df0. NOT SUBMITTED. Workflow source65754e8. This supersedes archive07 for actual package testing: sources exported from committed pedigreeTools3f1fbc4/RPG44af2a2,version9004. Compare frozen reference genomic handling9003 versus rawblocked9004 versus prepared9004,with BOTH cached-full and reduced solvers,3matchedseed123reps=18sequentialfreshRworkers in ONE64G/8h job;EAemail. Reference does NOT mean old repeated-solve Masuda. Same savedA1 n20k/g10k/m50k data,no resimulation. Li constructed once,hashchecked,recorded separately. New candidate library installed once in parent R-library/OPT003_3f1fbc4_44af2a2/4.4; oldA1 untouched.

Submit from extracted08 root: bash validation/eddie_opt003/submit.sh. Driver run.R,worker.R,install.R,pairgate summarise.R. Plan docs/OPT003_analysis_plan.md; instructions validation/eddie_opt003/README.md. Stage times,processRSS,medians/IQR,speedups; separate fixed7RHS Gx/Hx probes after PCA are not cumulative function times and excluded from total. Require Gx/Hx<1e-10,otherpairedmetrics<1e-6,scoreU*d<1e-10,fullIDs/RNG/solverstructure/class;oneCHOLMODfactor. study/PASSED only after18workers+12checks. Local frozen archive ran all18workers and12pairs successfully; installer actualbuild/reuse and6guard tests passed. Evidence reports/OPT003_eddie_preparation_20261121/. Future n1m confirmation should use REDUCED only and a saved fullLi; do not restart expensive full-system factorization or all sizes. No large performance result yet.

## OPT003 implemented in scientific packages (21 November)

User clarified attached genotype/blocking proposal: implemented blockOperation for ordinary/sparse/file-backed classes, plus exported prepareGx immutable prepared-genotype snapshots accepted directly by getGx/getHx/rhpca/hutchH. Both packages incremented to9004. Commits pedigreeTools3f1fbc4 and RPG44af2a2. All package tests and manualbig.matrix checks passed; BEDMatrix not installed. New library only output/production_genomic_20261121/R-library; global/Eddie libraries unchanged. Nine fresh-process actual package measurements(g1000/m4000,six RHS): frozen original1.355s/428.55MiB; newblocked1.211s/412.47MiB; newprepared0.746s/352.78MiB medians; error1.5262e-15. Details docs/OPT003_prepared_genotypes.md and reports/OPT003_genomic_20261121/.

Important: prior archive07 is the standalone prototype, not the updated OPT003 package implementation. It remains frozen; next Eddie package comparison needs a new versioned source/library bundle. No OPT003 remote submission/deployment yet. Current scientific defaults do not automatically cache all genotypes; user explicitly calls prepareGx and passes its snapshot asM. Same snapshot shared through trace/PCA. No mathematical changes to scaling,NA handling,full H or inbreeding. Auto-review initially rejected cleanup of generated documentation; subsequent read-only verification and archived copies allowed removal of only this run's roxygen extras. User work preserved.

## Genomic optimization: completed local end-to-end tests and Eddie bundle (21 November)

User authorizes completing necessary tests. Added private prepared-H operator, fresh-process worker/driver and guarded submission. 36 successful fresh R processes;18 paired full-H/Hutch++/PCA comparisons passed. Small n200/g100/m251:3distinctseeds,both H-centering settings,both Masuda solvers; setup overhead made tiny cases slower. Medium n2000/g1000/m4000:3same-seed repetitions,bothsolvers; cached-full total2.005->1.202s,RSS547.83->384.56MiB; reduced1.952->1.212s,RSS549.72->389.89MiB. Three fake-scheduler submission/tamper/duplicate checks passed. Evidence reports/genomic_prepared_full_20261121/. Shared fullLi computed once and checked per worker; its construction time recorded separately. No alternative inbreeding algorithm implemented; no package sources changed.

Ready archive output/07_A1_genomic_prepared_20261121.tar.gz, SHA256 da446e26076ba5de4c0c5b1239988de9dab9bbb50e4d2d66d427d06b715522a8. NOT SUBMITTED. Reuses saved A1 n20k/g10k/m50k input and frozen A1 library; same M as the million-animal extension. One64G/8h job,12sequentialfreshworkers (2genomicvariants x2Masudasolvers x3reps),EAemail. Script validation/genomic_prepared/submit.sh. No remote simulation or package installation. Final study/PASSED,checks.csv,summary.csv,shared_setup.csv. Large Eddie improvement still unmeasured. The Monday PDFs predate these findings; not regenerated in this testing task.

## Prepared genotype prototype (21 November)

User asks how to evaluate/adjust centering. Added standalone validation/genomic_prepared/{operator.R,evaluate.R,README.md}; no package/library/Eddie modifications. Fixedp0.5 prepare-once centered blocks, all cache in RAM. Successful local output/genomic_prepared_20261121_v2, tracked CSV evidence reports/genomic_prepared_20261121/. 44 Gx/explicit-G/Hx checks pass1e-10, both Masuda solvers, H centering, NA, five seeds. Initial attempt preserved; corrected support for dense Matrix RHS. Three same-process exploratory paired timings,g1000/m4000,six changing20-column RHS: median existing1.165s/prepared0.638s including preparation. No peakRSS or complete PCA comparison, no large-speedup claim. Next gate: fresh-process saved A1 operator comparison, then complete PCA validation. Inbreeding still dominates overall n1m setup; prepare-once genotype optimization targets repeated H products. Existing genomic_storage experiment files remain untouched.

## Confirmed internal bottleneck: inbreeding (21 November)

User-pasted getLInv by-total/by-self excerpts saved in reports/profile_1m_results_20261121/. inbreeding=9934.15 sampled seconds,99.99% of getLInv samples. Observed getLInv->getDInv->getD->inbreeding. Matrix::Diagonal is an inclusive parent, not a separate cost. Local source shows gamma=NULL inbreeding calls compiled C pedigree_inbreeding; do not suggest a simple C++ translation as the fix. Reusing validated full Li for identical pedigree can avoid repeated setup, but does not accelerate first construction. Full H/PCA must still include all animals. No scientific code changed; Monday PDFs still need updating with this evidence.

## Latest evidence: n1m profiling completed (21 November)

Job62584526 exit0, wall2:57:48, maxRSS20.542GiB. User pasted timings and selected function CSVs, saved with transcription provenance in reports/profile_1m_results_20261121/.
getLInv9963.004s dominates the five-stage elapsed sum (93.48%). Masuda setup8.573s, Hutch++223.947s, randomized PCA442.351s. getGx consumes204.75/408.60 sampled inclusive seconds in Hutch++/PCA; nested center_genotype_block179.75/359.55s. Do not sum nested times. Internal getLInv bottleneck remains unknown: inspect diagnostic/reduced/02_getLInv_by_total.csv and _by_self.csv. No new compute needed. Previous pending-profile statements below are historical; Monday PDFs have not yet been regenerated with this evidence.

## Next approved diagnostic: one-million-animal reduced profile

User approved one staged profile of the completed n1m/g10k/m50k reduced method.
New source validation/eddie_profile_1m/; builder
validation/make_eddie_profile_1m_bundle.R; archive
output/06_n1m_g10k_m50k_profile_20261120.tar.gz. **Submitted by Jaime:62584526**,
November20 at15:45:53, latest state **qw** (not yet running). Do not resubmit.
Progress: diagnostic/reduced/progress.log; selected getGx/pedigree inclusive
sampling costs: diagnostic/reduced/component_times.csv after summarization.
No measured large profiling result yet. One job only,
frozen source b792682; archive SHA256
437a36ead64b04fbb560944c4e7571d47b5139e029dfa232147c6d5e83ce490f.
Checks recorded in reports/profile_1m_preparation_20261120/preparation_record.json.
reduced only, original saved population/shared A1 library, identical numerical
settings. Requests h_rss64G/8h with external7h50m diagnostic budget; does not
reuse the old25-minute cap or run full Cholesky. Rprof interval0.05s, durable
stage logs and automatic per-function CSVs. Both library paths included.
No new benchmark repetitions, simulation, package install or source algorithm
changes. Profile times must remain separate from existing five-run medians.
Local n400/g100/m80 passed all stages; synthetic summary and fake-submission
checks passed (no remote scheduler contacted). Actual new bottleneck unknown.

## Meeting preparation: Monday 23 November

User requests a report, understanding and meeting preparation. English pack:
reports/meeting_20261123/START_HERE.html; report.pdf(5pages), slides.pdf(10),
presenter_notes.pdf(3), editable HTML versions, large_results.csv, scalability.svg,
provenance.json. Portable archive reports/meeting_pack_20261123.zip. Builder:
validation/build_monday_meeting.R. PDF page counts and ten-slide overflow checked;
slide7 PDF visually inspected. No new compute jobs or package changes.

User explicitly answered that the evidence exporter has NOT yet run. The pack
labels current paired raw CSVs/accounting as pending and is meeting-ready with
those limitations, not publication-final. START_HERE includes collection steps.
The meeting report covers all three implementations, separate matched studies,
large reduced results, censoring/resource failures, operator correctness versus
PCA approximation, increasing-depth population confounding and next decisions.
Presenter notes include a90-second opening, terminology and likely questions.
Do not claim a single controlled three-method comparison or intrinsic full
Cholesky size limit. Once export arrives, review/update the meeting PDFs; the
raw-comparison renderer alone does not automatically update static meeting PDFs.

## Current deliverable: three-method evidence review (20 November)

User requests original, cached-full and reduced comparison, including where
work failed/stopped and why reduced alone was used at larger sizes. Working
English offline report: reports/three_method_comparison_20261120/comparison.html;
scientific PDF: reduced_scalability.pdf; events.csv records status/time type,
job, cause and source. Rebuild with validation/render_three_method_comparison.R.
Do not present this as one controlled three-method large experiment. Local
OPT001 original/cache and OPT002 cache/reduced are separate paired studies;
historical original has1000markers, current Eddie has50000. Historical score
scaling diagnostics require inspection before raw score-equivalence claims.

Current A1/A2/A3 five-run cached/reduced summary values remain NA until raw
files arrive. Export helper validation/export_three_method_evidence.sh runs
read-only on Eddie and builds evidence_three_methods_20261120.tar.gz from
small CSVs, metadata, logs/profiles and qacct (when retained). No fit.rds or
genotype RDS is included. Transfer/extract into eddie_results/ then rerun the
report; current paired medians load only with all five COMPLETE markers.
Exact qacct final elapsed/cancellation for62295538.1 is still pending, so do
not call its13h48m active snapshot a completed/cancelled final runtime.
No new job submissions or package changes for this reporting task.

## Completed: four reduced-only large scenarios (20 November)

Jaime pasted all four SUMMARY_PASSED markers and final five-run summary CSVs.
Transcribed sorted results: reports/reduced_only_results_20261120/summary.csv;
provenance.json explicitly records that raw fits/logs were not downloaded.
Remote root05_A_reduced_only_20261119, all20 unprofiled runs accepted.
Median PCA seconds for n250k/500k/750k/1m:674.398/1566.971/5388.628/10825.156.
IQR seconds:4.552/61.054/217.158/217.143. Median process RSS MiB:
20124.0546875/22522.828125/20671.1328125/21053.46484375.
All retain18208 dependencies and solve an8208-dimensional auxiliary system.
Preparation medians6.129/6.596/7.716/8.642 seconds; do not attribute remaining
growth to Cholesky without further stage profiling. Pedigree depth increases
with n in this descendant-extension design; cannot claim pure n-only scaling.
Final summary62486354 exit0 reported November20 at12:50:29. No resubmission
or outstanding completion work for this series. Earlier sections are history.

## Approved continuation: reduced-only large scenarios (19 November)

After reviewing the profile, Jaime agreed to continue n250k,500k,750k,1m with
only reduced + cached Cholesky, five NEW unprofiled repetitions each. Preserve
all original/cached-full/reduced completed comparisons and censored full A4
evidence separately. See reports/pedigree_scalability_decision_20261119/README.md.
New source: validation/eddie_reduced/{submit.sh,job.sh,run.R,README.md}; builder
validation/make_eddie_reduced_bundle.R; bundle05_A_reduced_only_20261119.tar.gz.
**Submitted by Jaime November19 at08:59:32–08:59:33; do not resubmit.**

| n | Reduced-only array (tasks1–5) | Summary |
|---:|---|---|
| 250000 | **62486337** | **62486340** |
| 500000 | **62486342** | **62486345** |
| 750000 | **62486347** | **62486350** |
| 1000000 | **62486352** | **62486354** |

Latest pasted qstat:62486337.1 running from08:59:37 on node1i25;
repetitions2–5 queued; all following arrays/summaries dependency-held. No
completed new measurements pasted yet. Old-chain jobs are absent from the
shown listing, and the new submit guard accepted the state. Track this new
series separately from old paired arrays, profiles and RSS recovery.

It reuses the ORIGINAL frozen reduced fit.R
worker, original genotype/pedigree files and A1 library without modification.
Frozen continuation source commit91aa2ad; archive SHA256:
935bc0724d395eeb4aee39411e588782f2ea9e3fe3e3a9d5fa46397c0e1850f8.
Preparation evidence is in reports/reduced_only_preparation_20261119/.
It measures20 new PCAs (not40): four five-task arrays plus four summaries,
tc1 and success-gated, h_rss64G/48h, summaries4G/1h. Fresh results are separate
under new bundle/study/nN_g10000_m50000/; do not mix profiled diagnostic times.

Before submitting, stop ONLY the superseded old recovery chain:62295538,
62295540,62295542,62295544,62295546,62295548,62295549,62295552. User cancellation
has not been confirmed yet. Do not cancel successful A3 job62295534 or erase
files. New submission refuses any queued/running old622955 jobs. Old partial
reduced outputs remain evidence but are not silently counted as new repetitions.
Last qstat from user on November19 showed A4 rep2 r from08:38:28, reps3–5 qw,
later scenarios dependency-held after user removed holds. Diagnosticv2 job62401075
completed: full reached cap in Masuda prep, reduced finished all stages.

Full prep profile: Matrix::Cholesky1359.72 sampled seconds,99.96%; crossprod0.14s.
This confirms the observed preparation bottleneck, not its final completion time.
Reduced diagnostic: getLInv77.263s,prep8.748s,trace249.799s,PCA496.328s. These are
profiled timings only. No C++/new solver/library edits or new marker simulation.

## Latest state: A4 task1 running; tasks2–5 manually held

**18 November:** Jaime applied `qhold 62295538.2-5` and pasted confirmation.
Latest qstat: **62295538.1 remains r** (started November17 at18:52:21);
**62295538.2–5 are hqw due to USER HOLD**. The A4 summary62295540 and subsequent
A5–A7 jobs remain dependency-held. The user hold does not stop task1 and does
not release itself when task1 finishes. **Do not resubmit or release tasks2–5
automatically. Review the first A4 result before deciding how to proceed.**

Last A4 task1 usage: wallclock13:48:05, CPU13:44:25, rss/maxrss18.373G,
vmem/maxvmem18.828G, io5.63883GB; request h_rss64G,h_rt48h,h_vmem64G.
The preceding snapshot was12:57:57 wall/12:54:25 CPU with the same recorded RSS
and I/O. CPU usage increased; this does NOT identify the numerical stage or
establish useful progress. The cholesky folder only had session_info.txt and
rng_before_pca.rds. No finished A4 method, pair or performance figure reported.
The frozen worker records no intermediate stages inside rhpca: getLInv,
Masuda preparation, Hutch++ and randomized PCA are not separable from these
logs. Do not assert that Cholesky or getGx alone has consumed the13+hours.
The task's48h deadline is approximately **19 November18:52 London time**, for
both methods and checks together. No reliable ETA exists.

Recovered A3 task62295534.5 finished November17 at18:51:46 with exit0,
wall44m05s, maxrss20.841G, maxvmem21.606G on node1q05. Earlier qstat explicitly
confirmed h_rss64G in both request and granted_req. That wall time is a paired
task, not one PCA. Preserve A3's four original successful runs and this retry.

## Current issue: RSS-limit recovery, 17 November

**Confirmed:** A2 has CASE_PASSED; A3 repetitions1–4 have COMPLETE; repetition5
was killed. Job62244391.5 accounting: hard_resources h_rt=172800,h_vmem=64G,
failed47 execd enforced h_rss, exit137, wallclock1357.027s, maxrss16.293G,
maxvmem16.889G. No explicit h_rss appeared in the request. This is not evidence
that a correctly requested 64G resident allocation was exhausted.

Recovery guide: [eddie_rss_recovery.md](eddie_rss_recovery.md). Builder:
`validation/make_eddie_recovery_bundle.R`; overlay entry point:
`validation/eddie_recovery/submit.sh`. Bundle:
`output/03_A_recovery_h_rss_20261117.tar.gz`. **Jaime has submitted recovery;
do not send it again.** The pasted preflight accepted A2 reps1–5 and A3 reps1–4,
and planned exactly21 missing pairs. See the latest state above for actual
recovered A3 success and the running A4 task with manually held repetitions.

| n | Retry tasks | Retry job | Summary job | Requested RSS |
|---:|---|---|---|---|
| 100000 | 5 only | **62295534**, task5 | **62295537** | 64G pair /4G summary |
| 250000 | 1–5 | **62295538** | **62295540** | 64G /4G |
| 500000 | 1–5 | **62295542** | **62295544** | 64G /4G |
| 750000 | 1–5 | **62295546** | **62295548** | 64G /4G |
| 1000000 | 1–5 | **62295549** | **62295552** | 64G /4G |

All recovery jobs were submitted in sequence with pair h_rt48h and summary
h_rt1h. These are requested resources; verify h_rss in qstat/qacct rather than
equating the submission table with a measured grant. Recovery job lineage and
preserved-file inventories live in the overlay's record/ directory.
Recovery source commit: **330a6db**; archive SHA-256:
`bd1a6a48a0f40d8a1a0976e483b0732fffecd1047e51fca9f7599cda20ff5046`.
Local recovery-check evidence: `reports/rss_recovery_preparation_20261117/`.

The overlay verifies accepted pairs, keeps their bytes unchanged, archives
incomplete pair folders under its failed/ tree, and calls the ORIGINAL frozen
workers with h_rss=64G. It restores only missing canonical output paths and
records new job IDs. In the reported state this is A3 rep5 and A4–A7 rep1–5;
the script scans actual valid outputs rather than assuming the count. No A2
rerun, new genotypes, package install or source-manifest edits. The original
attempt1 combined summaries must disclose original and recovered job requests.
Local future shell templates are fixed to h_rss; frozen old archives remain
unchanged. Refuse recovery while any original series job is active.

## Submitted series: pedigree expansion A2–A7

Jaime requested the remaining pedigree-size scenarios first. Guide:
[eddie_pedigree_series.md](eddie_pedigree_series.md). Source entry point:
`validation/eddie_pedigree/submit.sh all`. Builder:
`validation/make_eddie_pedigree_bundle.R`. Bundle:
`output/02_A_pedigree_g10k_m50k_20261117.tar.gz`.
Frozen benchmark source commit: **479e26e**. Archive SHA-256:
`d6db9063587baab1a96f986dc50bfac72c0adcaed02243cd2a7b88f5ecccd965`.
Preparation evidence: `reports/pedigree_A_preparation_20261117/` (15 local
small paired tasks / 30 PCAs passed; not large Eddie results).
**Submitted by Jaime on 17 November at 09:08:06–09:08:07. Do not resubmit.**

| Stage | n | Paired array / preparation job | Summary job |
|---|---:|---|---|
| Preparation | all | **62244388** | — |
| A2 | 50000 | **62244389**, tasks1–5 | **62244390** |
| A3 | 100000 | **62244391**, tasks1–5 | **62244392** |
| A4 | 250000 | **62244393**, tasks1–5 | **62244394** |
| A5 | 500000 | **62244395**, tasks1–5 | **62244396** |
| A6 | 750000 | **62244397**, tasks1–5 | **62244398** |
| A7 | 1000000 | **62244399**, tasks1–5 | **62244400** |

Last pasted qstat: all thirteen series jobs **hqw**, waiting on their chain;
A1 job62242996 had tasks2–5 **qw**, and task1 was absent from that snapshot.
Absence of task1 is not itself proof of successful completion. No A2–A7
preparation or measurements have been reported yet. Use qstat/accounting and
COMPLETE/CASE_PASSED markers to establish progress.

The six sizes are 50k, 100k, 250k, 500k, 750k and 1m, always the exact A1
10k-genotyped/50k-marker file. Existing A1 full job **62242996** is not
resubmitted. The new chain waits for its completion and checks all five markers.
One preparation and six arrays plus six summary jobs (13 scheduler jobs) cover
30 paired tasks / 60 PCAs, one paired task at a time. Jobs are logged in the
new root's `submitted_all_attempt1/jobs.tsv`. Each scenario's five-pair summary
must pass before the next scenario can do numerical work.

Folders follow the agreed convention under the new root's study/experiments:
`02_A2_n50k_g10k_m50k_20261117` through `07_A7_n1m_g10k_m50k_20261117`.
Sources are shared in validation/eddie_pedigree; each case keeps its own
pedigree and results. All use the A1 library and genotype file read-only;
neither is copied/reinstalled per case. Do not delete or relocate A1.

The nested pedigree is made by appending non-genotyped descendants in 20k
cohorts, preserving every original parent and genotyped relationship. Depth
increases with n. The reduced dependency closure should stay the A1 closure;
fit checks enforce that. Full H/PCA still includes all n rows. This tests
descendant expansion, not arbitrary population structure or fixed depth.
Do not extrapolate the A1 19.15/15.39 GiB peaks to claim million-animal fit.
64G/48h requests and planning gates are provisional; actual large factor
fill-in and runtime remain unmeasured until execution.

## 1. Active experiment: A1 scalability pilot

| Item | Exact identification |
|---|---|
| Experiment | A1: cached full Cholesky versus reduced + cached Cholesky |
| Input | NEW pedigree: 20,000 animals, 10 generations; 10,000 genotyped animals from the final five generations; 50,000 synthetic markers |
| Parameters | rho=5, q=4, l=20, 50 trace vectors, PCA seed 123, one thread |
| Current stage | Pilot passed; five additional paired repetitions submitted |
| Preparation job | **62219942**; preparation gates passed, as required by the successful pilot |
| Pilot job | **62219943**, array task 1; COMPLETE and summary PASSED reported on November 17 |
| Full five-pair job | **62242996**, submitted November 17 at 08:40:53; latest snapshot tasks2–5 **qw**, task1 absent; concurrency limit one |
| Source guide | [eddie_A1_pilot.md](eddie_A1_pilot.md) |
| Mac transfer archive | `output/eddie_A1_n20k_g10k_m50k_20261116.tar.gz` |
| Archive SHA-256 | `f2d4475548183ec32b3a588450db1474a6011afcd91117d87a40f8174823a420` |
| Eddie root | `~/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116` |

The A1 jobs have already been submitted. **Do not send pilot or full again.** Do not
edit, replace, re-extract over or reorganize the running Eddie bundle. The
source manifest deliberately rejects changed frozen scripts. Documentation
updates in the Mac repository do not change that bundle.

### Read these files, in this order

All paths below are under `validation/eddie_scalability/` in the source tree
and in the frozen Eddie bundle. Multiple files represent different stages,
not multiple competing implementations of PCA.

| File | Role | Invoked by |
|---|---|---|
| `submit.sh` | Main entry point: send preparation/pilot, or five full pairs after review; guard duplicate submissions | User via Bash |
| `prepare_job.sh` | Ask Eddie to run preparation on a compute node | submit.sh via qsub |
| `prepare.R` | Install frozen package sources in this experiment's private library; prepare/save one dataset | prepare_job.sh |
| `simulate.R` | Generate the new pedigree and markers in 500-marker simulation blocks | prepare.R |
| `validate.R` | Small explicit Masuda and H references with 200 animals, not a dense large H | prepare_job.sh |
| `pair_job.sh` | Compute-node wrapper for one paired comparison | submit.sh via qsub |
| `pair.R` | Run the two methods sequentially in separate R processes; measure RSS and check accuracy | pair_job.sh |
| `fit.R` | One PCA for one method; save fit, timing, solver diagnostics and RNG state | pair.R |
| `summarise.R` | Check completeness and create CSV/HTML summaries | User via Rscript after completion |
| `common.R` | Fixed configuration, source/data integrity and shared helpers | R entry points |

`validation/make_eddie_a1_bundle.R` creates the transfer archive on the Mac.
It does not submit work and should not be run to replace a running experiment.
The scientific algorithms remain in the separate package repositories; these
files organize and measure their execution.

### How one execution connects to its evidence

```text
source_versions.txt + source_manifest.csv
                |
submit.sh pilot + submitted_pilot_attempt1/{preparation_job.txt,array_job.txt}
                |
prepare_job.sh -> prepare.R -> simulate.R
                |                 |
                |           study/data/data_g10000.rds
                |           datasets.csv (checksum), config.rds, READY
                |
             validate.R -> study/validation/dense_operator_checks.csv
                |          study/VALIDATED
                |
pair_job.sh -> pair.R
                +-> cholesky/fit.rds, measurement.csv, solver_diagnostics.rds
                +-> reduced/fit.rds, measurement.csv, solver_diagnostics.rds
                +-> measurements.csv, pca_accuracy.csv, operator_accuracy.csv
                +-> COMPLETE (only after required checks pass)
                |
summarise.R pilot -> summary.csv, comparison.html, study/PILOT_READY
```

Per-pilot outputs live under `study/runs/pilot/attempt1/g10000_rep1/`.
Five-pair full outputs, once submitted, live under
`study/runs/full/attempt1/g10000_rep1/` through `g10000_rep5/`.
Study summaries are saved in the enclosing `attempt1/` directory.
Different attempts must have distinct labels; failed logs must be kept.

Useful **read-only** commands on Eddie, from the A1 root:

```bash
qstat -u "$USER"
cat submitted_pilot_attempt1/preparation_job.txt
cat submitted_pilot_attempt1/array_job.txt
tail -n 30 pcaA1_prepare.o62219942
tail -n 30 pcaA1_pilot.o62219943.1
tail -n 30 pcaA1_full.o62242996.1
find study -type f -name COMPLETE
```

### What is and is not yet measured

Local development checks used 200 pedigree animals, 100 genotyped and 80
markers, in separate `smoke/` folders. They verified 12 dense-reference checks,
one pilot pair and five full pairs. The preparation record is
`reports/eddie_A1_preparation_20261116/preparation_record.json`.
Those local results are not A1 performance results. The original preparation
record is preserved as a dated record; it is not overwritten with later remote
status. Actual Eddie pilot results below are from Jaime's pasted output.

| Method | Pilot PCA seconds | Peak RSS MiB | Solver preparation seconds | Retained n | Internal dimension |
|---|---:|---:|---:|---:|---:|
| cholesky | 670.116 | 19606.62 | 7.477 | 20000 | 10000 |
| reduced | 667.405 | 15762.05 | 5.503 | 18208 | 8208 |

Both factors were dCHMsimpl; the pilot summary printed PASSED. One run per
method does not estimate variability (its IQR is zero by construction).
The observed runtime difference is only about 0.4%; do not infer consistent
speedup before the five-run results. No completed full-run results have been
reported yet. When all five full COMPLETE markers exist, use:

```bash
Rscript --vanilla validation/eddie_scalability/summarise.R full
```

The current simulator uses small marker blocks, but the resulting ordinary
R genotype matrix is loaded entirely into RAM. Existing getGx processes that
ordinary matrix in one block. This is not an out-of-core study. Actual A1 peak
memory and timing must come from the completed remote measurements.

## 2. Previous experiments: preserve, do not confuse with A1

| Experiment | Purpose and inputs | Source entry point | Evidence / results |
|---|---|---|---|
| Historical October large benchmark | Original implementation; 1,000 markers; 10k/50k/100k pedigree sizes | validation/run_large_population.py and large_population.R | Eddie benchmarks/output/large_20261029_122040_658611/ and related dated folders; local eddie_results/large_* |
| October follow-ups | Exact small reference and fixed 20k pedigree with 500–4,000 genotyped, 1,000 markers | validation/run_followups.py and followup_worker.R | followup_exact_* and followup_genotyped_* output folders |
| OPT001 | Original versus factorization reuse | validation/run_factorization_comparison.R | reports/optimization/OPT001_target_20261106/comparison.html |
| OPT002 | Cached Cholesky, experimental PCG and reduced Cholesky | validation/compare_masuda_solvers.R | reports/optimization/OPT002/comparison.html |
| Direct operator equivalence | Verify reduced Masuda/H/CHC products | validation/verify_reduced_operators.R | reports/validation/reduced_operators/summary.html |
| November 7 fixed-100k study | Same recovered legacy pedigree; 500–60,000 nested genotyped; 1,000 markers; three repeats | validation/eddie_100k/submit.sh | Eddie eddie_n100k_g60_reuse_20261107/study/runs/full/attempt1/; job **61789650**, all 24 COMPLETE reported Nov 8 |
| November 16 A1 | NEW 20k pedigree; 10k genotyped; 50k markers; five repeats after one pilot | validation/eddie_scalability/submit.sh | Active jobs and paths in section 1 |

The historical 100k/10k-genotyped PCA took **61,238.773 s = 17.01 h**.
The November 7 study's 10k-genotyped three-run medians were reported by Jaime
as approximately 3,660.8 s (cached full) and 2,458.9 s (reduced). This is a
historical comparison with possible node/software differences, not A1.
The nearly 30 h older log sum includes other scenarios and diagnostics.

## 3. Profiling: where to find it

Profiling identifies costs; it is separate from unprofiled benchmark timings.

| Profile | Local Mac HTML |
|---|---|
| Original, 20k pedigree / 4k genotyped | output/profvis_local_20261104/g4000/profile.html |
| Final reduced, 20k pedigree / 4k genotyped | output/profvis_OPT002_final_20261105/reduced_g4000/profile.html |
| Original, 20k / 500 | output/profvis_local_20261104/g500/profile.html |
| Final reduced, 20k / 500 | output/profvis_OPT002_final_20261105/reduced_g500/profile.html |

Current profiler: `validation/profile_profvis.R`; viewer:
`validation/view_profvis.R`; guide: [profiling_profvis.md](profiling_profvis.md).
No 100k Eddie or new A1 profiling results have been reported. Old lineprof
workflows in archive/ are historical, not the current profiler.

## 4. Package code, Git and source freezing

| Repository | Source version frozen in A1 | Important code |
|---|---|---|
| github.com/sakurita17/pedigreeTools | 4820a1eaffb825c7a5b64f42a1adf0c4d9d4aec6 | R/utils.R: prepareMasuda, implicitMasuda; R/masuda-solvers.R: closure, solver, diagnostics; R/genomic.R: getGx/getHx |
| github.com/sakurita17/RandPedGenPCA | a85ab852f67ea2d9f2165a689fc298a4833d958b | package randPedGenPCA/R/utils.R: makeHxOperator; rhpca.R and hutchH.R |
| github.com/sakurita17/randPedGenPCA-benchmarks | Working sources frozen in the archive manifest | validation/eddie_scalability/ and the A1 guide |

A1 was packaged before its new benchmark scripts were committed. Therefore
the benchmark HEAD in source_versions.txt is **18183fb**, while the exact new
files are identified by **source_manifest.csv** and the archive SHA-256 above.
The Git checkpoint for this work can be located with:

```bash
git log -1 --oneline -- validation/eddie_scalability
```

A later Git documentation/checkpoint commit does not retroactively change the
archive or its recorded HEAD. Matching the archived file hashes to tracked
files supplies the link. Do not rebuild an active bundle just to update HEAD.
Local commits are not assumed pushed; check the remote before sharing web links.

## 5. What to keep

- **Code and guides:** keep in Git, including the experiment index and settings.
- **Frozen bundles:** preserve the exact archive, source versions and manifest
  for any run used in results. A local Git commit does not preserve large
  untracked datasets or archive bytes automatically.
- **Scientific evidence:** preserve input data/IDs/checksums, per-method fits,
  timing and RSS, numerical checks, package/session versions, scheduler IDs/logs
  and failures. Reports alone do not reproduce a run.
- **Development trials:** folders named local_check, failed, draft, or smoke are
  development evidence, not additional scientific experiments. Preserve their
  provenance separately; do not copy them to Eddie for the A1 run.

No files have been deleted or moved on Eddie by this documentation update.
Do not remove old data currently referenced by scripts or frozen studies.
