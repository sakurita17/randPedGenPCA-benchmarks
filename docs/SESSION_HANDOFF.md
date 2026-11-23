# Session handoff: randomized PCA benchmark and Eddie study

Last updated: **23 November 2026, Europe/London**.
This is a recovery document for a future assistant/session. Remote job states
below are the **last outputs pasted by Jaime**, not a live connection to Eddie.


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

## Latest task: approved n1m reduced-only stage profile (20 November)

Jaime said hagamoslo to the proposed one-million-animal profiling diagnostic.
Prepared validation/eddie_profile_1m/{stages.R,summarise.R,job.sh,submit.sh,README.md}
and builder validation/make_eddie_profile_1m_bundle.R, default archive
06_n1m_g10k_m50k_profile_20261120.tar.gz. **User submitted job62584526**, latest
qstat November20 submission15:45:53 stateqw, not started. Do not resubmit.
User specifically asks about getGx: component_times.csv selects its inclusive
sampled cost per stage; it is nested in Hutch++/PCA and must not be added twice.
No new measured bottleneck conclusion yet. One reduced
run only, same saved n1m/g10k/m50k data and frozen A1 library, seed/settings
unchanged. h_rss64G/8h, external28200s(7h50m) budget, Rprof0.05s. Do NOT send
the earlier25-minute two-method diagnostic or new five-run arrays.

Live progress diagnostic/reduced/progress.log; stage elapsed CSV, raw Rprof,
automatic by_total/by_self CSVs and component_times.csv for getGx/pedigree
operators. Parent/child inclusive times overlap and must not be summed.
Startup dependencies include BOTH A1 private and sibling shared R-library.
Small all-stage test and synthetic parsing/submit guards passed. Raw large
profile results unavailable; no claim about the next bottleneck yet. Completed
benchmark medians remain unchanged; profiler output is not another benchmark.

## Latest deliverable: meeting pack for Monday23 November2026

Prepared for user request to understand/report the work and prepare everything
for Monday. Open reports/meeting_20261123/START_HERE.html. Main files report.pdf
(5pages), slides.pdf(10slides), presenter_notes.pdf(3pages), matching HTML with
speaker notes, exact large CSV and SVG chart; zipped reports/meeting_pack_20261123.zip.
Builder validation/build_monday_meeting.R; PDFs rendered with temporary headless
Chrome profiles. Page counts/no-slide-overflow checked; slide7 PDF inspected.
All documents English per user's preference; explain them simply in Spanish.

User answered asynchronously that they have NOT run the Eddie evidence exporter.
Current raw m50000 A1/A2/A3 paired medians/accounting remain unavailable locally.
Meeting report explicitly labels missing evidence, separates original m1000,
two local paired studies and large reduced runs. No new simulations or algorithm
changes. Sources/provenance hashes saved. Starter page has collection commands.
Before publication finish raw export and inspect cancellation accounting. Updating
the separate raw report does not automatically fix meeting PDF pending labels;
review/regenerate meeting contents/PDFs when new evidence arrives. Ready now for
rehearsal:90-second opening, ten slides, notes and likely Gregor questions.

## Current task: integrate all three methods and failure evidence (20 November)

User wants the three-method comparison including where runs failed/stopped.
Prepared reports/three_method_comparison_20261120/comparison.html and scientific
PDF reduced_scalability.pdf, events.csv/provenance.json plus current paired
CSV with NA until source files arrive. Generator:
validation/render_three_method_comparison.R. Includes local matched OPT001
original/cache and separate OPT002 cached/reduced, historical100k/m1000original,
current m50000 paired results marked raw-pending and final large reduced table.
Do NOT infer speedups by pooling different marker counts, versions or studies.

Collector validation/export_three_method_evidence.sh is read-only: run it on
Eddie pca-benchmark parent, producing evidence_three_methods_20261120.tar.gz,
then download/extract under eddie_results/ and rerender report. It gathers CSVs,
metadata, flags, logs, Rprof and qacct for relevant IDs, excluding large input
and fit RDS. No new jobs and no packages/data modifications. Current report
is explicitly working/provisional, not a fully controlled three-method matrix.
Raw A1/A2/A3 cached/reduced medians not local yet. Exact cancelled task1 time
pending accounting:13h48m was an active snapshot, not final runtime. RSS failure,
internal timeout, scheduler timeout, startup error, stopped incomplete and not
run are recorded distinctly. Million-animal reduced completion is confirmed.

## Latest: reduced-only series completed and summaries supplied (20 November)

All four SUMMARY_PASSED paths and four five-run summaries pasted by Jaime.
The20-run reduced-only series is complete; do not restart old held chains.
Transcribed raw summary values are saved sorted in
reports/reduced_only_results_20261120/summary.csv, with provenance.json stating
user-pasted evidence, not downloaded fits/logs. n250k/500k/750k/1m median PCA
seconds674.398/1566.971/5388.628/10825.156, IQR4.552/61.054/217.158/217.143;
median RSS MiB20124.0546875/22522.828125/20671.1328125/21053.46484375;
preparation6.129/6.596/7.716/8.642s. Retained_n18208, internal_dimension8208
at every size. One million retains all million score rows under existing checks.
Final summary62486354 exit0, November20 12:50:29. Evidence below is historical.
No claim of exact million-animal PCA accuracy: checks establish consistency,
prior operator validation and same-seed repeat agreement, not exact eigenvalues.
Time grows strongly despite constant reduced setup. Cannot name the new cost
without stage measurements, and depth grows with n by construction.

## Immediate plan: approved reduced-only continuation (19 November)

Jaime approved preserving completed three-version evidence but continuing large
sizes with reduced only. Prepared validation/eddie_reduced/, builder
validation/make_eddie_reduced_bundle.R, archive05_A_reduced_only_20261119.tar.gz.
**Submitted:** reduced arrays62486337/62486342/62486347/62486352 for
250k/500k/750k/1m, five tasks each; summaries62486340/62486345/62486350/62486354.
November19 08:59:32–33 submission. Latest qstat shows62486337.1 r from08:59:37
on node1i25, remaining reps queued and later stages held. No new results yet.
Old jobs are absent from pasted listing; submission guard accepted no overlap.
Do not resubmit or release obsolete old work. Four sizes250k/500k/750k/1m x5 fresh unprofiled
runs =20 PCAs; original frozen fit.R called with method reduced, same input,
seed/settings/library. Raw/summaries in separate new-root study folders.
No reuse of partial old pairs in the five new repeats; preserve them as evidence.

Latest user qstat November19: released user hold via qrls62295538.2-5; task2
r since08:38:28, tasks3–5 qw, subsequent old jobs dependency-held. To switch,
cancel ONLY obsolete chain62295538/40/42/44/46/48/49/52. Cancellation not yet
confirmed. Do not erase files or cancel successful A3 task62295534. New wrapper
refuses any old622955 queued/running work, preventing accidental overlap.
User was asked asynchronously for latest qstat; no new answer received yet.

Actual diagnosticv2 job62401075 succeeded for reduced, timed out124 for full.
Profile full preparation: Matrix::Cholesky1359.72 sampled seconds99.96%,
crossprod0.14s; do NOT claim those are final full times. Reduced getLInv77.263s,
prep8.748s,trace249.799s,PCA496.328s; profiled timings are not benchmarks.
User explicitly values evidence of the practical boundary; record COMPLETED,
cancelled and diagnostic-censored outcomes without claiming intrinsic maximum n.

## Prepared diagnostic after user questioned continued waiting (18 November)

**Latest:** diagnostic job62400511 ran on node1q06 from20:20:45 but BOTH
methods exited1 before progress.log: requireNamespace failed. V1 omitted the
shared dependency library used by the original wrappers. This is a diagnostic
startup bug, not a numerical A4 result. Corrected v2 explicitly includes the
A1 private library AND sibling pca-benchmark/R-library/4.4, records library
paths, names the failing dependency, and gives scheduler exit1 on unexpected
errors. New archive04_A4_stage_diagnostic_20261118_v2.tar.gz; do not overwrite
v1 logs or rerun its old job.sh. Small n400 test passed all five stages after
the fix; no real v2 Eddie job has been reported yet. Latest pasted qstat has
only diagnostic62400511 r and the original A4 tasks2–5 held; task1 absent.

User reports task62295538.1 still r and asks for action rather than waiting.
Prepared diagnostic source commitf4fc9fd, validation/eddie_diagnostic/, transfer
archive output/04_A4_stage_diagnostic_20261118.tar.gz. It reuses frozen library,
pedigree and M, records START/END and Rprof for loading/getLInv/Masuda setup/
Hutch++/PCA. One job, 64G RSS/1h, fresh processes for both methods, each externally
limited to25min. Profiled times are not benchmark results. Small n400/g100/m80
test completed all five stages. No diagnostic job submitted by assistant.
Recommendation is to cancel ONLY active task1 via qdel62295538 -t1, preserve
its files and retain existing user holds on tasks2–5, then submit diagnostic.
**Cancellation has NOT been confirmed by user. Do not assume task1 stopped.**
No diagnostic stage at n250k is known yet; do not identify a bottleneck from
CPU/RSS alone or modify the shared A1 library. See diagnostic README for commands.

## Immediate state: A4 running, manual hold on repetitions2–5

On November18 Jaime executed **qhold62295538.2-5**; tool output confirmed user
hold. Latest qstat: task62295538.1 r, tasks2–5 hqw; all following summaries and
A5–A7 dependency-held. **Do not release the user hold automatically and do not
resubmit work.** Task1 continues. Holds2–5 persist after task1 completes; review
the first result and decide with Jaime whether to continue or diagnose first.

Task1 n250k/g10k/m50k started November17 18:52:21. Last usage13:48:05 wall,
13:44:25 CPU; rss/maxrss18.373G, io5.63883GB, no new method result files.
cholesky/ only contains session_info.txt and rng_before_pca.rds. CPU increased
about50minutes versus the preceding query while recorded RSS/I/O stayed fixed.
This indicates CPU consumption, NOT proof of useful progress or a known
bottleneck. rhpca includes getLInv, Masuda preparation, Hutch++ and PCA; there
are no intermediate timings. Do not attribute the13+hours solely to Cholesky.
Deadline48h covers both methods/checks, approximately November19 18:52 London.
No reliable completion estimate is possible. No changes to running code made.

Recovered A3 task62295534.5 finished November17 18:51:46 with exit0, wall44:05,
maxrss20.841G/maxvmem21.606G on node1q05. User also confirmed h_rss64G in
request AND grant. This is whole paired-task time, not one method. A4 has
advanced past its predecessor gate; the actual A3 summary text was not pasted.

## Immediate action: recover RSS-killed A3 repetition5 (17 November)

Jaime confirmed A2 CASE_PASSED and A3 COMPLETE for reps1,2,3,4. A3 rep5
job62244391.5 was killed: qacct hard_resources h_rt=172800,h_vmem=64G,
failed47 execd enforced h_rss, exit137, wallclock1357.027, maxrss16.293G,
maxvmem16.889G. Scripts had requested the wrong memory resource for current
Eddie. Do not claim 64G RSS was insufficient, or rerun accepted A2/A3 work.

Prepared `validation/eddie_recovery/{preflight.R,submit.sh}`, builder
`validation/make_eddie_recovery_bundle.R`, guide `docs/eddie_rss_recovery.md`,
default overlay `03_A_recovery_h_rss_20261117.tar.gz`. **Jaime has submitted it;
do not repeat recovery.** Preflight explicitly reused A2 five pairs and A3
four pairs, planning21 retries. New jobs: A3 task5 **62295534** / summary62295537;
A4 array62295538 /summary62295540; A5 array62295542 /summary62295544;
A6 array62295546 /summary62295548; A7 array62295549 /summary62295552.
Pair requests h_rss64G/48h, summaries4G/1h. No post-submission qstat, actual
RSS grant, or recovered result has been pasted yet. Next: qstat -u "$USER" and
qstat -j62295534 to verify declared h_rss, then monitor original-root logs.
Wrapper checks original jobs are no longer active; verifies
frozen sources, input and installed library; accepts only valid COMPLETE pairs;
hashes all accepted files; moves incomplete output directories to recovery's
failed/ tree with hashes; runs original pair_job.sh with explicit h_rss=64G.
Both methods are rerun for any missing pair; partial old-method fits are not
mixed into new pairs. Summaries use original canonical attempt1 paths after
failure archival; new measurement job IDs and record/jobs.tsv retain lineage.
Expected missing pairs are A3 rep5 and A4–A7 reps1–5, but preflight computes
the actual plan. No simulation, installations, scientific source edits, or
changes to the already frozen original archive. Future local templates were
corrected h_vmem->h_rss; old historical descriptions have explicit errata.

If record/ already exists or qsub partly failed, inspect recovery plan/logs;
never erase markers or rerun all blindly. Real Linux RSS allocation still
needs confirmation in qstat/qacct after submission. Source and archival tests
use fake qsub only; no assistant connection or actual remote recovery performed.

## Latest objective: prepare the remaining pedigree scenarios (17 November)

Jaime explicitly requests the rest of Experiment A first. Prepared separate
workflow `validation/eddie_pedigree/`, guide `docs/eddie_pedigree_series.md`,
builder `validation/make_eddie_pedigree_bundle.R`, default bundle
`02_A_pedigree_g10k_m50k_20261117.tar.gz`. Read the guide and the experiment
index before giving commands. **Jaime submitted the new series on 17 November
at09:08:06–09:08:07; do not resubmit.** Preparation62244388; paired arrays for
n50k/100k/250k/500k/750k/1m are62244389/62244391/62244393/62244395/62244397/62244399
(tasks1–5 each); summaries62244390/62244392/62244394/62244396/62244398/62244400.
All new jobs were hqw in the pasted snapshot; A1 job62242996 had tasks2–5 qw,
task1 absent (not proof of success). No new-series measured output yet.

A2–A7: n50k,100k,250k,500k,750k,1m; fixed original A1 g10k/m50k; only cached
full and reduced Cholesky, five repetitions. Reuse A1's exact genotype RDS and
its existing R-library/4.4 read-only, with source and installed-library checksums.
No repeated marker simulation, no new package installs, no original/PCG tests.
Append non-genotyped descendants in 20k cohorts, take nested prefixes, preserve
base parents and Agg. Explicitly describe this descendant-expansion design;
genotyped cohort becomes older and depth grows, not a fixed-ten-generation study.
Reduced closure remains the A1 closure; full H and PCA still span n rows.

`submit.sh all` submits 13 jobs: preparation, then six arrays (five paired tasks
each, tc1), each followed by an independent whole-array summary. Next scenario
requires previous CASE_PASSED. The new preparation waits for existing A1 full
job **62242996** if active, otherwise requires its five COMPLETE markers.
Do not resubmit A1. New jobs are recorded in submitted_all_attempt1/jobs.tsv.
Requests are 64G/48h per pair, 4G/1h per summary; memory gates are planning
heuristics, not proof that million-animal sparse factors fit. Preserve failures.
Local tests use 400/600/1000 pedigree animals, g100/m80, and are not large results.

## Current update: A1 scalability pilot, 16 November

The November 7 study below is historical: on November 8 Jaime reported empty
qstat and all **24 COMPLETE** markers. He then reported the 10,000-genotyped
comparison: historical original 61,238.773 s; cached-full median about 3,660.8 s
(three runs); reduced median about 2,458.9 s (three runs). Corresponding historical
speedups are 16.728 and 24.905. These are user-pasted results, not a new local
reanalysis of downloaded full results. Do not resubmit job 61789650.

Jaime now explicitly wants ONLY cached full `cholesky` and `reduced` + Cholesky
for a new scalability study. Start with A1: **n=20,000, g=10,000, m=50,000**,
rho=5, q=4, l=20, 50 trace vectors, PCA seed 123, one thread and five repeated
paired measurements after reviewing a separate one-pair pilot. No original,
PCG, new Li-based solver or C++ implementation is requested.

New infrastructure: `validation/eddie_scalability/` (common.R, simulate.R,
prepare.R, validate.R, fit.R, pair.R, summarise.R, prepare_job.sh, pair_job.sh,
submit.sh), builder `validation/make_eddie_a1_bundle.R`, guide
`docs/eddie_A1_pilot.md`. Default source archive:
`output/eddie_A1_n20k_g10k_m50k_20261116.tar.gz`.
No new Eddie submission has been made by the assistant. Read the guide before
giving commands. Copy/extract under the archive's own name, never an older bundle.

**Latest user-reported state, 17 November:** preparation **62219942** and pilot
**62219943**, task 1, completed successfully; the pilot COMPLETE and summary
PASSED were pasted. One-run timings: cholesky 670.116 s, 19606.62 MiB RSS,
preparation 7.477 s, retained 20000, internal dimension 10000; reduced 667.405 s,
15762.05 MiB, preparation 5.503 s, retained 18208, internal dimension 8208.
Both factors dCHMsimpl. These are pilot results, not five-run medians.
Jaime then submitted **62242996**, array **1–5**, on **17 November at 08:40:53**.
Last pasted state was **qw** for all tasks. They run at most one paired task
at a time. Do not resubmit pilot or full. Check qstat and full COMPLETE markers;
after all five pass, run summarise.R full. No full measurements pasted yet.
The experiment navigation and full script/job/data map now live in
**docs/EXPERIMENT_INDEX.md**; use it first when the user asks which file is which.

This is a NEW synthetic population, not a recovery of old 1,000-marker data.
Ten generations of 2,000; all 10,000 animals in the last five generations are
genotyped (the last two cannot supply 10,000). Simulation seed100123, deterministic
500-marker blocks, block b seed100123+b. Ordinary integer genotype matrix is
saved once; current getGx processes ordinary matrices as a whole block. Request
64G/48h initially, -tc1, and review measured RSS. Input alone is 1.86GiB integer
or 3.73GiB double, but temporaries and sparse factor fill-in add memory. The
preparation allowance is a heuristic, not proof of fit or queue availability.

Small explicit reference validation uses 200 animals only. Local infrastructure
tests use `PCA_SMOKE_TEST=1`, separate smoke/ folders and 200/100/80 dimensions;
these are not A1 or Eddie results. Scientific sources in the neighboring two
packages are unchanged. Source manifests identify working source even if new
benchmark scripts have not been committed. Do not claim the A1 pilot ran on
Eddie without Jaime's outputs.

The remaining numbered sections preserve the earlier November 7 snapshot.

## 1. Immediate objective and next action

Jaime wants to quantify improvements relative to the historical original PCA
on **100,000 pedigree animals and 10,000 genotyped animals**. That historical
PCA took **61,238.773 seconds = 17.01077 hours**, not 29 hours for PCA alone.
He wants to use that existing historical result; **do not start a new original
implementation study or prepare another three-method/72-PCA experiment** unless
he specifically requests it. The current two-method experiment is already sent.

The active full-study job is **61789650**, array tasks **1–24**, at most two
tasks running simultaneously. Last reported scheduler output on 7 November:
tasks 1 and 2 running at 16:08:11 on node1r15.ecdf.ed.ac.uk; tasks 3–24 queued.
Do not resubmit the full study. First check its current state.

The directly relevant tasks are **5, 13 and 21**: three repetitions with
10,000 genotyped animals (10%). Compare their cached-full and reduced runtimes
against the historical 61,238.773-second reference. One completed repetition
supports a preliminary result; use three-repetition medians for the final table.
The historical comparison must be labelled as such: software versions, nodes
and dates are not a newly controlled original-versus-optimized timing pair.

## 2. User preferences and operating constraints

- Converse in **Spanish**, simply and step by step. Documents, code comments,
  reports and draft replies to Gregor should be in **English**.
- Jaime wants to understand what runs, especially Bash, R, profiling and Masuda.
  Explain the purpose before adding another workflow. Do not overwhelm him with
  unnecessary variants, directories or duplicate experiments.
- He prefers **R**, not Python, for the current study. R does the computation;
  Bash submits scheduler jobs. Python scripts elsewhere are historical tooling.
- Reproducibility matters: fixed seeds, frozen source versions, saved outputs,
  time/memory logs and numerical equivalence checks. Preserve the original data.
- Local `smoke` files are development tests on small inputs, not scientific
  results. Transfer archives were checked to exclude their data and Mac binaries.
- Local file links sometimes fail for him. Supply a concrete `open`/`cat` command
  or absolute path alongside important links when useful.
- No optimization commits were pushed by the assistant. Do not push, merge,
  publish, send Slack messages or email on his behalf without instructions.
  Scheduler notification email was explicitly requested previously.
- Do not delete original inputs or active experiment directories while jobs run.
  The user wants a minimal, useful provenance record, not indiscriminate copies.
- No live SSH session belongs to the assistant. So far, remote checks/actions
  have been run by Jaime with commands supplied in chat. Never imply remote
  outputs were independently observed when they were pasted by him.

## 3. Repositories, GitHub and frozen code

| Repository | Local Git root on Mac | GitHub origin |
|---|---|---|
| Benchmark | `~/Documents/GitHub/randPedGenPCA-benchmarks` | https://github.com/sakurita17/randPedGenPCA-benchmarks |
| pedigreeTools | `~/Documents/GitHub/pedigreeTools` | https://github.com/sakurita17/pedigreeTools |
| RandPedGenPCA | `~/Documents/GitHub/RandPedGenPCA` | https://github.com/sakurita17/RandPedGenPCA |

**RandPedGenPCA is the Git root.** Its R package is the nested folder
`RandPedGenPCA/randPedGenPCA`, not a separate Git repository.

Scientific work is on branch `optimization/opt002-masuda-solvers` in these repos.
Verify status before edits. Current relevant scientific commits:

| Stage | pedigreeTools | RandPedGenPCA |
|---|---|---|
| Frozen pre-cache reference | `3d8914d37fbe56fa82d58fab4dad72fe67799f6e` | `f1b8a45826dd62d209fd3851133b22768ebc0531` |
| OPT-001, cached full factorization | `2977ee94e68004d0b046c7c6a50fdf500dc6deb6` | `b12eb49e5ecab86ebebd2c0c41f9f698415b5c1b` |
| Current production | `4820a1eaffb825c7a5b64f42a1adf0c4d9d4aec6` (0.2.0.9003) | `a85ab852f67ea2d9f2165a689fc298a4833d958b` (0.0.0.9003) |

The initial solver prototype was pedigreeTools `26b260d` and RandPedGenPCA
`a69bf3c`. The production route uses reduction for every size, without a
size-based method selector. Explicit cached-full and PCG options remain for tests.

Important benchmark commits, locally recorded:

| Commit | Meaning |
|---|---|
| `1ba536f` | Initial reproducible benchmark baseline |
| `f26cb23` | Benchmark score-comparison alignment correction |
| `173b9b2` | Migration from lineprof to profvis |
| `4bfb092` | OPT-001 validation/provenance |
| `ae20d24` | OPT-002 solver comparisons |
| `625f194` | Adopt reduced as one production route |
| `ff46084` | Direct reduced/original operator verification |
| `e0b38fd` | Audit actual CHOLMOD factors and add Strandén reference |
| `704e510` | Matched 20,000-animal original versus cached measurements |
| `0cdf44d` | Didactic Masuda code walkthrough |
| `72c3f25` | Initial Eddie 100,000-animal bundle, later superseded |
| `9cb1043` | Reuse saved pedigree and original genotypes via verified replay |

GitHub commit/branch URLs can return 404 if commits are not pushed or the viewer
lacks repository access. Do not interpret that as missing local code. Check
local `git status`, `git log` and remote refs before suggesting publication.
The historical October runtime is not proven to use the exact November frozen
reference commits; its original config has source hashes, not a full frozen
pedigreeTools commit record. Keep those provenance levels distinct.

## 4. What changed mathematically and in code

Let `Li = inverse(L)`, `A = L L'` and `B = inverse(A) = Li' Li`.
With g genotyped and u non-genotyped, Masuda computes:

```text
Y = inverse(A[g,g]) X
  = B[g,g] X - B[g,u] solve(B[u,u], B[u,g] X).
```

The old local `A11` meant a block of **A inverse**, not of A. Documentation
uses AInv11/Ainv11 for that precision block. The actual code spelling is Ainv11.
Do not replace the solve by multiplying with the same block: that is incorrect.

1. **Original:** reconstruct and factor the non-genotyped precision block on
   repeated Masuda calls. The tested Matrix 1.7.1 dsCMatrix/matrix solve dispatch
   requests sparse Cholesky with LU fallback, then solves using that factor.
2. **Cached full (`cholesky`):** construct/factor once and share the cache across
   Hutch++ and PCA. The auxiliary system retains all non-genotyped individuals.
3. **Cached reduced (`reduced`):** retain genotyped individuals and their complete
   nonzero row-dependency closure in Li, construct the smaller factor and cache
   its direct solve. `Li[K,D]=0` must hold for retained K and dropped D.
   With P=Li[K,K], P'P=inverse(A[K,K]); this preserves the genotype covariance
   block. It is not arbitrary subsetting of the original precision matrix.

**Reduction does not reduce the population analysed by PCA.** Full A products
in getHx still use original Li; full H input/output includes every original
pedigree animal. Masuda itself returns genotype-row products, not full-pedigree
scores. The current study requires all 100,000 PCA rows in original ID order.

The direct backend used in audited tests is CHOLMOD `dCHMsimpl`, requested by:

```r
Matrix::Cholesky(Ainv11, perm = TRUE, LDL = TRUE, super = FALSE)
```

This is permuted simplicial LDL-transpose, not necessarily the supernodal
configuration discussed in papers. LU fallback exists; future runs must audit
the actual factor class instead of assuming CHOLMOD. Ainv11 was `dsCMatrix`
in tested cases; do not guarantee its exact class for every conceivable input.

Measured Ainv11 sizes for the n=20,000 test inputs (coefficient object only,
including its metadata; NOT factor size or whole-process peak RSS):

| Genotyped | Auxiliary system | dim(Ainv11) | object.size bytes | MiB |
|---:|---|---|---:|---:|
| 500 | full | 19500 x 19500 | 3434800 | 3.275681 |
| 500 | reduced | 11671 x 11671 | 2051024 | 1.956009 |
| 4000 | full | 16000 x 16000 | 2833704 | 2.702431 |
| 4000 | reduced | 12954 x 12954 | 2300760 | 2.194176 |

All four were dsCMatrix. A 16,000-square dense double matrix needs roughly
1.907 GiB for the numeric entries alone. Sparse storage does not imply cheap
factorization: fill-in and repeated factorization were the relevant concerns.

Scientific source files:

- `pedigreeTools/R/utils.R`: prepareMasuda (~line 166), implicitMasuda (~233).
- `pedigreeTools/R/masuda-solvers.R`: dependency closure (~5), solve_masuda (~80),
  PCG and masudaDiagnostics. Inspect current line numbers if code changes.
- `pedigreeTools/R/genomic.R`: getHx, getGx.
- `RandPedGenPCA/randPedGenPCA/R/utils.R`: makeHxOperator; shared cache.
- `RandPedGenPCA/randPedGenPCA/R/rhpca.R` and `R/hutchH.R`: PCA and trace workflow.

PCA score convention is **X = U diag(d)**. Do not silently change it to sqrt(d).
Historical score diagnostics were inconsistent; inspect historical fits before
comparing raw scores, and document any reconstruction of score conventions.

## 5. Current Eddie population: reuse, not a new independent pedigree

SSH hostname: `eddie.ecdf.ed.ac.uk` (**ecdf**, not ecfg).
User: `s2745345`; notification address: `s2745345@ed.ac.uk`.

Both existing source files were inspected by Jaime on Eddie and reported to
contain identical ped and M (including row/column metadata):

```text
~/HighlanderLab/jortiz/pca-benchmark/benchmarks/output/
  large_20261031_173026_760549/data_100000.rds
  large_20261029_122040_658611/data_100000.rds
```

They contain n=100,000; 10,000 genotyped; 1,000 markers; 10 generations of
10,000; last 2 eligible generations; simulation seed 100123. Default source
for the current study is the **20261031** file.

Only those 10,000 marker rows were saved. To reach 60,000 genotyped animals,
`recover_legacy.R` replays the ORIGINAL simulation RNG sequence, including its
old sampling calls, and additionally stores unretained states for the last six
generations. It introduces no extra random draws before original results are
reproduced. It requires exact saved-pedigree and saved-M/ID identity, retains
the actual original ped object, and checks the source-file checksum unchanged.
This **does repeat simulation computation**; it is not free genotype extension.
The original file is not overwritten. A replay mismatch stops preparation.

The reference cohort is first in a fixed nested permutation:

- 0.5%, 1%, 2%, 4%: subsets of original genotyped animals.
- 10%: exactly the saved original 10,000 genotypes and IDs.
- 20%, 40%, 60%: all original genotyped animals plus recovered animals.

This is NOT uniform sampling across six generations at every fraction. Changing
the genotype percentage changes H; differences between those percentages are
not errors of the randomized approximation. Compare methods on the same input.

Settings: n=100,000; 1,000 independent simulated markers; ten generations;
rho=5, q=4, l=20, 50 trace vectors; uncentered H; genotype centering 0.5;
epsilon=0.01; subset seed=123; PCA seed=123. Full repetitions use the SAME seed
to measure runtime variation, not independent population/PCA replicates.

## 6. Current transfer bundle, paths and scripts

Use **the reuse bundle**, not the earlier fresh-generation bundle:

```text
Mac archive:
/Users/s2745345/Documents/GitHub/randPedGenPCA-benchmarks/output/
  eddie_n100k_g60_reuse_20261107.tar.gz

Archive SHA256:
0a26d6879b759f71082b9cd568c3edcb75cab56c3b78c96bf387dd534ec580f3

Eddie working directory:
~/HighlanderLab/jortiz/pca-benchmark/eddie_n100k_g60_reuse_20261107

Same location resolved on compute nodes:
/exports/cmvm/eddie/eb/groups/HighlanderLab/jortiz/pca-benchmark/
  eddie_n100k_g60_reuse_20261107
```

Do not use `~/Documents/GitHub/...` inside Eddie; that is a Mac path.
The transfer archive excludes compiled Mac libraries, local smoke datasets and
old outputs. The extracted Mac working copy later acquired test data/libraries;
transfer the tar.gz, not that entire working copy. Current calculation uses R
and Bash; no Python runtime is needed. Historical Python orchestration remains
in the repository for provenance, not as a dependency of this study.

| Relative script | Function |
|---|---|
| `validation/eddie_100k/submit.sh` | qsub wrapper; pilot/full selection, duplicate-submission guard, resource/email settings, exports original dataset path |
| `validation/eddie_100k/prepare_job.sh` | SGE preparation job; source /etc/profile, module load R/4.4, run prepare.R |
| `validation/eddie_100k/pair_job.sh` | SGE array task; prepare R environment, pass phase, SGE_TASK_ID and attempt to pair.R |
| `validation/eddie_100k/common.R` | Frozen config, source manifest checks, task mapping and numerical tolerances |
| `validation/eddie_100k/prepare.R` | Install frozen source privately, read original input, recover genotypes, save nested subsets and READY |
| `validation/eddie_100k/recover_legacy.R` | Exact original RNG replay, rejects changed saved pedigree or genotypes |
| `validation/eddie_100k/fit.R` | One timed PCA in a fresh R process; save fit, diagnostics, versions, hostname and job ID |
| `validation/eddie_100k/pair.R` | Run both methods sequentially on the same allocation, measure process RSS, check PCA/operator accuracy, write COMPLETE |
| `validation/eddie_100k/summarise.R` | Require completed valid tasks, export CSV/English HTML; pilot success writes PILOT_READY |
| `validation/make_eddie_100k_bundle.R` | Mac-side source bundler; requires a new name, includes source_versions.txt and source_manifest.csv |
| `RUN_ON_EDDIE.md` | Frozen guide inside transfer bundle; source guide is docs/eddie_100k_60percent.md |

Resource defaults: one slot, h_vmem=32G, h_rt=48:00:00 per task; one computational
thread. No internal timeout, but scheduler memory/time limits remain active.
Pilot concurrency 1; full concurrency 2. Each pair uses fresh processes but the
same node/allocation; methods alternate order by repetition. Different tasks
can run on different nodes; retain hostname/resource evidence.

Relevant `.sh` contents and arguments:

```bash
# Already executed by Jaime; DO NOT repeat for the current attempt:
bash validation/eddie_100k/submit.sh pilot
bash validation/eddie_100k/submit.sh full

# Effective full-array submission, for understanding only:
qsub -terse -w e -l h_vmem=32G,h_rt=48:00:00 \
  -N pca100_full -t 1-24 -tc 2 -m ea -M s2745345@ed.ac.uk \
  validation/eddie_100k/pair_job.sh full attempt1

# pair_job.sh passes its arguments to R:
Rscript --vanilla validation/eddie_100k/pair.R \
  "$phase" "${SGE_TASK_ID:?Submit as an array job}" "$attempt"
```

The actual job files contain `#$ -S /bin/bash`, `-shell yes`, `-cwd`, `-j y`,
the resource requests, `source /etc/profile`, `set -eo pipefail`, `module load
R/4.4`, R_LIBS_USER and single-thread environment variables. R_LIBS_USER is:

```bash
export R_LIBS_USER="$PWD/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
```

The experiment's own library contains its frozen packages. The older shared
user library supplies dependencies; the preparation does not replace it.

## 7. Remote jobs and confirmed results

| Job ID | Meaning | Last confirmed state |
|---|---|---|
| `61787756` | pca100_prepare | READY produced; preparation/replay checks passed |
| `61787757`, tasks 1–2 | pca100_pilot | Both COMPLETE; summarise.R pilot printed PASSED |
| `61789650`, tasks 1–24 | pca100_full | Sent at 16:07:59; tasks 1–2 reported running at 16:08:11; remaining queued |

Confirmed pilot table, copied from Jaime's Eddie output (ONE run per method):

| Genotyped | Method | PCA seconds | Peak RSS MiB | Retained n | Internal dimension | Factor |
|---:|---|---:|---:|---:|---:|---|
| 500 | cholesky | 3851.055 | 6403.184 | 100000 | 99500 | dCHMsimpl |
| 500 | reduced | 493.684 | 1487.320 | 43326 | 42826 | dCHMsimpl |
| 60000 | cholesky | 570.056 | 4085.984 | 100000 | 40000 | dCHMsimpl |
| 60000 | reduced | 454.602 | 3974.859 | 92995 | 32995 | dCHMsimpl |

Reduction speedups in those pilots: 7.800648x (500) and 1.253967x (60,000).
Do not call these the original-versus-optimized speedups; both already cache.
Do not label a one-run pilot as a three-repetition median.

Task mapping for full job 61789650:

| Genotyped | Whole-pedigree percent | Rep 1 task | Rep 2 task | Rep 3 task |
|---:|---:|---:|---:|---:|
| 500 | 0.5 | 1 | 9 | 17 |
| 1000 | 1 | 2 | 10 | 18 |
| 2000 | 2 | 3 | 11 | 19 |
| 4000 | 4 | 4 | 12 | 20 |
| 10000 | 10 | 5 | 13 | 21 |
| 20000 | 20 | 6 | 14 | 22 |
| 40000 | 40 | 7 | 15 | 23 |
| 60000 | 60 | 8 | 16 | 24 |

Each task runs two PCAs: 24 tasks = 48 full-study PCAs, plus four earlier pilot
PCAs. The current experiment DOES include many genotyped animals. The earlier
20,000-animal study's 500/4,000 counts are unrelated to its complete scenario grid.

## 8. Exact commands to inspect/resume safely on Eddie

```bash
ssh s2745345@eddie.ecdf.ed.ac.uk
cd ~/HighlanderLab/jortiz/pca-benchmark/eddie_n100k_g60_reuse_20261107
qstat -u "$USER"

# Count successfully completed full-study tasks; final target is 24:
find study/runs/full/attempt1 -type f -name COMPLETE | wc -l

# Inspect one active/full task (Ctrl+C exits tail, not the job):
tail -n 30 pca100_full.o61789650.5

# First inspect the 10% case; paths appear only as tasks progress:
ls study/runs/full/attempt1/g10000_rep*/COMPLETE
cat study/runs/full/attempt1/g10000_rep*/measurements.csv

# Scheduler accounting if tasks disappear or fail:
qacct -j 61789650
```

`r` means running, `qw` queued, `hqw` held, `Eqw` error. Empty qstat is NOT proof
of success; inspect logs and COMPLETE markers. An unmatched glob may be printed
literally if files are not ready; type `*` without a backslash/whole-path quotes.

After every full-study task has completed:

```bash
module load R/4.4
export R_LIBS_USER="$PWD/R-library/4.4:$HOME/HighlanderLab/jortiz/pca-benchmark/R-library/4.4"
Rscript --vanilla validation/eddie_100k/summarise.R full
```

Reports are:

```text
study/runs/pilot/attempt1/summary.csv
study/runs/pilot/attempt1/comparison.html
study/runs/full/attempt1/summary.csv
study/runs/full/attempt1/measurements.csv
study/runs/full/attempt1/comparison.html
```

Per-task paths: `study/runs/full/attempt1/gCOUNT_repREP/`, containing
measurements.csv, pca_accuracy.csv, protocol.rds, cholesky.log, reduced.log,
and method subfolders with fit.rds, measurement.csv, solver_diagnostics.rds,
session_info.txt. Direct operator probes/checks occur for pilots and rep 1.
Data provenance: study/data/config.rds, datasets.csv, population_reuse.rds,
recovery_checks.csv, nested_permutation.rds, master.rds, data_gCOUNT.rds,
data_gCOUNT_ids.csv, READY. Pilot validation creates study/PILOT_READY.

If a task fails, preserve logs/outputs, inspect qacct, then choose a clearly
labelled new attempt if required. Do not delete submission markers or overwrite
frozen scripts to bypass protections. Resource requests can be changed through
PCA_JOB_MEMORY/PCA_JOB_TIME; numerical changes require a new frozen bundle.

## 9. Historical baseline and how to calculate the improvement

Local downloaded historical files:

```text
eddie_results/large_20261029_122040_658611/
  n100000_cFALSE_q4_l20_rep1.csv
  n100000_cFALSE_q4_l20_rep1_diagnostics.csv
  results.csv
  config.json
```

The same run directory is under benchmarks/output on Eddie; original data and
fit RDS may remain there. Config: n=100,000, g=10,000, markers=1,000, rho=5,
q=4, l=20, uncentered H, seed=123, trace vectors=50. PCA elapsed=61,238.773 s;
whole PCA process wall=61,242.360 s. Separate diagnostic elapsed=7,471.473 s;
its process wall=7,476.587 s. Simulation elapsed in the PCA CSV=17.352 s.

The sum of completed recorded stages in that job is **29.918609 hours**, also
including the four 50,000-animal cases and diagnostics. It is not PCA time for
100,000 animals and not necessarily the job's total lifetime. Historical job
61345890 was eventually killed at its 48-hour scheduler limit (failed 44,
exit 137); unfinished work is not included in that completed-stage sum.

A separate q=6,l=40 historical PCA took 79,548.521 s = 22.0968 hours. Its files
are in large_20261031_173026_760549. **Do not use that time as the q=4,l=20 base.**

Once the three current 10%-case results are available, report:

```text
Historical original: 61238.773 seconds (one historical run)
Cached full: median of current three n=100000,g=10000 runs
Cached reduced: median of current three n=100000,g=10000 runs

historical speedup = 61238.773 / new_median_seconds
time reduction (%) = 100 * (1 - new_median_seconds / 61238.773)
additional reduction speedup = cached_full_median / reduced_median
```

Preserved 10% input equality is valuable, but does not make dates, hardware or
unrecorded historical code identical. Do not compare 10,000-original timing to
60,000-optimized timing as a controlled speedup. Do not mix Mac and Eddie.
For historical output accuracy, locate raw old fit RDS and inspect eigenvalue,
subspace and score conventions; elapsed-time similarity is not correctness.

## 10. Earlier verified results and reports (Mac)

These are separate experiments, not current 100,000-animal results:

| n=20,000; three repetitions | g=500 | g=4,000 |
|---|---:|---:|
| Frozen original median PCA | 113.420 s | 60.251 s |
| Frozen OPT-001 cached full | 7.827 s | 6.488 s |
| Speedup from reuse | 14.49x | 9.29x |

All 30 paired output-field checks had zero maximum absolute difference at the
declared all.equal tolerance 1e-8. Files:
`reports/optimization/OPT001_target_20261106/{comparison.html,summary.csv,results.md,reply_to_gregor.md,change_record.json}`.

Separate OPT-002 n=20,000 medians (three runs per strategy/case):

| Strategy | g=500 seconds / RSS MiB | g=4,000 seconds / RSS MiB |
|---|---|---|
| cached full | 7.752 / 783.3 | 6.221 / 1038.2 |
| matrix-free PCG | 17.606 / 715.1 | 14.616 / 1080.5 |
| cached reduced | 2.982 / 616.4 | 5.343 / 873.5 |

All 18 passed PCA accuracy/convergence checks; PCG was slower here. Its inner
Jacobi-PCG tolerance=1e-10, maxiter=1000, no silent fallback. Do not present it
as an exact direct solver. Reports: `reports/optimization/OPT002/`; HTML is
comparison.html; saved factor audit is backend_audit.csv.

Direct operator verification: **1,146 checks passed**, relative Frobenius
tolerance 1e-10, absolute 1e-12 only for an exactly zero reference norm.
Maximum reduced/full errors for n=20,000:

| g | inverse(Agg)X | HX | CHCX |
|---:|---:|---:|---:|
| 500 | 1.719384e-14 | 2.488102e-14 | 2.727766e-14 |
| 4000 | 2.579321e-14 | 6.899392e-15 | 1.678263e-14 |

Independent dense references were used only on small 80-animal fixtures.
Proof and conditions are in docs/reduction_equivalence.md; artifacts in
reports/validation/reduced_operators/. Finite tests support implementation
correctness; algebraic equivalence relies on the stated closure/nonsingularity.

Other helpful guides:

- docs/masuda_code_walkthrough.md — didactic code comparison including Masuda.
- docs/production_solver.md — one production route, full PCA rows.
- docs/reduced_cholmod.md — factor audit and Strandén correspondence.
- docs/factorization_target_comparison.md — original versus cache protocol.
- docs/profiling_profvis.md and validation/profile_profvis.R — native profvis.
- reports/optimization/change_log.csv — measurement history.
- reports/optimization/baseline_versions.json — source/protocol history.
- reports/eddie_100k_reuse_preparation_20261107/ — reuse bundle checksum/tests.

Earlier build records correctly say actual Eddie verification was pending at
build time. Later user-reported READY/COMPLETE/PASSED outputs above confirm it
subsequently passed. Preserve historical records rather than silently rewriting
their original timestamps/status context.

## 11. Literature and conclusions to preserve

- Masuda et al. (2017), https://doi.org/10.2527/jas.2016.0699 — indirect
  genotyped inverse products, ancestral restriction and factor reuse.
- Strandén et al. (2017), https://doi.org/10.1111/jbg.12257 — IOP, IM and CM;
  CM uses CHOLMOD factorization followed by repeated direct solves. Our route
  follows these principles, not a complete reproduction of their ssGBLUP/APY
  software, supernodal configuration or application.
- Colleau et al. (2017), https://doi.org/10.1186/s12711-017-0363-9 — indirect
  genomic/hybrid relationship products.
- Pocrnic et al. (2022), https://doi.org/10.1186/s12711-022-00767-x — APY core
  selection. APY approximates G inverse; our H operator uses implicit G products
  and does not invert G. APY is not currently implemented or proven to improve
  this PCA. It would be a separate approximation changing the operator.

Do not claim ancestor restriction/factor reuse as novel mathematical inventions.
The project evaluates an implementation integrated with randomized PCA/Hutch++,
verified products and measured time/memory. General scaling/paper novelty needs
further evidence. Gregor accepted the explanation that reduction is auxiliary,
not a smaller population analysed. He requested separation of reuse and
reduction gains and consistent matrix names.

## 12. Old files, cleanup status and archived workflows

Jaime listed old files in Eddie's benchmarks directory: large_continue_job.sh,
large_job.sh, large_job.sh.save, large_job.sh.save.1, pending_100k_job.sh,
smoke_job.sh and pca*.oJOB logs, alongside output/ and validation/.
He asked to retain only what supports traceability. Suggested archiving old
scripts/logs into archive/legacy_jobs_20261107 and deleting .save backups only
when cmp proves identical to the retained script. **He did not confirm those
cleanup commands were executed.** Do not assume the files moved or were deleted.

Keep output/ because it contains the original population actively reused by
the current study. Do not delete current study/data/, fits or logs before
collecting and validating results. Old logs can explain failed runs and remain
useful provenance. Do not delete arbitrary untracked Mac folders: archive/,
eddie_results/, output/, reports/eddie_comparison/ contain user history.

Relevant older jobs: 61337515 (initial smoke failed: module not found),
61339247 (successful smoke), 61340204 (large run stopped at internal timeout),
61345890 (continue job, eventually 48-hour kill), 61418222 (later 100k H6),
61419665 (small exact validation), 61419669 (fixed 20k genotyping study).
Confirmed older scripts include smoke_job.sh, large_job.sh,
large_continue_job.sh and validation/followup_job.sh. Other mappings should be
checked in qacct/logs rather than guessed.

lineprof was replaced by profvis. Historical lineprof workflows remain archived
under archive/profiling_lineprof_20261104; do not restore them as the main profiler.
Actual old/native outputs remain in output/. Current files use profile_profvis.R
and view_profvis.R; inclusive profiling times overlap and cannot be summed.

## 13. Copyable restart prompt

```text
Read docs/SESSION_HANDOFF.md in
/Users/s2745345/Documents/GitHub/randPedGenPCA-benchmarks before acting.
Continue in Spanish; keep code documentation and reports in English.

We already submitted Eddie full-study array 61789650 (24 tasks, two concurrent).
Do not resubmit it or launch a fresh original implementation experiment.
Use the existing 100000-animal pedigree and recovered nested genotype subsets.
The immediate comparison is the historical original PCA with 10000 genotyped
animals (61238.773 seconds, 17.01 hours) versus current cached-full and reduced
results for the SAME 10% cohort, tasks 5/13/21. The remembered ~29.92 hours
includes other completed stages and is not the PCA-only reference.

First determine the current job state and which tasks have COMPLETE markers,
using read-only checks or commands for Jaime to run on Eddie. Collect the
10% measurements and accuracy evidence, use three-repetition medians when
available, retain version/node limitations, and prepare an English table and
reply to Gregor. Do not invent live remote state, mix different genotype counts,
overwrite original data, or assume optimization commits are already on GitHub.
All repository paths, commits, .sh filenames, job IDs, settings and confirmed
results are in the handoff document.
```
