# RSS recovery preparation checks

Prepared 17 November 2026 after the user reported qacct failure47 (enforced
h_rss), exit137, for job62244391.5. No remote recovery has been submitted by
the assistant. The overlay uses original frozen workers with explicit RSS
requests and adds no new simulation or numerical backend.

`python3 tests/check_eddie_rss_recovery.py` used a COPY of the completed small
pedigree-series fixture (n400/600/1000, g100/m80). It removed success markers
only in its temporary copy to emulate the failure. Nine passed pairs were
accepted, six incomplete pairs scheduled, bytes of incomplete output archived
unchanged, and accepted files remained unchanged. Fake qsub/qstat verified
selective task5 recovery, a subsequent1-5 array, whole-array dependencies,
explicit h_rss64G/4G, an active-original-job guard, invalid request rejection
and duplicate protection. No scheduler was contacted and no PCAs were rerun.

The corrected FUTURE A1/pedigree shell templates also passed their existing
mock submission tests with h_rss assertions. Existing frozen archives and
scientific source were not edited. The final recovery archive's source hashes
were verified and it includes no large data or installed library.

Real granted RSS limits and execution behavior remain to be verified on Eddie
after submission. The script's resource request correction does not guarantee
that million-animal factors fit in64G. The record contains the archive checksum.
