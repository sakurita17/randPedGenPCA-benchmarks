# Experiment B first-stage preparation

Local workflow tests only; no remote B job has been submitted by this preparation.
The production design fixes n1m/m50k and initially uses existing nested genotype
subsets B1(g500),B2(g2000),B3(g5000),B4(g10000). Pilot B4 compares reference versus
prepared genomic products with the reduced solver. Full phase requires pilot
success and runs five prepared reduced repetitions per case,20 sequential workers.
Higher-genotyping B5-B8 require additional genotype preparation and resource pilots.

Test fixtures scale to n1000/m80 and g5/20/50/100. The existing nested-pedigree fixture
and OPT003 packages are reused, not resimulated. Full Li creation/persistence and
subsequent hash-verified reuse both passed. Genotyped ID sets are nested and all
stored genotype values equal the matching original rows exactly. Initial pilot2
workers and full20workers passed numerical and same-scenario reproducibility gates.
Four fake-scheduler tests cover phase gating,duplicate submission,checksum tamper
and rejected submission preservation. The final frozen archive is tested separately.
These tiny timings are not performance forecasts for a million animals.
