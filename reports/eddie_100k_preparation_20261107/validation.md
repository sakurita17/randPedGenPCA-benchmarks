# Eddie study preparation validation

No remote jobs were submitted and no 100,000-animal data were generated on the Mac.

A 400-animal, 40-marker integration dataset exercised all eight genotype fractions,
two direct methods and three repeats: 24 matched-pair tasks, 48 successful PCAs.
All PCA accuracy comparisons passed. Pilot checks validated direct Masuda and H
products, CHOLMOD factor reuse, nested genotype data and all original PCA rows.
The final bundle additionally installed both frozen source packages in its own
isolated Mac library and passed both small extreme-genotyping pilots (four PCAs).
Namespace loading is outside the final timed PCA call. The source installation
on Eddie/Linux will happen in the preparation job; it has not been executed here.

The first development smoke run exposed S4 product handling in the validation
helper; it was corrected by converting only the small-width product blocks to
ordinary matrices, not pedigree coefficient matrices. The final pilot checks pass.
Earlier failed development logs remain in output/ and are not shipped.

Negative checks confirm that missing pilot approval and changed frozen sources
are rejected. Mocked qsub tests verify preparation dependencies, pilot/full array
sizes, duplicate submission protection and resource overrides. No real scheduler
was contacted during these submission tests.

The actual tar archive was checked against its source manifest. It contains no
compiled Mac libraries, test datasets or production results. Its SHA256, scientific
source versions and planned configuration are in build_record.json. Successful
small integration tests establish workflow behavior, not performance or memory
requirements of the 100,000-animal study. The requested 32G/48-hour limits need
confirmation from the real Eddie pilots before the complete experiment.
