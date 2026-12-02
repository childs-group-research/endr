# Generating Julia reference cases

Use this directory for scripts that reproduce the expected values used in R tests. The first planned numerical case is the grazer–alga example in the [model guide](../guide/ecological-dynamics-guide.qmd). The package skeleton does not yet contain a generator or generated test data.

1. Populate the [pinned upstream checkout](../../upstream/PROVENANCE.md). When adding the first generator, record the Julia environment here and load the package from that checkout. Check its loaded source path and record the upstream commit and Julia version.
2. Give the case a name. Save the ordered species and nutrient labels, realised adjacency matrix, parameter values, initial state and units. For a random web, retain the realised matrix so every R solver receives the same inputs.
3. For a numerical case, record the derivative at the initial state and the trajectory at specified times. Record the solver, tolerances and event settings used in Julia. State the absolute and relative comparison tolerances for the R test. Integer indices, labels and graph structure can be compared exactly.
4. Commit the generator here and its human-readable output under [test fixtures](../../tests/testthat/fixtures/README.md). Link both to the behaviour in the [porting map](../porting/porting-map.tsv). Include the command for reproducing the case so a reviewer can regenerate the expected values independently.
