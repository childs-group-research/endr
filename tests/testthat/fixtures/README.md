# Reference fixtures

The [grazer–alga fixture](alga-grazer/README.md) contains labelled inputs, initial derivatives, and a 321-observation trajectory from Julia v0.3.2. Its notes give units, solver settings and comparison tolerances. R tests can use `testthat::test_path("fixtures", "alga-grazer", "trajectory.csv")` and `utils::read.csv()` from a plain checkout.

The [model-combination fixture](model-combinations/README.md) gives the construction result for 704 contexts, with an initial derivative and one trajectory endpoint for each of the 186 successful runs.

The optional [Julia generator and regeneration procedure](../../../dev/reference/README.md) live with the developer tools. The [porting map](../../../dev/porting/porting-map.tsv) tracks which behaviours have passing R tests.
