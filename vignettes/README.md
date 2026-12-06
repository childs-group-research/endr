# The endr field guide

The [ordered reading list](../README.md#a-field-guide-to-ecological-network-dynamics) links the eleven walkthroughs and model reference. From the package root, run `devtools::install(build_vignettes = TRUE)`, then `vignette(package = "endr")` to view the rendered guide.

Each article runs independently against the installed package. Chapter 01 reads the [installed alga–grazer example](../inst/examples/alga-grazer.R), which is also checked against the [reference trajectory](../tests/testthat/fixtures/alga-grazer/README.md). Chapter 04 runs the [installed clover and ryegrass example](../inst/examples/mycorrhizal-community.R) using both community specification formats. Use `devtools::check(vignettes = TRUE)` to build and check the collection.
