# Contributing to endport

Open an R console at the repository root, alongside `DESCRIPTION`. The package targets R 4.1 or later. Install the development tools once, then install the dependencies declared by the package.

```r
install.packages("devtools")
devtools::install_dev_deps(upgrade = "never")
```

## Developing and checking a change

1. Choose a behaviour in the [porting map](dev/porting/porting-map.tsv). Read the linked Julia implementation and tests, the relevant [API specification](dev/design/r-api-proposal.md), and any [open decisions](dev/porting/decisions.md). The map gives paths relative to each repository.
2. Edit the R source under `R/` and its test under `tests/testthat/`. For a new component, `usethis::use_r("component-name")` and `usethis::use_test("component-name")` create the paired files. Write public help in roxygen2 comments next to the function.
3. Run the commands below. A reviewer can use the filter for the behaviour under review. Commit generated `man/` and `NAMESPACE` changes with the source that produced them.
4. For a completed behaviour, update its map row and record any decision that affects observable results. Include the test and, where applicable, the [reference case](dev/reference/README.md). Add a `NEWS.md` entry for a user-visible change.

```r
devtools::load_all()
devtools::test(filter = "food-web")
devtools::document()
devtools::test()
devtools::check()
```

The initial model-specification and food-web tests are explicit placeholders. Their skip messages describe what implementation should enable. Replace each skip with assertions when implementing that behaviour. GitHub Actions runs [R CMD check](.github/workflows/R-CMD-check.yaml) on pull requests and pushes to the main branch.

## Working with the Julia reference

For source inspection, run the following command from the repository root. Run it again after pulling a change to the upstream pin.

```sh
git submodule update --init upstream/EcologicalNetworksDynamics.jl
```

The [provenance record](upstream/PROVENANCE.md) identifies the release and exact commit. Ordinary R tests read committed fixtures and work from a plain clone. When updating upstream, review the commit range, update the provenance and porting map, and regenerate affected fixture data with the procedure under [dev/reference](dev/reference/README.md).

## Editing documentation

The [design documents](dev/design/r-api-proposal.md) describe the proposed R interface. The [model guide source](dev/guide/ecological-dynamics-guide.qmd) explains the Julia equations and names the parameters. Keep the figure paths relative to the guide. After editing it, render from the repository root and review both outputs.

```sh
quarto render dev/guide/ecological-dynamics-guide.qmd --to html
quarto render dev/guide/ecological-dynamics-guide.qmd --to pdf
```

Add runnable user examples under `vignettes/` as the R implementation becomes available. The package name, maintainer contact, and distribution licence in the scaffold are provisional and should be confirmed before release.
