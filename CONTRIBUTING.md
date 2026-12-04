# Contributing to endr

Open an R console at the repository root, alongside `DESCRIPTION`. The package targets R 4.1 or later. Install the development tools once, then install the dependencies declared by the package.

```r
install.packages("devtools")
devtools::install_dev_deps(upgrade = "never")
```

## Choosing and handing off work

From the repository root, **`Rscript dev/porting/next-task.R`** prints the next assignment. It uses base R and also works before installing the package or fetching Julia. The [porting map](dev/porting/porting-map.tsv) doubles as the work queue. Each row gives an observable behaviour, its design, the relevant Julia source and test, and the R test to write or extend. Some test paths name planned files. Julia paths start at the submodule root. Design, fixture and R test paths start at the R repository root.

The [public API audit](dev/porting/public-api-coverage.md) maps Julia names, qualified variants and supported model combinations to these rows. Read the inventory records listing your behaviour ID and check every case assigned to it. The [combination fixtures](tests/testthat/fixtures/model-combinations/README.md) give labelled numerical targets and construction errors. When updating coverage run `Rscript dev/porting/check-coverage.R` from the root.

1. **Pick the work.** For a general request to continue, take the first unfinished task in file order whose `depends_on` tasks are fully verified and whose rows have no outstanding decision. Rows sharing a `task` form one assignment. If it is partly complete, work on its outstanding rows. For a named feature, use its row and prerequisites; if the requested change needs a policy choice, explain the choice to the maintainer.
2. **Make progress inspectable.** Work from the row's acceptance criterion and design. Add assertions and run the checks below. Update each demonstrated row from `planned` to `verified` in the same change as its passing tests. A skipped test or a standalone solver probe leaves a row planned. If a task needs two separately reviewable changes, split it into ordered criteria and keep the unfinished part visible.
3. **Handle a decision.** A `needs-decision` row names the question. A general continuation can proceed with the next independent task. When the maintainer decides, record the answer in [decisions.md](dev/porting/decisions.md), update that row's criterion to match, set its status to `planned`, and clear its `decision` field to `-`. Use the same process if implementation uncovers another difference from the pinned Julia behaviour.
4. **Hand off.** Rerun the selector. For a one-task request, report the completed behaviour, check results and next assignment. For a request covering multiple tasks, repeat up to the requested stopping point. If only decisions remain, report the actual questions. Once every mapped behaviour is verified, compare the public constructors, variants, queries and examples against the design references and pinned tests. Add rows for any uncovered contract before claiming the port is complete.

The map's row order breaks ties between independent tasks. `depends_on` contains comma-separated earlier **task** names, or `-`. Contributors can revise the order and split or add rows as they learn from the implementation. Keep progress in this file so a new session sees the same next assignment.

## Developing and checking a change

1. Open the selected task's design and inspect its Julia implementation and tests. The first two assignments have worked briefs for the [named food web](dev/porting/first-task.md) and the [default growth and feeding laws](dev/porting/default-laws.md).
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

From a terminal at the repository root, run the first task's tests with `Rscript --vanilla -e 'devtools::test(filter = "food-web|model-spec", stop_on_failure = TRUE)'`. On GitHub, the [R CMD check workflow](.github/workflows/R-CMD-check.yaml) runs on pull requests and pushes to the main branch.

## Working with the Julia reference

For source inspection, run the following command from the repository root. Run it again after pulling a change to the upstream pin.

```sh
git submodule update --init upstream/EcologicalNetworksDynamics.jl
```

The [provenance record](upstream/PROVENANCE.md) identifies the release and exact commit. Ordinary R tests read committed fixtures and work from a plain clone. When updating upstream, review the commit range, update the provenance and porting map, and regenerate affected fixture data with the procedure under [dev/reference](dev/reference/README.md).

## Editing documentation

The [design documents](dev/design/r-api-proposal.md) describe the proposed R interface. The [model guide source](dev/guide/ecological-dynamics-guide.qmd) explains the Julia equations and names the parameters. From the repository root, change into the guide directory before rendering so Quarto links the HTML to the adjacent PDF.

```sh
cd dev/guide
quarto render ecological-dynamics-guide.qmd --to html
quarto render ecological-dynamics-guide.qmd --to typst
```

The installed field guide lives under `vignettes/`. Its numbered titles set the reading order in R. When adding or moving a chapter, update its neighbours' navigation, the ordered lists in the README, package help and [installed HTML index](vignettes/index.html), and the function index in the final article. Use `devtools::install(build_vignettes = TRUE)` to read a local build and `devtools::check(vignettes = TRUE)` to check it. The maintainer contact and distribution licence in the scaffold are provisional and should be confirmed before release.
