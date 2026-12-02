# Porting decisions

## Agreed scope

- The R package implements the public ecological behaviours of the [pinned Julia release](../../upstream/PROVENANCE.md). This includes its supported combinations of growth, feeding and non-trophic layers. Each full non-trophic layer requires classic feeding and logistic producer growth. [Model guide](../guide/ecological-dynamics-guide.qmd)
- R users will assemble model specifications from component constructors through native `|>` or an overloaded `+`. Equivalent specifications should build the same model. [R API proposal](../design/r-api-proposal.md)
- R solvers drive the simulations. Normal installation, tests and package checks use R. Julia serves as a development reference when producing expected results. [Reference cases](../reference/README.md)

## Reading the porting map

The [initial map](porting-map.tsv) lists observable behaviours for early implementation and review. Julia paths are relative to the submodule root. R paths are relative to the R package root. A `planned` row names a proposed R API, test file and optional fixture. Mark a row `verified` once its R test passes against the cited expectation. A dash in the fixture column means the test can express the expected value directly.

The first target is a two-species web with `grazer` consuming `alga`. Compose it both ways, then check the species order, the direction of the link and the default growth and feeding laws.

## Decisions still open

Some details of the API proposal would change observable results. For example, the simulation proposal uses a threshold crossing to date an extinction, whereas Julia records extinction at an accepted solver step. The proposal also defines species-only diversity measures for a solution containing nutrient states. Resolve these against the upstream tests when their implementation starts. Record the choice, its effect on results and the test covering it here. [Upstream audit](upstream-audit.md) · [Simulation and analysis proposal](../design/simulation-and-analysis.md)
