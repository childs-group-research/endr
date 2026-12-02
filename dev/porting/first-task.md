# First implementation task

**Build and inspect a named two-species food web.** Start with a manual model specification so the first change can establish composition, indexing and graph orientation in isolation. The two tests already contain the acceptance assertions. Remove the unconditional `skip()` in each test when starting the work, then implement the behaviour through the public API.

```r
feeding <- data.frame(consumer = "grazer", resource = "alga")
base <- model_spec() |> species(c("alga", "grazer"))
piped <- base |> food_web(feeding) |> build_model()
added <- build_model(base + food_web(feeding))
as.matrix(piped$trophic$matrix)
```

| Consumer ↓ / resource → | alga | grazer |
|---|---:|---:|
| alga | FALSE | FALSE |
| grazer | TRUE | FALSE |

**What a reviewer should see**

- The original specification still contains just the species declaration. Both builds have the same species order and labelled sparse logical adjacency. Building without an explicit species order visits the consumer first, giving `c("grazer", "alga")` for this edge list.
- A manual web-only model passes structural validation. Checking simulation readiness reports the four missing providers together: producer growth, functional response, metabolism and mortality. The default-model resolver, fluxes, integrations and extinction events have later milestones.
- Run `devtools::test(filter = "food-web|model-spec")` and confirm these two tests execute their assertions. Run `devtools::document()`, `devtools::test()` and `devtools::check()` before marking the `composition` and `food-web` behaviours verified. Document the newly supported input forms. Other component variants in the design remain planned.

**Where to work.** Start in [model-spec.R](../../R/model-spec.R) and [food-web.R](../../R/food-web.R). Read the [composition assertions](../../tests/testthat/test-model-spec.R), [web assertions](../../tests/testthat/test-food-web.R), [construction rules](../design/r-api-proposal.md#objects-and-construction) and [coordinate conventions](../design/component-reference.md#coordinates-and-data-shapes). Add Matrix to the package imports when the sparse adjacency is implemented. The [architecture](../design/implementation-architecture.md#from-components-to-a-numerical-plan) describes how later components fit.

**How to check the reference.** The first two rows of the [porting map](porting-map.tsv) give the Julia source and tests. For local browsing, [populate the pinned submodule](../../upstream/PROVENANCE.md). The source can also be inspected at the pinned commit on GitHub. Ordinary R tests need only R and the package dependencies. [Upstream food-web tests](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/blob/9ee049a60d76cd62b7ebdaca43d29e2979253005/test/user/data_components/foodweb.jl)

The next milestone is filling the default growth and feeding slots for this web. The first numerical milestone is the hand-calculated grazer–alga derivative. Each has its own expected results in the [upstream audit](upstream-audit.md#concrete-checks-for-an-implementation) and [architecture](../design/implementation-architecture.md#a-numerical-check-before-building-the-package-api).
