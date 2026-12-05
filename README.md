# endr

`endr` simulates how species biomasses change as producers grow and consumers feed. Build a community from observed feeding links or a generated network, choose its growth and feeding laws, and follow species and nutrients through time. You can also investigate warming, non-trophic interactions, and disturbances. The package uses R solvers and implements the ecological models of EcologicalNetworksDynamics.jl v0.3.2.

```r
library(endr)
web <- food_web(list(grazer = "alga"))
model <- build_model(default_model(web))
run <- simulate_model(model, initial = c(alga = 0.5, grazer = 0.1), times = 0:10)
plot(run)
```

## A field guide to ecological network dynamics

Start with the alga and its grazer. Each subsequent article introduces one ecological or modelling question and includes everything needed to run its examples. The last article is a lookup guide to model combinations, parameter units, defaults, and functions.

1. [A producer and its grazer](vignettes/alga-grazer.Rmd)
2. [Building a food web from ecological data](vignettes/food-web-data.Rmd)
3. [How consumers feed](vignettes/consumer-feeding.Rmd)
4. [What limits producer growth?](vignettes/producer-growth.Rmd)
5. [Body size, metabolism, and temperature](vignettes/traits-temperature.Rmd)
6. [Interactions beyond feeding](vignettes/interaction-layers.Rmd)
7. [Disturbance, extinction, and recovery](vignettes/disturbance-extinction.Rmd)
8. [Reading community change](vignettes/community-change.Rmd)
9. [When the food web is uncertain](vignettes/uncertain-webs.Rmd)
10. [A 50-species niche food web](vignettes/large-food-web.Rmd)
11. [Building and revising model recipes](vignettes/model-recipes.Rmd)
12. [Model and function reference](vignettes/model-reference.Rmd)

To read the rendered articles, install from a local checkout with `devtools::install(build_vignettes = TRUE)` and open `vignette("alga-grazer", package = "endr")`. Use `vignette(package = "endr")` for the complete installed collection.

## Developing the package

The [contributor guide](CONTRIBUTING.md) covers setup, documentation, and checks. The [porting map](dev/porting/porting-map.tsv) tracks verified behaviours and the [decision record](dev/porting/decisions.md) documents deliberate R choices. To select an implementation task, run `Rscript dev/porting/next-task.R`.

For the original technical analysis, see the [illustrated model guide](dev/guide/ecological-dynamics-guide.pdf), its [HTML edition](dev/guide/ecological-dynamics-guide.html), the [API proposal](dev/design/r-api-proposal.md), and the [implementation architecture](dev/design/implementation-architecture.md). The [public API audit](dev/porting/public-api-coverage.md) and [upstream checkout instructions](upstream/PROVENANCE.md) describe the Julia reference. To work on the R source interactively, run `devtools::load_all()` from the package root.
