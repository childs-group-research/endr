# endr

`endr` is a standalone R port of EcologicalNetworksDynamics.jl v0.3.2 in development. You can build a named food web from a matrix, a list of resources per consumer, or a table of feeding links, combine components with `+` or the native R pipe `|>`, and inspect the resulting sparse matrix. Wrap a web in `default_model()` to supply logistic producer growth, bioenergetic feeding and their parameters.

```r
library(endr)
feeding <- data.frame(consumer = "grazer", resource = "alga")
web <- model_spec() |> species(c("alga", "grazer")) |> food_web(feeding) |> build_model()
web$trophic$matrix["grazer", "alga"]  # TRUE: the grazer consumes the alga
```

## Where to start

- **To start or resume development**, say **“Continue with the next implementation task.”** The agent reads the [ordered porting map](dev/porting/porting-map.tsv). You can see the same assignment with `Rscript dev/porting/next-task.R`. The [first food-web task](dev/porting/first-task.md) leads into [default model construction](dev/porting/default-laws.md), the grazer–alga derivatives, and then a full solver run.
- To understand the models, open the [illustrated model guide (PDF)](dev/guide/ecological-dynamics-guide.pdf). The [standalone HTML](dev/guide/ecological-dynamics-guide.html) can also be downloaded and opened locally.
- To see the proposed R syntax, read the [API proposal](dev/design/r-api-proposal.md). Its examples describe the intended interface.
- For object ownership, equation evaluation and numerical solving, read the [implementation architecture](dev/design/implementation-architecture.md).
- The [development workflow](CONTRIBUTING.md) covers setup and checks. The [porting map](dev/porting/porting-map.tsv) tracks implementation, and the [decision record](dev/porting/decisions.md) records accepted choices and open questions.
- The [public API audit](dev/porting/public-api-coverage.md) indexes the v0.3.2 interface and shows which growth, feeding, temperature and layer combinations run.
- To inspect how Julia implements a behaviour, follow the [upstream checkout instructions](upstream/PROVENANCE.md).

From an R console at the repository root, run `devtools::load_all()`. To install the local package, run `devtools::install()` and open `help("endr-package", package = "endr")`.
