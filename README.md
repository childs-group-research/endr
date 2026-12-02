# endport

`endport` is the working name for a standalone R port of EcologicalNetworksDynamics.jl v0.3.2. The planned API builds ecological models from components using `+` or the native R pipe `|>`, then simulates them with an R solver. The current package installs and provides package help. Model construction and simulation are planned.

## Where to start

- **To start or resume development**, say **“Continue with the next implementation task.”** The agent reads the [ordered porting map](dev/porting/porting-map.tsv). You can see the same assignment with `Rscript dev/porting/next-task.R`. The [first food-web task](dev/porting/first-task.md) leads into [default model construction](dev/porting/default-laws.md), the grazer–alga derivatives, and then a full solver run.
- To understand the models, open the [illustrated model guide (PDF)](dev/guide/ecological-dynamics-guide.pdf). The [standalone HTML](dev/guide/ecological-dynamics-guide.html) can also be downloaded and opened locally.
- To see the proposed R syntax, read the [API proposal](dev/design/r-api-proposal.md). Its examples describe the intended interface.
- For object ownership, equation evaluation and numerical solving, read the [implementation architecture](dev/design/implementation-architecture.md).
- The [development workflow](CONTRIBUTING.md) covers setup and checks. The [porting map](dev/porting/porting-map.tsv) tracks implementation, and the [decision record](dev/porting/decisions.md) records accepted choices and open questions.
- The [public API audit](dev/porting/public-api-coverage.md) indexes the v0.3.2 interface and shows which growth, feeding, temperature and layer combinations run.
- To inspect how Julia implements a behaviour, follow the [upstream checkout instructions](upstream/PROVENANCE.md).

From an R console at the repository root, run `devtools::load_all()`. To install the local package, run `devtools::install()` and open `help("endport-package", package = "endport")`.
