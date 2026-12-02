# endport

`endport` is the working name for a standalone R port of EcologicalNetworksDynamics.jl v0.3.2. The planned API builds ecological models from components using `+` or the native R pipe `|>`, then simulates them with an R solver. The current package installs and provides package help. Model construction and simulation are planned.

## Where to start

- To understand the models, open the [illustrated model guide (PDF)](dev/guide/ecological-dynamics-guide.pdf). The [standalone HTML](dev/guide/ecological-dynamics-guide.html) can also be downloaded and opened locally.
- To see the proposed R syntax, read the [API proposal](dev/design/r-api-proposal.md). Its examples describe the intended interface.
- To contribute, start with the [development workflow](CONTRIBUTING.md), then choose a behaviour from the [porting map](dev/porting/porting-map.tsv). The [decision record](dev/porting/decisions.md) distinguishes agreed behaviour from open questions.
- To inspect how Julia implements a behaviour, follow the [upstream checkout instructions](upstream/PROVENANCE.md).

From an R console at the repository root, run `devtools::load_all()`. To install the local package, run `devtools::install()` and open `help("endport-package", package = "endport")`.
