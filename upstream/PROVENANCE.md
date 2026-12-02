# Julia reference

The R port targets **EcologicalNetworksDynamics.jl v0.3.2** from `econetoolbox/EcologicalNetworksDynamics.jl`. The Git submodule at `upstream/EcologicalNetworksDynamics.jl/` records the exact revision. [Upstream release](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/releases/tag/v0.3.2) · [Release commit](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/commit/9ee049a60d76cd62b7ebdaca43d29e2979253005)

| Identifier | Value |
|---|---|
| Commit | `9ee049a60d76cd62b7ebdaca43d29e2979253005` |
| Registered source tree | `04a30ff7c90c157eaf09e2e165339953aeefd422` |

The source tree of the archive used in the original audit matches the registered tree for this release. The archive and the pinned checkout therefore supply the same files. [Julia General registry](https://github.com/JuliaRegistries/General/blob/master/E/EcologicalNetworksDynamics/Versions.toml) · [Upstream licence](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/blob/9ee049a60d76cd62b7ebdaca43d29e2979253005/LICENSE)

From the R repository root, populate the reference and inspect the checked-out commit with

```sh
git submodule update --init upstream/EcologicalNetworksDynamics.jl
git -C upstream/EcologicalNetworksDynamics.jl rev-parse HEAD
```

The [reference generators](../dev/reference/README.md) allow untracked Finder `.DS_Store` files anywhere in the checkout. A staged file, a tracked change or any other untracked file reported by Git stops generation. The same rule applies in a fresh clone.

The submodule has its own Git ignore rules. To also hide Finder files in ordinary Git status for a local clone, add `.DS_Store` and `!.DS_Store/` on separate lines to the file named by `git -C upstream/EcologicalNetworksDynamics.jl rev-parse --path-format=absolute --git-path info/exclude`. The second rule keeps the contents of a directory with that name visible.

When advancing the pin, include the upstream comparison, update these identifiers and review affected [porting map entries](../dev/porting/porting-map.tsv) and fixtures in the same change.
