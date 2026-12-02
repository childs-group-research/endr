# Generating Julia reference cases

The [grazer–alga case](../../tests/testthat/fixtures/alga-grazer/README.md) supplies a fixed food web, realised inputs, initial derivatives and a full reference trajectory. R contributors can read its CSVs directly. Rebuilding the expected values is an optional developer task. The [generator](generate-alga-grazer.jl) uses the pinned Julia checkout and checks the loaded source path, package version and clean commit.

From the R repository root, populate the [reference checkout](../../upstream/PROVENANCE.md). With Julia 1.12.5 available, run the following command. It creates a temporary project, resolves Julia dependencies using the usual Julia depot and writes to a fresh directory under the system temporary folder. The first run can take time to download and compile dependencies.

```sh
git submodule update --init upstream/EcologicalNetworksDynamics.jl
julia --startup-file=no -e '
  using Pkg
  Pkg.activate(; temp = true)
  Pkg.develop(path = realpath("upstream/EcologicalNetworksDynamics.jl"))
  output = mktempdir(; cleanup = false)
  push!(ARGS, output)
  include("dev/reference/generate-alga-grazer.jl")
'
```

The generator prints its output directory and solver-package versions. The expected versions and tolerances for this case are in the [fixture notes](../../tests/testthat/fixtures/alga-grazer/README.md). Compare the generated CSVs with the committed files before adopting any changes. The temporary project resolves compatible dependencies, so newer Julia solver releases can change the last digits.

For a new numerical case, save the ordered species and nutrient labels, realised network, parameter values, initial state and units. Record the derivative at the initial state and the trajectory at specified times, with its generator, exact upstream revision, solver settings, events and comparison tolerances. For random webs, save the realised matrix. Keep the generator here and its expected values under [test fixtures](../../tests/testthat/fixtures/README.md). Link the covered behaviour in the [porting map](../porting/porting-map.tsv).

## Public API and model combinations

Two independent scripts read the clean pinned source. The [binding generator](inventory-public-api.jl) prints the exported names and kinds. The [combination generator](audit-model-combinations.jl) exercises manual assembly and four default-construction paths, checks failures at construction and simulates every accepted case. Both print TSV on standard output. From the repository root, with the submodule populated, run the following to use the same temporary Julia project for both.

```sh
out=$(mktemp -d)
julia --startup-file=no -e '
  using Pkg
  Pkg.activate(; temp = true)
  Pkg.develop(path = realpath("upstream/EcologicalNetworksDynamics.jl"))
  for (source, target) in [("inventory-public-api.jl", "bindings.tsv"),
                           ("audit-model-combinations.jl", "cases.tsv")]
      open(joinpath(ARGS[1], target), "w") do io
          redirect_stdout(io) do
              Base.include(Module(), abspath("dev/reference", source))
          end
      end
  end
' "$out"
Rscript dev/porting/check-coverage.R "$out/bindings.tsv"
diff tests/testthat/fixtures/model-combinations/cases.tsv "$out/cases.tsv"
```

Inspect categorical differences exactly and numerical differences at the [fixture tolerances](../../tests/testthat/fixtures/model-combinations/README.md). A different compatible solver version can change the last printed digits. The binding index adds editorial cross-references to each generated binding. Update those references when a name moves. The [coverage audit](../porting/public-api-coverage.md) describes how to update the queue and inventories together.
