# Public API coverage for Julia v0.3.2

The [porting map](porting-map.tsv) is the implementation queue. The tables below define what each task has to demonstrate. To look up a Julia name, find it in the binding index, open its inventory record, then follow `behaviour_ids` to the R test in the map. For example, `NontrophicInteractions.Refuge.Topology` leads to the refuge topology constructor. Its inventory also distinguishes explicit links, adjacency input and a random draw. A task is verified only when its passing R tests cover its assigned cases. The initial audit linked 345 inventory records to 62 behaviours in the queue. At that point, 54 were planned and eight awaited a design decision.

| Question | Where to look |
|---|---|
| Which exported name am I porting? | [Binding index](public-bindings.tsv), including aliases and namespace entries |
| What are its ecological inputs, variants, constraints, dimensions, properties and aliases? | [Component inventory](coverage-components.tsv) and [component reference](../design/component-reference.md) |
| How do model construction, introspection, property access and extension points translate? | [Framework inventory](coverage-framework.tsv) and [R API design](../design/r-api-proposal.md) |
| How do simulation, graph queries, metrics, generators and layer bundles translate? | [Simulation and analysis inventory](coverage-simulation.tsv) and [solution design](../design/simulation-and-analysis.md) |
| Which models build, and what results should they give? | [Model-combination fixture](../../tests/testthat/fixtures/model-combinations/README.md) |
| Has an R choice been agreed or tested? | [Decisions](decisions.md) and the status on the [map row](porting-map.tsv) |

## Scope and evidence

The census loaded the clean [pinned upstream checkout](../../upstream/PROVENANCE.md) and enumerated exported bindings in the outer package and its exported, package-owned modules. There are **90 outer and 30 nested bindings**. A module's self-binding, its aliases and several names for the same component contribute to the count. The inventory also follows public behaviour that an export census misses: qualified blueprint constructors such as `Nutrients.Nodes.PerProducer`, generated property paths, operators and Base methods, overloads, docstrings, manual examples and user tests. Upstream internal code supplies the reference when an exported call delegates to it. Private framework machinery, legacy internals, SciML objects and external stability analysis have explicit boundaries in the inventories. [Export generator](../reference/inventory-public-api.jl) · [Original source review](upstream-audit.md)

Each inventory record identifies its upstream source, relevant upstream tests, intended R contract, disposition, task IDs and acceptance criterion. Multiple paths in a field are separated by semicolons. A dash under upstream tests means the source was identified and a directly relevant upstream test was not located. Use the criterion to write the R test. A cited test may verify only some of a row's cases. Related upstream-only entries are documentation boundaries and do not require reimplementing private code.

| Disposition | How to use the record |
|---|---|
| `port` | Preserve the ecological or numerical contract, including the stated masks, ordering and defaults. |
| `r-idiom` | Follow the R design for the interface or observable adaptation. The acceptance field says what to compare. |
| `decision` | Consult the linked decision task before relying on its pending choice. The independent cases may proceed. |
| `upstream-only` | Document the upstream facility and the R operation serving its public use, where applicable. |
| `r-extension` | Test against the R specification or an analytic value. Julia can provide a baseline for shared dynamics. |

## Model combinations

A model needs one producer-growth law, one feeding law, metabolism and mortality to simulate. The table assumes the required children are available, including an explicit assimilation efficiency for the linear reference cases. “Temperature” means supplying the temperature component. A manual model can use it in an independently specified rate. A default model also uses it to select or reject a feeding law.

| Explicit growth | Explicit feeding | No temperature or layers | Temperature, manual model | Temperature, default model | Complete non-trophic layers |
|---|---|---|---|---|---|
| Logistic | Bioenergetic | Runs | Runs | Rejected | Rejected |
| Logistic | Classic | Runs | Runs | Runs | Any subset, with or without temperature |
| Logistic | Linear | Runs | Runs | Rejected | Rejected |
| Nutrient intake | Bioenergetic | Runs | Runs | Rejected | Rejected |
| Nutrient intake | Classic | Runs | Runs | Runs | Rejected |
| Nutrient intake | Linear | Runs | Runs | Rejected | Rejected |

All fifteen nonempty subsets of competition, facilitation, interference and refuge run with logistic × classic. The logistic producer-competition matrix and the non-trophic competition layer are distinct components. A layer topology or intensity supplied on its own can be inspected without installing the complete layer or activating its effect. The structural conflicts apply even if the chosen layer would have zero numerical effect. [Growth and feeding declarations](../../upstream/EcologicalNetworksDynamics.jl/src/components/producer_growth.jl) · [Functional responses](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl)

For an omitted growth law, any nutrient component signals nutrient intake. Otherwise the resolver chooses logistic growth. For an omitted feeding law, temperature or a complete layer selects classic feeding. Otherwise it selects bioenergetic feeding. If both nutrient and layer signals are present and growth is inferred, construction fails. Explicit parents retain their constructor defaults, so `ClassicResponse()` in a warm model can yield different attack and handling rates from an inferred classic response. A model with explicitly chosen logistic growth can contain nutrient nodes as structural data without integrating nutrient states. [Default resolver](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl) · [State assembly](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl)

| Construction path tested | Cases | Integrated | Incompatible layer | Default temperature guard |
|---|---:|---:|---:|---:|
| Manual, both laws supplied | 192 | 42 | 150 | 0 |
| Default, both laws supplied | 192 | 38 | 90 | 64 |
| Default, infer both laws | 64 | 34 | 30 | 0 |
| Default, infer growth only | 192 | 38 | 90 | 64 |
| Default, infer feeding only | 64 | 34 | 30 | 0 |
| **Total** | **704** | **186** | **390** | **128** |

The fixture crosses each construction path and law choice with temperature absent or 298.15 K and every subset of the four layers. Each accepted case records initial derivatives and terminal states from the pinned package. The fixture is deterministic and uses one eligible link per supplied layer. Tests for alternative topologies, zero intensities, sampled links, parameter overrides, extinctions and interventions have separate map rows. The fixture documents the axis order, units, solver and comparison tolerances. [Cases and numerical expectations](../../tests/testthat/fixtures/model-combinations/README.md)

## Deliberate R differences

| Area | Julia v0.3.2 and the R contract | Map IDs |
|---|---|---|
| Assembly and mutation | Julia expands into a model and offers `add!`. R accumulates a specification through native pipes and addition, builds it explicitly, and returns independent values. The proposed property interface returns labelled snapshots. To change a rate or temperature, edit its recipe and rebuild dependent values. | `composition`, `component-resolution`, `property-access-contract` |
| Blueprint inspection | Julia exposes embedded and implied child predicates. In R, `blueprint_children()` lists the fields of an individual recipe, and `component_catalog()` enumerates its available variants. The upstream `blueprints()` query throws for concrete components tested in v0.3.2. | `blueprint-introspection` |
| Package authoring | Julia exposes property declarations and accepts custom assembly hooks. In endr v1, registration is internal. Other packages can compose built-in components, supply supported layer functions and write analyses using public accessors. | [`developer-extension-surface`](decisions.md#third-party-registration-in-v1) |
| Labels and randomness | The R design checks named metabolic classes after alignment. In R nutrient edge tables integer producer endpoints denote species indices, while the upstream numeric adjacency uses compact producer indices. Both expose compact producer-by-nutrient matrices. R treats equivalent dense and sparse producer-competition matrices alike. An explicit zero-weight table entry still preserves the edge. R generators use R's RNG. A realised web can be replayed across runs and solvers. | `component-raw-variants`, `nutrient-component-variants`, `random-food-web`, `standalone-generators`, `layer-sampling` |
| Refuge and zero attack rates | R preserves baseline zeros for every input format. Julia can apply a custom refuge function to a zero explicitly stored in a sparse attack matrix. | [`layer-feeding-effects`](decisions.md#custom-refuge-functions-and-zero-attack-rates) |
| Numerical readiness | Julia often admits zero-valued raw parameters. The proposed R readiness check catches combinations that make the active equations undefined, such as zero bioenergetic efficiency on a feeding link. | `numerical-readiness` |
| Topology diagnostics | Isolated producers and starving consumers use original species indices even when nutrients were declared first. The corresponding Julia topology overloads can return absolute graph indices. | `topology-queries`, `dated-topology` |
| Bundles and queries | Julia accepts abbreviated multiplex keywords, mutating helpers and separate role/count queries. R uses exact layer names, value-returning additions, labelled results and ordinary extraction. All upstream names have an inventory entry, including aliases consolidated into one R operation. | `multiplex-bundles`, `component-properties`, `topology-queries` |
| Extinct prey | R removes the feeding contribution of a recorded extinct prey from intake and the shared denominator at every Hill exponent. At exponent zero the Julia equations can give the consumer a positive gain. | [`extinction-crossing`](decisions.md#feeding-on-an-extinct-prey-at-hill-exponent-zero) |
| Solvers and event timing | The port uses R solvers. The proposed interface uses an observation grid, portable solver controls, scheduled state updates and opt-in steady-state stopping. Julia exposes SciML integration controls. The accepted R extinction rule locates a **downward crossing** between output times. Julia detects a subthreshold species on an accepted step. The R event-time test uses an analytic crossing. | `continuous-solve`, `simulation-controls`, `extinction-crossing`, `interventions`, `steady-stop` |
| Dynamic output | R provides species and nutrient projections, a long table, dated topology queries and diagnostic conditions. A logistic run with structural nutrient nodes has zero nutrient state columns. Julia's nutrient index query can name positions beyond that run's actual state. R rejects surplus nutrient initials for logistic growth. | `state-order`, `solution-views`, `run-diagnostics`, `dated-topology` |
| Symmetric non-trophic layers | A symmetric draw uses only pairs eligible in both directions. Julia assumes a reciprocal pool and can add an ineligible reverse. | [`asymmetric-pool`](decisions.md#symmetric-sampling-of-non-trophic-links) |
| Community measures | R computes richness, persistence, total biomass and effective Shannon diversity from the species biomass columns of each solution. Julia includes nutrient states in these calculations when the model integrates nutrients. | [`mixed-state-metrics`](decisions.md#community-measures-in-mixed-solutions) |
| Effective Shannon diversity | R returns zero for an observation when no species exceeds the cutoff. Julia returns one for the empty retained set. | [`empty-diversity`](decisions.md#effective-shannon-diversity-for-an-empty-community) |
| Component exclusions | R suppresses matching automatic providers throughout the recipe. Explicit providers can be supplied at any stage. | [Exclusion policy](decisions.md#persistent-exclusions-for-automatic-providers) |
| Sparse random food webs | R applies the S − 1 minimum to both link-count and connectance targets only when a connected web is required. Julia applies the link-count minimum unconditionally. Zero connectance retains all species with no feeding links whenever connectivity allows that outcome. | [`random-web-bounds`](decisions.md#zero-connectance-and-sparse-random-food-webs) |
| Structure in raw component recipes | Matrix axes can carry species identities. A separate declaration sets the shared order. Julia's per-instance child overrides on raw constructors have no public R v1 counterpart. | [Raw component decision](decisions.md#structure-in-raw-component-recipes) |

## Nutrient node inspection

The 4 December 2026 review matched the 120 exported bindings against a fresh census of Julia v0.3.2 and compared the component variants, property paths, queries and worked examples with the R interface. It uncovered one additional public contract in the inspection of nutrient models. [Binding index](public-bindings.tsv) · [R inspection contract](../design/r-api-proposal.md#inspecting-and-revising-a-model)

`component_catalog("nutrient_intake")` lists `nutrient_nodes` under both `can_imply` and `can_embed`. For an explicitly supplied `nutrient_intake()`, both `blueprint_children()` and the built model’s `components()` report the one-nutrient-per-producer fallback as `"implied"`. With two producers this yields two nutrient nodes. Passing `nodes = nutrient_nodes(1)` yields one node with origin `"embedded"`. When another component supplies the nodes, its provider path identifies their source. [R regression tests](../../tests/testthat/test-nutrient-node-provenance.R)

## Compiled derivative coverage

The compiled backend adds R implementation tasks to the queue. The existing verified law, solver and event rows provide the comparison behaviour. The new rows require independent R and fixture comparisons, evidence that deSolve called each intended native routine, and an installed-package check. Use the same committed Julia fixtures from a clone with the submodule uninitialised. [Compiled backend plan](compiled-backend.md) · [Numerical acceptance](compiled-backend.md#numerical-acceptance)

The [framework inventory](coverage-framework.tsv) links resolved law pairs, layer subsets and model ownership to their compiled tests. The [simulation inventory](coverage-simulation.tsv) links solver and extinction contracts and includes R-extension records for kernel selection, registered callbacks and full-call timings. The binding index continues to enumerate the pinned Julia exports.

## Mycorrhizal intake

Native coverage adds prepared access storage, host-specific growth and payment, zero-link and consumer kernels, state and root callback parity, selection, and whole-call performance before release. The developer probe supplies comparative measurements. Queue rows require integrated R tests and installed runs to reach `verified`. [Backend tasks](mycorrhizal-intake.md#native-integration-and-acceptance) · [Benchmark evidence](../benchmarks/mycorrhizal/README.md)

The `r-extension` records for `mycorrhizal_intake()` follow the four community mappings from declaration through rate calculation and simulation. The component inventory covers membership, access, parameter axes and selectivity. The framework inventory covers composition, inspection and backend selection. The simulation inventory covers direct delivery, host payments, state handling, ordinary nutrient-model reduction and the worked example. Expected values come from the model equations and an R comparison with `nutrient_intake()`. The Julia export census and pinned combination fixtures retain their upstream scope. [API design](../design/mycorrhizal-intake.md) · [Implementation plan and reference cases](mycorrhizal-intake.md)

## Keeping the coverage current

1. When adding or splitting a behaviour, update its queue row and the `behaviour_ids` on the relevant inventory records. An inventory record can describe several tasks. Verify the part assigned to each task and preserve remaining decision gates.
2. When an R contract changes, update its design, acceptance criterion and disposition together. Record any approved change in observable results in the decision log. Preserve the original Julia expectations in reference fixtures.
3. From the root run `Rscript dev/porting/check-coverage.R` and `Rscript dev/porting/next-task.R`. The coverage check reads committed tables with base R and also checks upstream evidence paths when the submodule is present. The selector independently checks the ordered work queue.
4. When advancing upstream, rerun the two [reference generators](../reference/README.md#public-api-and-model-combinations), compare the exported bindings and the case table, and review changed manual pages, variants, properties and tests. A matching export list alone cannot detect changed ecological behaviour.
