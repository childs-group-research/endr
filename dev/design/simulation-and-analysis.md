# Simulation and analysis

In the proposed R API the model, the initial state, and the output times are three separate inputs. The observation times, solver, and extinction rule can vary between runs of the same model. A solution carries the model that produced it, including the realised network and parameter values.

```r
web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
m <- build_model(default_model(web))
run <- simulate_model(m, initial = c(alga = 0.8, grazer = 0.1),
                      times = seq(0, 200, by = 1))
plot(run)
head(as.data.frame(run))
data.frame(time = run$time, richness = richness(run), biomass = total_biomass(run))
food_web_matrix(get_topology(run, date = 100))
```

## Starting a run

```r
simulate_model(model, initial, times, ..., nutrients = NULL,
               solver = solver_control(), extinction = extinction_control(),
               steady_state = NULL, events = list(), show_degenerated = TRUE)
solver_control(engine = "deSolve", method = "lsodar", rtol = 1e-8,
               atol = 1e-14, options = list())
extinction_control(threshold = 1e-12, verbose = FALSE)
steady_state_control(atol = 1e-8, rtol = 1e-6, consecutive = 3L)
state_event(times, update)
```

`model` accepts an `end_model` or an `end_spec`. The latter calls `build_model(model, seed = NULL)` once for this run. To share an identical random web across runs, build once and reuse the resulting model. A runnable model requires a functional response, producer growth, metabolism and mortality, together with their resolved dependencies. A linear model can be built and inspected with efficiency omitted. Supply assimilation efficiency explicitly for simulation. An `end_incomplete_model` error identifies missing components before integration. The dots must be empty. Arguments following them require their exact names. Each control constructor returns an object accepted by its corresponding argument. [Julia public simulation wrapper](../../upstream/EcologicalNetworksDynamics.jl/src/simulate.jl)

| Argument | Contract |
|---|---|
| `initial` | Initial biomasses of all `S` species. Supply one unnamed number to repeat, an unnamed vector of length `S` in model order, or a fully named vector with each species exactly once in any order. |
| `nutrients` | Initial abundances of all `N` nutrient states. Required when the growth law is `nutrient_intake()`. Same scalar/vector/names rules as `initial`, using nutrient labels. Supplying it with a growth law that has no nutrient states is an error. Supplies, turnover rates and producer nutrient concentrations are model parameters. None provides an initial abundance. |
| `times` | A finite, strictly increasing numeric vector of length at least two in model time units. Its endpoints define the integration interval. `c(0, 100)` requests two observations, `0:100` requests 101. Negative starting dates are valid. |
| `solver` | `solver_control()` with an exact engine and method name. First-release choices are `engine = "deSolve"` and `method = "lsodar"` or `"radau"`. Both support root-triggered events within an output interval. Scalar `rtol` and `atol` must be finite and positive. |
| `options` in `solver_control()` | A named list of method-specific `deSolve` controls. The portable v1 subset for both methods is `hini`, `hmax` (finite positive step sizes) and `maxsteps` (positive integer). The empty list uses the method’s own defaults. Other, duplicate or unnamed entries are errors. Numerical choices live here, outside the model specification. |
| `extinction`, `steady_state` | Each accepts its own control object or `NULL`. The defaults apply species extinctions and integrate to the last requested time. |
| `events` | An ordered list of `state_event()` objects. The empty list schedules no interventions. |
| `show_degenerated` | A single logical. `TRUE` emits one informational message when the final live topology is empty, splits into multiple weakly connected components, or contains isolated producers or starving consumers. Diagnostics remain available through the topology queries. |

Initial abundances and biomasses must be numeric, finite, and nonnegative. Names are exact, unique, and complete wherever a named vector is accepted. Recycling is limited to the explicit unnamed scalar case. Invalid arguments raise `end_input_error`. A backend failure, an incomplete time grid without an authorized termination, a nonfinite state, or a state below `-solver$atol` raises `end_solver_error` with the engine, method, last valid time if known, and backend message. Small negative round-off in `[-atol, 0)` is reported as zero. Only a successful run or an explicitly requested steady-state termination returns an `end_solution`. `deSolve` supports both proposed methods and documents the output-time and event interfaces. [deSolve reference](https://cran.r-project.org/web/packages/deSolve/refman/deSolve.html)

### Extinctions and scheduled interventions

`extinction_control()` takes one finite nonnegative threshold for all species or one per species under the `initial` name and length rules. At the first time, a species at or below its threshold is set to zero. The port's accepted rule then extinguishes a live species at its first downward threshold crossing, including between two saved times. Different observation grids should give the same crossing time within numerical accuracy. The species remains at zero for the rest of the run. Feeding on a recorded extinct prey contributes zero to intake and to the shared feeding denominator at every Hill exponent. Surviving prey retain their original preferences. A nutrient at zero can recover through supply. Thresholds do not apply to nutrients. `verbose = TRUE` emits a message for each extinction time. `extinction = NULL` disables biomass-threshold detection. Initially zero biomasses are still logged, as are intentional removals by scheduled events. [Decision and analytic acceptance test](../porting/decisions.md#accepted-decision-on-extinction-timing)

`state_event(times, update)` schedules a state change at each of the specified finite, unique, strictly increasing times within the closed simulation interval. `update` is an R function `function(time, state, model)` returning a list with the same two fields as `state`, `species` and `nutrients`. Each is a fully named numeric vector, with `numeric(0)` for absent nutrients. Labels, lengths and nonnegative finite values are validated. The projections are in model order. A callback may change live species biomasses and nutrient abundances. Attempting to restore an extinct species is an input error. An update that sets a live species to zero records its extinction.

At the initial time the extinction rule runs first. At later times a continuous extinction that coincides with an intervention is recorded first. Scheduled callbacks at the same time then run in list order, with zero/threshold removals applied after each update. A saved observation at that time shows the state after all events. Off-grid interventions and extinctions do not insert output rows. Each species has at most one extinction record. Julia offers SciML callbacks. The R proposal gives scheduled state changes and extinctions a solver-independent interface. The first release scopes custom callbacks to scheduled times. [Julia simulation guide](../../upstream/EcologicalNetworksDynamics.jl/docs/src/man/simulate.md) · [Julia extinction callback](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl)

### Optional stopping at a steady state

`steady_state_control()` is opt-in. At each requested time after the initial time, test `abs(dy_i/dt) <= atol + rtol * abs(y_i)` for every dynamic state, including nutrients, after applying any events. The two tolerances are finite nonnegative scalars, at least one positive, with `atol` in state units per model time unit and `rtol` in inverse model time units. Stop at the first output time meeting the criterion for `consecutive` successive observations (positive integer). An intervention or extinction clears the count before the next test. Qualification is suspended while a scheduled intervention is pending later in the interval. The last observation is the actual stopping time. Reaching the grid end without meeting the criterion returns `status = "completed"`. This is convergence under a stated observation rule, and depends on the chosen time grid. The exported Julia wrapper likewise defaults to running the whole interval. The older internal `find_steady_state` uses a separate callback convention. [Public defaults](../../upstream/EcologicalNetworksDynamics.jl/src/simulate.jl) · [Internal steady-state method](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl)

## Working with a solution

```r
get_model(x)
state_index(x)
biomass_matrix(x, species = NULL)
nutrient_matrix(x, nutrients = NULL)
extinctions(x, date = NULL)
as.data.frame(x)    # long table
plot(x, ...)        # base graphics
```

An `end_solution` exposes `$time` (double vector of saved times), `$status` (`"completed"` or `"steady_state"`) and `$solver` (the effective solver control). All other contents are accessed through these functions. Earlier results keep their realised model and time series if a user edits a model or a returned table later. `print(x)` reports the status, interval, saved-time count, species/nutrient counts and engine/method. [Model-copy and indexing tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/08-post-simulation.jl)

| Accessor | Result |
|---|---|
| `get_model(x)` | An `end_model` snapshot of the run, including any sampled inputs. Reusing it gives the same model. |
| `state_index(x)` | Lists only integrated states. Logistic growth with separately declared nutrient nodes has species states only, although the structural topology contains the nutrients. A data frame with `state_index` (one-based integer in the concatenated state), `compartment` (`"species"` or `"nutrients"`), `index` (one-based within that compartment) and `name` (character). Species precede nutrients. This covers Julia’s `get_species_indices` and `get_nutrients_indices`. |
| `biomass_matrix(x, species)` / `nutrient_matrix(x, nutrients)` | A double matrix with one row per saved time and named columns in the selected order. Pair its rows with `x$time`. `NULL` selects the entire compartment in model order. A character vector or positive whole-number indices select specific columns. Unknown, repeated or missing selectors are errors. Dimensions persist for one or zero columns, including the `length(x$time)` by `0` matrix for a model without nutrient states. |
| `as.data.frame(x)` | Plain long data frame with columns `time` (double), `compartment` (character), `name` (character) and `value` (double). Rows are sorted by time, then by `state_index`. No transformation of labels into R variable names. |
| `extinctions(x, date)` | Data frame with columns `index` (integer species index), `species` (character label), `time` (double) and `cause` (`"initial"`, `"threshold"` or `"intervention"`). Sorted by time, then original species index. A finite scalar `date` in the simulated interval selects records with `time <= date`. `NULL` includes every record. An empty result has the same typed columns. Initial removals are recorded at `x$time[1]`. A direct scheduled removal, including a positive value reduced below its threshold by that intervention, has cause `"intervention"`. |
| `plot(x, ...)` | A base R line plot of the species biomass columns against `x$time` in model order. `...` supplies graphical arguments. The return is `invisible(x)`. |

The Julia `simulate` docstring says `1e-5` for extinction, while its executable wrapper and simulation guide use `1e-12`. Its internal callback tests for biomass *below* the threshold at accepted solver steps and initial zeros are stored at literal time `0`. The R contract takes the wrapper’s value, specifies equality at initialization, uses crossing times, and honours a nonzero starting date. Cross-language comparisons should use common output times and tolerances and allow for those event differences. [Public wrapper](../../upstream/EcologicalNetworksDynamics.jl/src/simulate.jl) · [Callback and initialization](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl) · [Simulation guide](../../upstream/EcologicalNetworksDynamics.jl/docs/src/man/simulate.md)

## Measuring the community

All four measures use species biomass at each saved time. For a solution with dynamic nutrients, `richness(run)` gives the same result as `richness(biomass_matrix(run))`. The same rule applies to persistence, total biomass and effective Shannon diversity. Nutrient pools can be inspected with `nutrient_matrix(run)`. [Decision on mixed solutions](../porting/decisions.md#community-measures-in-mixed-solutions)

```r
richness(x, threshold = 0)
persistence(x, threshold = 0)
total_biomass(x)
shannon_diversity(x, threshold = 0)
```

`x` accepts an `end_solution`, a single numeric vector of species biomasses, or a numeric matrix with times in rows and species in columns. Vectors yield one value. Matrices and solutions yield one value per row in input order, with no averaging or interpolation. All entries must be finite and nonnegative. `threshold` is one nonnegative finite scalar, in biomass units. It defines an analytical cutoff independent of extinction events.

| Function | Per-observation definition | Result on `c(0, 0)` |
|---|---|---|
| `richness` | Integer count with `B_i > threshold`. | `0L` |
| `persistence` | Richness divided by the total number of input species, including initially extinct species. | `0` |
| `total_biomass` | Sum of all species biomasses as a double. | `0` |
| `shannon_diversity` | Effective number of species (Hill number of order 1). Keep `B_i > threshold`. If any remain, form `p_i = B_i / sum(B_retained)` and return `exp(-sum(p_i * log(p_i)))`. For two equally abundant retained species the answer is `2`. | `0` |

R scales the retained biomasses by the largest one before computing their shares. This preserves effective diversity when a direct sum overflows. For instance, three species with biomass `1e308` each still have effective diversity 3. [Numerical regression tests](../../tests/testthat/test-community-measures.R)

With zero input species, persistence is `NA_real_` (zero denominator), richness is `0L` and total biomass is `0`. R reports zero effective species whenever no species exceeds the cutoff. The same convention applies to a row of a trajectory even if other observations contain living species. Julia v0.3.2 returns `1` in the empty case from `exp(0)`. [Julia diversity source](../../upstream/EcologicalNetworksDynamics.jl/src/diversity.jl) · [Decision on empty-community diversity](../porting/decisions.md#effective-shannon-diversity-for-an-empty-community)

The Julia analysis guide describes the measures in terms of species, although its solution methods include the whole stored state. Its stability guide refers readers to EcoNetPostProcessing.jl. Legacy functions such as `community_cv`, `species_cv`, `synchrony`, `evenness`, and `simpson` under `Internals` are outside the top-level v1 contract. The time grid and biomass matrix are directly available for these calculations in R. [Julia diversity source](../../upstream/EcologicalNetworksDynamics.jl/src/diversity.jl) · [Output-analysis guide](../../upstream/EcologicalNetworksDynamics.jl/docs/src/man/output-analysis.md) · [Stability guide](../../upstream/EcologicalNetworksDynamics.jl/docs/src/man/stability.md)

## Topology before and after extinction

```r
get_topology(x, ..., without_species = NULL, without_nutrients = NULL, date = NULL)
remove_species(topology, species)
live_nodes(x, group = "species")
n_live(x, group = "species")
trophic_adjacency(x)
adjacency_matrix(x, source = "species", edge = "trophic", target = "species",
                 transpose = FALSE, prune = TRUE)
food_web_matrix(x, transpose = FALSE, prune = TRUE)
disconnected_components(x)
isolated_producers(x)
starving_consumers(x)
```

`get_topology()` returns an independent `end_topology` value. With a built model, `without_species` and `without_nutrients` designate nodes to remove. With a solution, `date` selects any time within the realised interval, defaulting to its end. It removes species whose recorded extinction time is at or before that date. An unrecorded low positive biomass stays live. Model calls reject `date`. Solution calls reject the `without_*` arguments. For a subsequent hypothetical removal, use `remove_species(get_topology(run, date = t), species)`. The dots must be empty. A removal selector may be exact labels, one-based compartment indices, or a logical mask of exact compartment length in original order. `NULL` and empty selectors remove nothing. Reject unknown labels, invalid or duplicate indices, missing values and repeated removal of an already absent node. Removals are atomic and return a new topology. Whole compartments retain their labels and original indices, even when every member has been removed. Species and nutrient labels are globally unique in the model. [Julia extraction and removal](../../upstream/EcologicalNetworksDynamics.jl/src/topology.jl) · [Topology tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/07-model_topology.jl)

The analysis functions accept a model, solution or topology, using the full model or end-of-run topology where conversion is needed. Apply `get_topology()` first for date-specific or hypothetical analyses. A request for a missing compartment, edge type or original food web raises `end_input_error`. A present compartment with zero live members returns a typed empty result.

| R query | Result and upstream mapping |
|---|---|
| `live_nodes(x, group)` | Data frame with `index` (original compartment-relative index) and `name`, in original order. `group` is exactly one of `"species"`, `"nutrients"`, `"producers"`, `"consumers"`, `"prey"`, `"tops"`. The latter four filter the original food web’s role assignments to live species. A producer has no outgoing feeding link, a consumer has one or more. Prey have incoming feeding links, tops have none. This combines Julia’s six `live_*` methods. |
| `n_live(x, group)` | Integer `nrow(live_nodes(x, group))`. Covers the six `n_live_*` functions. |
| `trophic_adjacency(x)` | Named list indexed by each live species label, containing character vectors of its live prey in original species order. A live basal species has `character(0)`. Only species-to-species trophic links are included. |
| `adjacency_matrix(x, source, edge, target, transpose, prune)` | A labelled sparse logical matrix from the R `Matrix` package. Row compartment is `source`, column compartment is `target` (`"species"` or `"nutrients"`). `edge` is an installed interaction type, e.g. `"trophic"` or `"refuge"`. Row `i`, column `j` is `TRUE` when `i` acts on `j`. `transpose = TRUE` swaps the result axes. `prune = TRUE` drops removed nodes, retaining original ordering. `FALSE` retains their all-false rows/columns. This also covers Julia’s `species_adjacency_matrix` by setting both compartments to `"species"`. |
| `food_web_matrix(x, transpose, prune)` | Convenience form of `adjacency_matrix()` for species-to-species trophic links. Rows are consumers and columns resources. Maps Julia’s `foodweb_matrix`. |
| `disconnected_components(x)` | List of `end_topology` values, one per weakly connected component across all live node and edge types. Retain the original indices in each. Sort by first original node (species first, then nutrients). An empty graph yields `list()`. |
| `isolated_producers(x)` | Same two-column schema and order as `live_nodes()`. Lists live original producers with no other live neighbour over any edge type, ignoring self-links. A nutrient link therefore prevents producer isolation. |
| `starving_consumers(x)` | Same schema. Lists live original consumers with no directed species-to-species feeding path to any live original producer. A consumer that loses its only prey remains a consumer. |

The R diagnostic tables use each species' index within the original species compartment even when nutrient nodes are declared first. On Julia v0.3.2, with two nutrient nodes declared before a two-species food web, the topology overloads can report absolute graph indices 3 and 4 for species 1 and 2. The Julia model-level starvation query can also fail while looking up the original role indices. R obtains those roles directly from the built model. [Julia diagnostic queries](../../upstream/EcologicalNetworksDynamics.jl/src/topology.jl) · [R topology tests](../../tests/testthat/test-topology.R)

Installing both a food web and nutrient nodes in Julia adds trophic links from every producer to every nutrient, even before inspecting uptake coefficients. The R topology follows that structural rule. An unconsumed producer can thus remain connected through nutrients while reporting zero outgoing entries in the species-only food web matrix. Topology snapshots describe structure. Nutrient abundance at any time is queried through `nutrient_matrix()`. [Nutrient topology trigger](../../upstream/EcologicalNetworksDynamics.jl/src/components/nutrients/nodes.jl) · [Julia query definitions](../../upstream/EcologicalNetworksDynamics.jl/src/basic_topology_queries.jl) · [Topology graph model](../../upstream/EcologicalNetworksDynamics.jl/src/Topologies/Topologies.jl)

## Observable examples for parity checks

- Supply `initial = c(grazer = 0.1, alga = 0.8)` for the example above. `biomass_matrix(run, "alga")[1, 1]` is `0.8` for either species order in the input.
- For a nutrient-intake model with two species, two nutrient nodes and initial values `initial = 0.5, nutrients = c(1, 3)`, the first saved state is `c(0.5, 0.5, 1, 3)` in canonical order. At that observation `richness(run)[1]` is `2L`, `persistence(run)[1]` is `1`, `total_biomass(run)[1]` is `1`, and `shannon_diversity(run)[1]` is `2` within floating-point tolerance.
- Start the example above at time `5` with `initial = c(alga = 0, grazer = 0.1)`. `extinctions(run, date = 5)` records `alga` at `5`. `starving_consumers(get_topology(run, date = 5))$name` is `"grazer"`. With pruning disabled the reduced trophic matrix still has two rows and two columns.
