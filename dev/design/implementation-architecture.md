# Implementation architecture for endr

**Design proposal for the v0.3.2 port.** Build each ecological model once as an inspectable R value. From its realised parameters, prepare an evaluation plan that computes the rate of change of each state at a given time. Each simulation gets its own initial state, solver settings and event history. A researcher can then compare solvers or initial conditions on exactly the same food web, and a developer can test the ecological equations directly at a single state. The public calls are specified in the [API proposal](r-api-proposal.md). The [decision record](../porting/decisions.md) tracks the outstanding compatibility choices.

## Objects and ownership

```text
component calls  →  blueprints and bundles  →  model specification
                                                     │
                                                build_model()
                                                     ↓
                          realised model, including its numerical plan when runnable
                                                     │
initial state, observation times, controls  →  simulate_model()
                                                     ↓
                              solution with observations, model and event history
```

Use S3 classes over ordinary R lists for the public objects. The private records below can start as named lists. Their fields are an implementation contract for package developers. Users inspect them through the existing public accessors.

| Object | Contents | Lifetime |
|---|---|---|
| `end_blueprint` | Concrete component ID, variant, normalized arguments, named child recipes and any child explicitly delegated with `NULL`. | Reusable. A random web recipe retains its sampling request. |
| `end_bundle`, `end_spec` | A bundle is an ordered sequence of recipes. A spec owns the explicit roots, manual or default policy, and automatic-provider exclusions. | Adding or replacing a component returns a new value. A spec can be incomplete. |
| `end_model` | Original recipe, realised random choices keyed by recipe path, resolved component values, provider provenance, indices, structural topology, and a numerical plan when simulation requirements are satisfied. | Share across runs. `model_recipe()` can substitute the realised web and layer topologies for the original random recipes. |
| Numerical plan, private | Integer maps, aligned numerical parameters, selected growth and feeding functions, and applicable layer effects. | Prepared once per runnable model. Keep references to the resolved parameter data where the layout already suits the equations. |
| Run state, private | Current time and numeric state vector, live-species mask, next scheduled intervention, steady-state counter, output buffer and extinction log. | Created by each call to `simulate_model()`. It can be discarded on failure. |
| `end_solution`, `end_topology` | A solution holds the realised model, observation times and state matrix, effective controls, run status, and extinction records. A topology holds the structural graph and masks over its original indices. | Independent values. Date-specific topology can be reconstructed from the extinction log between two observations. |

Keep solver settings, initial abundances and current biomasses out of the model. Keep work arrays, mutable caches and event counters out of shared objects. Package-owned values should survive an RDS round trip. User-supplied functions carry R closure semantics, so their reproducibility also depends on their captured data. Public properties use exact names and read-only accessors. A partial model can expose a web and its roles while listing the missing simulation components. Numeric domain errors for a particular response can be reported at the readiness check without losing the ability to inspect the inputs. [Public object and diagnostic contracts](r-api-proposal.md)

## From components to a numerical plan

**One path for composition.** Give blueprints, bundles and specs a common S3 superclass with one binary `+` method. Separate left- and right-operand methods can conflict under R's group dispatch. The method checks the operand combinations defined in the API. Pipe-aware constructors consume a leading unnamed spec before matching the ordinary constructor arguments. Both forms call the same append operation. Neither form samples graphs or chooses ecological defaults. [Composition rules](r-api-proposal.md#objects-and-construction)

**One catalogue for building and inspection.** Keep a package-owned definition for each component and variant. Record its ID, family, exclusive slot if any, required providers, possible implications, child defaults, conflicts, coordinate type and realization function. Generate `component_catalog()` from these definitions. The growth and feeding families each have one exclusive slot. The four non-trophic layers share a queryable family and each has its own slot. Store context-dependent rules, such as selecting classic feeding for a complete layer, in the resolver. This puts the rule where the whole spec is available. [Default selection in Julia](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl) · [Supported layer combinations](interaction-layers.md)

| Build phase | Result |
|---|---|
| 1. Collect declarations | Flatten bundles, walk embedded children and record every provider path. Preserve constructor defaults, explicit `NULL`, and the difference between a scalar and a positional vector. |
| 2. Resolve structure and policy | Collect index and topology constraints before filling missing slots. Prefer explicit indices, then follow the API's inference priorities. Resolve implications, eligible defaults and on-demand traits until no new provider is needed. An explicit composite owns its default children. A resolver-created composite fills only unoccupied children. |
| 3. Materialize in dependency order | Compare random recipes by variant and normalized arguments before drawing. Draw once per resolved component and associate the result with every equivalent provider path. Realize the web first, derive roles and align named parameters to the canonical indices. Compare aligned recipes within their variant. Sample random layers in competition, facilitation, interference, refuge order. Seeded builds restore the caller's RNG state even after an error. |
| 4. Validate and publish | Reject conflicting providers, unmet requirements of a requested component and incompatible dimensions with their paths. Detect an unresolved dependency cycle with the requesting chain. Publish the structurally valid model atomically. Attach the numerical plan only when the selected laws and their inputs are ready. |

For example, `default_model(web, hill_exponent(1))` supplies a default bioenergetic response around the requested exponent. Adding an explicit `classic_response()` instead brings its own exponent of two and exposes a conflict. A manual spec containing just the food web has no such conflict and can answer topology queries. This distinction is why composition, structural build and simulation readiness need separate tests. [Resolver examples and precedence](r-api-proposal.md#how-components-resolve)

## Coordinates and ecological equations

The proposed mycorrhizal law reuses the species and environmental-stock positions, then appends fungal biomasses. Its stock-to-class and fungus-to-host maps supply the indices for nutrient limitation and resource exchange. The native plan selects a representation of the rectangular stock-access data independently of its existing feeding kernel. Both evaluations share one segment-local workspace and solver callback. [Mycorrhizal state layout](mycorrhizal-intake.md#simulation-and-inspection) · [Native design and evidence](../porting/mycorrhizal-intake.md#native-plan-and-access-layouts)

Choose one integer order for each model. For S species, positions 1 through S in the solver state are biomasses. If the selected growth law integrates N nutrients, their concentrations occupy positions S+1 through S+N. Keep label-to-position maps for both compartments, the ordered species indices of producers, and a lookup from species index to producer row. For example, if species 2 and 5 are producers, row 2 of a producer-by-nutrient matrix belongs to species 5. Nutrient nodes can also occur in an inspectable topology independently of a runnable nutrient-intake model. [Coordinate rules](component-reference.md#coordinates-and-data-shapes) · [Julia state queries](../../upstream/EcologicalNetworksDynamics.jl/src/solution_queries.jl)

Store structural adjacency as labelled sparse logical matrices for queries. For numerical evaluation, compile a consistently ordered pair of integer vectors `consumer[e]` and `resource[e]` over the actual trophic links. Gather edge parameters into matching vectors. An existing link may have a zero coefficient. Layer links have actor and recipient indices. The logistic competition matrix instead has the affected producer on the row. Keep these orientations explicit at the point where matrices become indices. Original indices, trophic roles and preferences persist for the whole run, including after an extinction. [Component shapes](component-reference.md) · [Layer orientation](interaction-layers.md#which-links-are-possible)

Use one ordinary R function, conceptually `rates(time, state, plan, live)`, that returns a double vector of the same length and order as `state`, in abundance per unit time for each compartment. It must give the same result when a solver retries a step at the same inputs. A rate evaluation cannot commit events, consume random draws or modify the model. Resolve allometry, temperature scaling, eligible edges and the choice of law at build time. Quantities that depend on current biomasses, including layer pressure and feeding denominators, are recomputed on each evaluation. Keep the flux functions callable from package tests. [Julia derivative assembly](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/dudt.jl)

1. Compute one production vector `G` in species order. Logistic growth uses biomass-weighted producer competition. Nutrient intake uses the minimum saturation across nutrients, with zero saturation for a zero nutrient and zero half-saturation constant. Facilitation changes a recipient's intrinsic growth rate where the selected model permits it.
2. Compute the selected functional response on feeding links. Refuge changes the classic attack rate in both the prey numerator and the handling denominator. Interspecific interference changes the classic denominator. For link i → j, where i consumes j, retain both biomass removed from j and biomass gained by i.

   | Feeding law | Gross resource loss on the link | Assimilated consumer gain on the link |
   |---|---|---|
   | Bioenergetic | Gain divided by link efficiency | Consumer biomass × metabolic rate × maximum consumption × response |
   | Classic or linear | Consumer biomass × response | Gross loss × link efficiency |

3. Sum gains by consumer and gross losses by resource, including both contributions on a self-link. For each species, form `G + gain - metabolic_loss`, apply any space-competition effect to the producer's net production, then subtract predation loss and background mortality. Retain positive efficiency on bioenergetic links as a readiness requirement because it is a divisor.
4. For each dynamic nutrient, take turnover × (supply − concentration) and subtract the sum of producer nutrient contents times their production `G`. Reuse the same `G` as in the species equation. This avoids multiplying production by producer biomass a second time, a bug fixed in upstream v0.3.2. [Growth and uptake](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/producer_growth.jl) · [Feeding fluxes](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/consumption.jl) · [Layer effects](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/effect_nti.jl) · [v0.3.2 release notes](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/releases/tag/v0.3.2)

This gives the six feeding-by-growth combinations one derivative assembly function. The build enforces Julia's restriction of complete non-trophic layers to classic feeding with logistic growth. Start with readable R kernels over indexed edges. A later optimization can replace an individual kernel once profiling and the same derivative tests justify it.

## How a simulation runs

Use **deSolve as the first backend**, with `lsodar` as the default and `radau` as an explicit alternative for stiff systems. LSODAR switches between nonstiff and stiff methods and can locate roots. RADAU is an implicit Runge–Kutta method with root support. The proposed controls default to `rtol = 1e-8` and `atol = 1e-14`. Accept only the documented additional options (`hini`, `hmax`, `maxsteps`) and translate them per method. The extinction threshold, proposed at `1e-12`, is a species-removal rule in biomass units. Changing solver tolerances controls numerical accuracy separately. Add deSolve to package imports when the first adapter lands and Matrix when sparse topology lands. [Solver control contract](simulation-and-analysis.md#starting-a-run) · [deSolve authors' reference](https://cran.r-project.org/web/packages/deSolve/refman/deSolve.html)

Give the backend adapter one job. It receives the numerical plan, a **fixed** live mask, a starting time and state, the requested observation times for a continuous segment, its right boundary, and validated solver controls. It reports observations reached, its last time and state, its reason for returning (boundary, candidate extinction, or failure), and diagnostics. Only this adapter knows deSolve's `func(t, y, parms, ...)` interface, where the first element of the returned list is the derivative vector. Translate solver columns by position so a species label such as `time` still works.

The package's run driver owns everything that changes the meaning of a state.

1. Build a supplied spec once or reuse the supplied model. Check readiness, align the initial state and thresholds, validate times and scheduled events, and allocate the run state. Keep the original state indices for the entire integration.
2. Integrate continuous segments. With no intervention or steady-state checks, pass the requested observation times to the solver in one call until a root or the end. A scheduled intervention creates a hard segment boundary, including when it falls between observations. With steady-state stopping enabled, evaluate the convergence rule at the requested observations. A first implementation may stop the segment at each such observation. The solver chooses its own internal step sizes.
3. When extinction detection identifies a downward crossing, set that species to zero, mark it extinct, record its time and cause, and restart with the new mask. Hold extinct species at zero. If the last species goes extinct, omit species roots from subsequent calls and continue through the requested times or prescribed stop. Nutrients remain dynamic and may recover from zero. At a shared boundary, resolve a continuous extinction first, run the scheduled updates in declaration order, apply removals after each, and then save the requested observation. Run each intervention once, including at the initial and final times. Prevent revival and repeated event processing at the same time. [Proposed event and convergence rules](simulation-and-analysis.md#extinctions-and-scheduled-interventions)
4. Return just the requested observations through the actual stop, the realised model, controls and extinction log. A known discontinuity can change topology between observations, so `get_topology(run, date)` consults the log. A truncated backend return, nonfinite state or unexplained failure raises `end_solver_error` with the method, diagnostic and last valid time. Small negative output within the proposed absolute tolerance is reported as zero. Preserve each law's treatment of trial values while the integrator estimates a step. In particular, the Hill responses use the absolute resource biomass raised to the exponent. [Response implementation](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/functional_response.jl) · [Solution contract](simulation-and-analysis.md#working-with-a-solution)

### Locating downward threshold crossings

The R port records continuous extinctions at the first downward crossing of a live species' threshold. The grid controls when users see biomasses. The solver localises a crossing within a segment, even when it falls between observations. Julia v0.3.2 uses a discrete callback that inspects accepted solver steps for a positive biomass strictly below the threshold and records removal at the detecting step. The resulting differences in event times can propagate into later trajectories. [Accepted timing decision and analytic example](../porting/decisions.md#accepted-decision-on-extinction-timing) · [Julia callback and initial record](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl)

Give the solver a root function for each live species using its biomass minus its threshold. Use a side-effect-free identity event with each root configured as terminal, validate the returned root, and let the driver apply the change. Solver-internal trial states and callback probes must never append to the event log. Verify the return time, boundary, direction of crossing, root residual and method-specific diagnostics. A nearby positive species or a nutrient at zero must not be removed merely because it falls within an absolute tolerance.

Two small deSolve 1.42 probes matter for implementation. A single decay starting at one with derivative minus its current value reaches one half at `log(2)` under both methods. For simultaneous linear declines starting at `(1, 2)` with rates `(-1, -2)` and thresholds `(0.25, 0.5)`, both reach their thresholds at 0.75. Request times `c(0, 0.3, 1.5)`, the default R proposal tolerances, and `events = list(func = identity_event, root = TRUE, terminalroot = 1:2)`, with `identity_event <- function(t, y, parms, ...) y`. Each method returned the correct terminal time and state. Each identified only one of the two root indices. LSODAR returned status 3 and RADAU returned −2 at that valid root. The adapter must interpret the method's diagnostics together with the state and time. Before enabling crossings, test its rule for coincident downward crossings against a near miss, a tangential touch and a restart that makes no time progress. [deSolve roots and events](https://cran.r-project.org/web/packages/deSolve/refman/deSolve.html#events)

## A numerical check before building the package API

Take the guide's model in explicit order `c("alga", "grazer")`. The only feeding edge is `consumer = 2L, resource = 1L`. Set logistic growth rate and capacity to one. For the grazer set metabolic rate to 0.2, maximum consumption to 4, half-saturation to 0.5, Hill exponent to one and efficiency to 0.5. There is one prey, preference one, and zero mortality and interference. At initial state `c(0.5, 0.1)`, production is 0.25, assimilated gain is 0.04, gross prey loss is 0.08, and grazer metabolism is 0.02. The rate function must therefore return **`c(0.17, 0.02)`**. This catches transposed links and efficiency applied on the wrong side before a solver is involved. [Worked Julia example and solver settings](../guide/ecological-dynamics-guide.qmd#a-producer-and-its-grazer)

The following standalone R example exercises the proposed solver boundary. It runs today with deSolve installed.

```r
grazer_rates <- function(time, state, parms) {
  alga <- state[[1]]
  grazer <- state[[2]]
  gain <- grazer * 0.2 * 4 * alga / (0.5 + alga)
  list(c(alga * (1 - alga) - gain / 0.5, gain - 0.2 * grazer))
}

initial <- c(alga = 0.5, grazer = 0.1)
times <- seq(0, 80, by = 0.25)
vapply(c("lsodar", "radau"), function(method) {
  out <- deSolve::ode(initial, times, grazer_rates, parms = NULL,
                      method = method, rtol = 1e-8, atol = 1e-10)
  unname(out[nrow(out), c("alga", "grazer")])
}, numeric(2))
```

Both methods finished near `c(0.09253053, 0.16843268)`. Across all 321 saved observations and both biomass columns, the maximum absolute differences from the guide's Julia trajectory were **2.74 × 10⁻⁸ or less for LSODAR** and **5.98 × 10⁻⁸ or less for RADAU** using deSolve 1.42. The [grazer–alga reference case](../../tests/testthat/fixtures/alga-grazer/README.md) supplies the labelled inputs, Julia derivatives, trajectory and case-specific comparison tolerances. Its [regeneration instructions](../reference/README.md) are for contributors updating the expected values.

## Implementation sequence and acceptance criteria

Use the existing `R/model-spec.R` for composition and `R/food-web.R` for topology construction. Put component definitions, resolution and numerical-plan preparation in their own files as those functions are added. Growth, feeding and derivative assembly should be readable as ecological equations in `R/growth.R`, `R/feeding.R` and `R/rates.R`. Keep the run driver in `R/simulate.R` and the deSolve translation in `R/solver-desolve.R`. Solution accessors can then use the stored matrix and event records without importing solver diagnostics. These are file boundaries for the implementation, with a test file alongside each behaviour in the porting map.

| First deliverable | Evidence that it works |
|---|---|
| Composition, structure and resolution | `+` and `|>` preserve the original spec and produce the same indexed web. Test an isolated species, conflicting embedded providers, a partial build, and a seeded build that restores the caller's RNG. |
| Pure rates for logistic and bioenergetic models | Reproduce the four fluxes and two derivatives above. Add fixtures for zero links, cannibalism and named inputs supplied out of order. |
| Continuous solver adapter and solution accessors | Run both methods with extinction disabled. Compare common-time trajectories, verify dimensions and ordering, and confirm a second run cannot change the first. Check that an incomplete backend result raises a typed error. |
| Other feeding laws, nutrient intake, complete layers and temperature | Compare fixed-state derivatives before whole trajectories. Include non-contiguous producer indices, a nutrient that starts at zero, and a distinct effect from each layer. Check allowed and rejected combinations at build time. |
| Events, early stopping and dated topology | Reproduce the analytic crossing time under both methods. Test initial zeros at a nonzero start, threshold zero, coincident and near-coincident crossings, scheduled events on and off the output grid, and refusal to revive an extinct species. Verify the [agreed treatment of feeding on extinct prey at Hill exponent zero](../porting/decisions.md#feeding-on-an-extinct-prey-at-hill-exponent-zero) against the two-species reference. |

The [porting map](../porting/porting-map.tsv) remains the record of implemented and verified behaviours. These milestones specify the work ahead. The scientific evidence for a row will come from tests of the package through its normal entry points.
