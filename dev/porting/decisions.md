# Porting decisions

## Agreed scope

- The R package implements the public ecological behaviours of the [pinned Julia release](../../upstream/PROVENANCE.md). This includes its supported combinations of growth, feeding and non-trophic layers. In a runnable model each full non-trophic layer is compatible with classic feeding and logistic producer growth. A manual model can hold a layer and its required traits and data before either law is supplied. [Model guide](../guide/ecological-dynamics-guide.qmd)
- R users will assemble model specifications from component constructors through native `|>` or an overloaded `+`. Equivalent specifications should build the same model. [R API proposal](../design/r-api-proposal.md)
- R solvers drive the simulations. Normal installation, tests and package checks use R. Julia serves as a development reference when producing expected results. [Reference cases](../reference/README.md)

## Accepted decision on extinction timing

**Accepted 2 December 2026.** During continuous integration with extinction detection enabled, record a live species' first **downward crossing** of its biomass threshold. Locate the event between requested observation times if necessary. At the estimated crossing time, set the species' biomass to zero and keep it extinct. An upward crossing, a tangential touch followed by recovery, or a nutrient reaching zero does not trigger this rule. The public API specifies initial removals and scheduled interventions separately. [Extinction and intervention contract](../design/simulation-and-analysis.md#extinctions-and-scheduled-interventions)

The crossing gives every R solver the same biological event to estimate. Numerical estimates can differ within tolerance. Julia v0.3.2 checks for a positive subthreshold biomass at an accepted integration step and records the removal at the detecting step. This deliberate R timing choice can affect subsequent trajectories. Use an analytic event time to test the R rule. Use the Julia reference to test continuous dynamics with extinction detection disabled. [Julia extinction callback](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl) · [Solver design](../design/implementation-architecture.md#locating-downward-threshold-crossings)

**Acceptance case.** Start one producer at biomass 1 with zero growth and metabolic loss, mortality 1, and threshold 0.5. Before removal its biomass is `exp(-t)`. With observation times `c(0, 1, 2)`, expect one `"threshold"` event at `log(2)` and observed biomasses `c(1, 0, 0)`. Repeat with a finer grid. For each grid and each supported solver, compare the logged time to `log(2)` within `1e-7` model time units at `rtol = 1e-8`, `atol = 1e-14`. This tolerance is specific to the example. [Package-level extinction tests](../../tests/testthat/test-extinction.R)

## Linear feeding efficiency

**Accepted 2 December 2026 (`linear-default`).** Follow Julia v0.3.2 for both manual and default models. A linear response supplies a consumption rate of 1 and homogeneous preferences. Omitting assimilation efficiency leaves that component absent in the built model. Users can inspect the model at this stage. Julia’s ordinary simulation also accesses the efficiency matrix for species with an empty prey list, so this requirement applies even to a web with zero links. R reports `efficiency` among the missing components during the simulation readiness check. To simulate, add a separate declaration such as `efficiency(0.5)` or use the R shorthand `linear_response(efficiency = 0.5)`. The Miele efficiencies are available through `efficiency("miele2019")`. [Julia response declaration](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl) · [Julia default selection](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl) · [Julia consumption equation](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/consumption.jl)

## Custom refuge functions and zero attack rates

**Accepted 3 December 2026 (`layer-feeding-effects`).** In R a baseline attack rate of zero stays zero under every refuge function, including on a declared feeding link. Only positive baseline rates are passed to the function. This makes the same ecological parameters produce the same dynamics across scalar, matrix and edge inputs.

Julia v0.3.2 applies a refuge function to the entries stored in the sparse attack-rate matrix. With positive refuge intensity, at least one refuge link and the custom function `(x, dx) -> x + 1`, the representation of a zero can change the resulting feeding rate. The default refuge function maps zero to zero in every case. [Julia refuge calculation](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/effect_nti.jl) · [Julia attack-rate expansion](../../upstream/EcologicalNetworksDynamics.jl/src/GraphDataInputs/expand.jl)

In the pinned Julia run, consumers 3 and 4 each ate resources 1 and 2. Reading the four attacks in the order 3→1, 4→1, 3→2, 4→2 gave the following results for the same declared food web and refuge layer.

| Input for attack rates | Initial attacks | Attacks after the custom refuge function |
|---|---|---|
| Dense matrix, or adjacency list explicitly supplying both zero rates | 0, 2, 3, 0 | 0, 3, 4, 0 |
| Sparse matrix explicitly storing all four entries | 0, 2, 3, 0 | 1, 3, 4, 1 |

R returns `0, 3, 4, 0` for both representations and for the equivalent edge table. The feeding links stay in the structural web. [R regression tests](../../tests/testthat/test-refuge-zero-attacks.R)

## Symmetric sampling of non-trophic links

**Accepted 3 December 2026 (`asymmetric-pool`).** In a symmetric layer draw, a species pair qualifies only when both directed links satisfy the layer's ecological rules. For `P` qualifying unordered pairs, sample `n_links / 2` or `round(connectance * P)` pairs without replacement and include both arrows. The largest feasible count is `2 * P`. If `P = 0`, any valid connectance yields an empty layer and a positive link count is an error. Directed draws continue to use all eligible arrows.

For example, a grazer can facilitate kelp, whereas only a producer can receive recruitment facilitation in this model. Adding the reverse arrow would violate the definition of the layer. Julia v0.3.2 assumes a reciprocal mask when constructing a symmetric draw, so on a mixed mask its answer can depend on species order or contain an ineligible reverse. [Julia eligibility and sampler](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/nontrophic_interactions.jl) · [R regression tests](../../tests/testthat/test-asymmetric-layer-sampling.R)

## Feeding on an extinct prey at Hill exponent zero

**Accepted 3 December 2026 (`extinction-crossing`).** A prey recorded as extinct contributes zero to feeding intake and the shared feeding denominator, including at Hill exponent zero. Surviving prey retain their original diet weights. The rule applies from the recorded removal time onward and also covers species removed at initialization. [R extinction tests](../../tests/testthat/test-extinction.R)

Julia v0.3.2 accepts a Hill exponent of zero. In classic and bioenergetic feeding, the prey term contains `abs(B_prey)^h`. At zero biomass and zero exponent it evaluates to one. A predator can therefore receive a positive feeding gain from a species already recorded as extinct. The default exponent is two. [Julia Hill exponent validation](../../upstream/EcologicalNetworksDynamics.jl/src/components/hill_exponent.jl) · [Feeding equations](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/functional_response.jl)

In this pinned Julia run, species 1 is the sole prey and starts extinct. The consumer starts at one. With no handling time, metabolic losses or mortality, its only possible source of biomass gain is feeding.

```julia
using EcologicalNetworksDynamics
fw = Foodweb([0 0; 1 0])
for h in (0, 1)
    response = ClassicResponse(attack_rate=1, handling_time=0, e=1, M=1, h=h)
    m = default_model(fw, response, Metabolism(0), Mortality(0))
    sol = simulate(m, [0.0, 1.0], 1.0; saveat=0.25, show_degenerated=false)
    @show h sol.retcode sol.t sol.u[end] get_extinctions(sol)
end
```

| Hill exponent | Initial rates (prey, consumer) | Observed outcome |
|---|---|---|
| 0 | −1, +1 | With default solver tolerances, the prey stayed at zero and the consumer reached 2.718286 at time 1. |
| 1 | 0, 0 | Julia reached time 1 with both biomasses unchanged at every observation. |

Repeating the zero-exponent classic run with `reltol=1e-9, abstol=1e-12` returned `Unstable` with only the initial observation. The initial rates show that the positive intake arises in the feeding equation itself. A bioenergetic check with efficiency 1, maximum consumption 4, half-saturation density 0.5, species metabolic rates (0, 1) and zero mortality also gave consumer biomass 2.718284 at time 1 for `h = 0`, compared with 0.367880 for `h = 1` at default solver tolerances.

Julia computes the feeding derivatives before resetting extinct species' state entries. The R contract holds extinct species at zero for the rest of the run. Keeping the positive feeding term while clamping the prey would let the consumer grow without a biomass source. [Julia derivative assembly](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/dudt.jl) · [Julia integration and extinction handling](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/simulate.jl)

## Community measures in mixed solutions

**Accepted 3 December 2026 (`mixed-state-metrics`).** When a simulation contains both species and nutrients, `richness()`, `persistence()`, `total_biomass()` and `shannon_diversity()` use the species biomasses at each saved time. Passing the solution directly gives the same values as passing `biomass_matrix(run)`. Persistence divides by the original number of species, including any that went extinct. Nutrients are resource pools and their concentrations can have different units from species biomass. Their values remain available through `nutrient_matrix(run)`. [Community measures](../design/simulation-and-analysis.md#measuring-the-community) · [R regression tests](../../tests/testthat/test-diversity-boundaries.R)

For two species with biomass 0.5 each and nutrient pools of 1 and 3, R gives richness 2, persistence 1, total biomass 1 and effective Shannon diversity 2. Julia v0.3.2 applies the same formulas to all four stored states and returns 4, 1, 5 and approximately 2.971, respectively. With a strict cutoff of 0.5, R persistence is 0 and Julia persistence is 0.5. [Julia diversity methods](../../upstream/EcologicalNetworksDynamics.jl/src/diversity.jl)

## Effective Shannon diversity for an empty community

**Accepted 3 December 2026 (`empty-diversity`).** At each observation, `shannon_diversity(x, threshold)` returns zero when no species has biomass strictly greater than `threshold`. This includes a vector with zero species, an all-zero observation and an observation whose largest biomass equals the cutoff. With exactly one species above the cutoff, effective diversity is one. Positive nutrient pools in a mixed solution contribute to neither count. [R regression tests](../../tests/testthat/test-diversity-boundaries.R)

With no retained species there are no biomass shares to normalise. R reports zero effective species by convention. Julia v0.3.2 sums the empty entropy terms and returns `exp(0) = 1`. For example, with species biomasses `c(0.5, 0.25)` and a cutoff of `0.5`, R returns zero effective species even though total biomass is `0.75`. The cutoff applies to this observation's diversity calculation. [Julia diversity calculation](../../upstream/EcologicalNetworksDynamics.jl/src/diversity.jl) · [R community measures](../design/simulation-and-analysis.md#measuring-the-community)

## Persistent exclusions for automatic providers

**Accepted 3 December 2026 (`exclusions`).** In `default_model(..., without = ids)`, exclusions belong to the recipe. They apply during every build, including after additions, replacements and replay through `model_recipe()`. An exact component or family ID suppresses matching automatic defaults, inferred structure and on-demand dependencies. Excluding a selected law leaves its slot open. Explicit declarations and children embedded in an explicitly declared component can supply an excluded ID at any stage. Conflicting declarations and unmet requirements follow the usual build checks. [Component resolution](../design/r-api-proposal.md#how-components-resolve) · [R regression tests](../../tests/testthat/test-exclusions.R)

For example, `default_model(web, without = "mortality")` builds an inspectable model with mortality missing. Supplying `mortality(0.1)` in that call or appending it later produces the same runnable model. Julia v0.3.2 scopes exclusions to an individual addition. It rejects an explicitly supplied exact match such as `Mortality(0.1)` with `without=Mortality` in the same call and accepts the provider in a later addition. [Julia addition rules](../../upstream/EcologicalNetworksDynamics.jl/src/Framework/add.jl) · [Upstream exclusion example](../../upstream/EcologicalNetworksDynamics.jl/test/user/05-default_model.jl)

## Calling primitive R functions as layer effects

**Accepted 4 December 2026 (`layer-component-variants`).** A competition, facilitation or refuge effect receives the original quantity and the incoming effect as two positional arguments. Users can supply an R primitive directly. If the primitive cannot accept that call, the simulation reports the error when the effect is first evaluated, naming the layer and recipient species. For example, `sqrt` raises an argument-count error and `+` adds the two inputs. [R regression tests](../../tests/testthat/test-layer-component-variants.R)

Julia v0.3.2 checks the inferred return type for a call with two floating-point arguments during component validation. In R the existing declaration check handles ordinary functions, and each evaluation must give one finite number. [Julia functional-form check](../../upstream/EcologicalNetworksDynamics.jl/src/components/nontrophic_layers/nontrophic_components_utils.jl) · [R layer effects](../design/interaction-layers.md#constructors)

## Third-party registration in v1

**Accepted 4 December 2026 (`developer-extension-surface`).** In v1 the endr package owns component IDs, default selection, dependency hooks and model property paths. Registration is internal. Other R packages can return bundles of built-in components, supply custom effects through the layer constructors, and compute new measures with the public model and solution accessors. [Public API](../design/r-api-proposal.md#building-on-endr) · [R regression tests](../../tests/testthat/test-developer-extension-surface.R)

Julia v0.3.2 exports `@expose_data` to declare properties and accepts user-supplied defaults and dependency hooks on `add!`. These authoring interfaces are outside the R v1 port. Built-in hooks such as the body mass supplied for allometric rates are part of the port. [Julia property declaration](../../upstream/EcologicalNetworksDynamics.jl/src/expose_data.jl) · [Julia component addition](../../upstream/EcologicalNetworksDynamics.jl/src/Framework/add.jl)

## Zero connectance and sparse random food webs

**Accepted 4 December 2026 (`random-web-bounds`).** By default, `food_web()` requires the generated web to be connected when feeding arrows are treated as undirected links. Joining S species requires at least S − 1 links, so the constructor rejects lower targets. With `reject_if_disconnected = FALSE`, a five-species niche web can target two links using either `n_links = 2` or `connectance = 2/25`. The usual tolerance and attempt limit apply to the draw. [R regression tests](../../tests/testthat/test-random-web-bounds.R)

For both niche and cascade generators, `connectance = 0` means all S species are present and every entry of the S × S feeding matrix is false. The standalone helpers return this matrix directly. A constrained web admits it when disconnected species are allowed or when S = 1, since one species is connected on its own. The niche link-count argument still requires a positive integer. [Food-web specification](../design/component-reference.md#species-and-the-trophic-network)

Julia v0.3.2 applies the S − 1 minimum to a constrained link-count target even when disconnected webs are allowed. Its connectance path applies the equivalent minimum only when connectivity is required. The upstream tests also exercise a zero-connectance niche web with connectivity disabled. [Julia target checks](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/foodwebs.jl) · [Julia food-web tests](../../upstream/EcologicalNetworksDynamics.jl/test/internals/inputs/test-foodwebs.jl)

## Structure in raw component recipes

**Accepted 4 December 2026 (`blueprint-child-overrides`).** Raw R constructors take their ecological data. An unlabelled matrix passed to `food_web(A)` can supply positional species names. Use both matrix axes to carry species identities with the feeding links. Use `model_spec(species(labels), food_web(A))` to declare a shared species order. A labelled matrix is aligned by name on each axis and its species set must agree with the declaration. Share the whole specification when the list and the web belong together. [R regression tests](../../tests/testthat/test-blueprint-child-overrides.R)

In Julia, `Foodweb.Matrix(A)` can infer species, `Foodweb.Matrix(A, Species(2))` embeds a declaration and `Foodweb.Matrix(A, nothing)` requires species from elsewhere. The last two per-instance controls are outside the R v1 API. Matrix labels are data, so `blueprint_children(food_web(A))` reports an implied species component even when both axes are named. The same policy applies to raw traits, link parameters and nutrient data. Their existing inference rules and separate declarations govern model assembly. Composite constructors such as `nutrient_intake(nodes = ...)` retain their documented child fields. [Julia food-web constructors](../../upstream/EcologicalNetworksDynamics.jl/src/components/foodweb.jl) · [Julia efficiency constructors](../../upstream/EcologicalNetworksDynamics.jl/src/components/efficiency.jl) · [R API](../design/r-api-proposal.md#inspecting-and-revising-a-model)

## Proposed implementation

The [implementation architecture](../design/implementation-architecture.md) proposes S3 value objects for model composition, one numerical plan per runnable model, a testable derivative function, and a deSolve adapter with run-local event state. It includes a worked comparison against the Julia grazer–alga trajectory and the tests needed before enabling extinction handling.

### Compiled derivative kernels

**Design agreed in the 4 December 2026 implementation brief.** One install-time C++ library supplies three single-threaded kernels behind the deSolve derivative and its method-specific extinction roots. Automatic selection uses grouped feeding for bioenergetic models. Fixed logistic–linear models use dense storage at original richness ≥ 128 and occupancy ≥ 0.20 of the assembled signed interaction matrix. Other native-capable cases use sparse storage. Active custom R layer functions use the existing R equations. LSODAR remains the default integrator, with RADAU available. R owns interventions, solver restarts, steady-state checks and solution construction. [Kernel selection](compiled-backend.md#kernel-selection) · [Downward crossing rule](#accepted-decision-on-extinction-timing)

The proposed `backend` arguments and `backend_info()` accessor follow the brief's suggested public interface. Release criteria include evidence for each eligible forced kernel, installed solver callbacks and first-run and reuse timings. [Compiled backend plan](compiled-backend.md)

## Reading the porting map

The [porting map](porting-map.tsv) gives the implementation order, prerequisites, acceptance criteria and test paths. For an R-specific choice, its Julia columns identify the reference behaviour and its R criterion states the intended difference. The [contributor workflow](../../CONTRIBUTING.md#choosing-and-handing-off-work) describes how to select, verify and hand off a task.

The [public API coverage audit](public-api-coverage.md) connects exact upstream names to task IDs, records how the R interface differs and gives reference outcomes for every combination of growth, feeding, temperature and full layer subsets in the fixture.

The first assignment builds a [named two-species food web](first-task.md) through both composition forms. The [second assignment](default-laws.md) resolves its default growth and feeding laws. Run `Rscript dev/porting/next-task.R` to find the current assignment.

### Signed linear coefficients outside the double range

**Accepted 5 December 2026 (`backend-linear-coefficient-range`).** When the signed logistic–linear equation requires a coefficient outside the finite double range, automatic selection uses the R equations. Each public build or simulation that selects this fallback emits one console message naming the R backend and the reason. A solution and its built model retain the reason in `backend_info()`. An explicit `"sparse"` or `"dense"` request raises `end_input_error` before integration and points the caller to `"auto"`. Both kernels remain eligible when the assembled coefficients fit, including when an intermediate ratio overflows.

A single producer with unit self-crowding, growth rate 2 and initial biomass equal to its carrying capacity of `1e-309` gives a zero derivative in R. Its signed diagonal would be `-2 / 1e-309`. With extinction disabled, LSODAR and RADAU should both preserve the initial biomass at times 0 and 1. [Regression tests](../../tests/testthat/test-backends.R)

## Host-specific mycorrhizal fungi

**Accepted 6 December 2026.** The baseline mycorrhizal model extends explicit nutrient-limited growth. Each fungus associates with exactly one plant species. A plant can host any number of fungi, and each fungus can improve its host's affinity for any subset of the nutrients the plant uses. The host meets fungal demand up to a single supply cap proportional to its biomass. When combined demand exceeds the cap, each partner receives the same fraction of its request.

Host selectivity is an optional variant. The host discounts each partner's request according to its contribution to relieving the plant's current nutrient limitation, then applies the same supply cap. Zero selectivity recovers the baseline transfers.

**API choice, 6 December 2026.** `mycorrhizal_intake()` occupies the producer-growth slot and accepts four mappings. `hosts` assigns each fungus to one food-web producer and `stocks` assigns each environmental stock to one nutrient class. `root_access` and `fungal_access` accept shared or individual stock profiles, sparse tables or matrices. An omitted access pair has coefficient zero. Named membership vectors and two-column tables express the same relationships. Each stock has its own supply, turnover and initial abundance. Each plant combines sources of the same required class before applying limitation. A fungal withdrawal goes directly to its sole host and debits its source stock once. Both payment variants use these mappings. [API and worked example](../design/mycorrhizal-intake.md) · [Implementation and numerical checks](mycorrhizal-intake.md)

**Backend scope, 6 December 2026.** Baseline and selective mycorrhizal simulations require a compiled backend, including communities with consumers. The implementation plan retains the R equations as a reference and extends the package's single-threaded Eigen/deSolve path. The proposed access and feeding choices come from local measurements. Final crossover rules depend on installed-package and cross-platform timings. [Study](../benchmarks/mycorrhizal/README.md) · [Backend plan](mycorrhizal-intake.md#native-plan-and-access-layouts)

The installed Windows, Linux and macOS measurements supported retaining the local selection rules. Small systems use packed routes, repeated access profiles can share storage, and other systems switch from sparse to dense at 19% occupancy. Consumer feeding is selected independently. The per-seed intervals leave open whether the automatic choice is within 5% of the fastest native alternative on every workload. [Cutoffs and locally tested sizes](../benchmarks/mycorrhizal/README.md#installed-package-on-macos) · [Release measurements](../benchmarks/mycorrhizal/README.md#hosted-release-checks-on-6-december-2026)

## Decisions still open

The [porting map](porting-map.tsv) tracks any new questions under `needs-decision`. Record each accepted decision here with its effect on results and its regression test.
