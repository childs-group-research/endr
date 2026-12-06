# Proposed R API for EcologicalNetworksDynamics

Build a model in two steps. First, describe the ecology with reusable component functions. Then call `build_model()` to resolve defaults, align species and nutrients, and calculate the parameters. The result can be inspected and used in any number of simulations. A simulation takes initial conditions, observation times, and an R solver separately.

This proposal targets the supplied Julia source tree, which declares version **0.3.2**. The examples are proposed R calls. The [upstream audit](../porting/upstream-audit.md) identifies the evidence and the cases where the guide and source differ. The complete signatures for the ecological components, layers, and simulation outputs are in the [component reference](component-reference.md), [interaction-layer reference](interaction-layers.md), and [simulation and analysis reference](simulation-and-analysis.md).

The proposed `mycorrhizal_intake()` extension groups environmental stocks by nutrient and gives each fungus a single producer host. Its design includes equivalent recipes using named profiles and tables. [Mycorrhizal intake](mycorrhizal-intake.md)

## The same model using pipes or addition

A grazer eats algae. Here the grazer has a background mortality of 0.02 and the producer has none. Giving rates and initial biomasses names lets the caller enter the two species in either order.

```r
feeding <- data.frame(consumer = "grazer", resource = "alga")
deaths <- c(alga = 0, grazer = 0.02)

spec <- default_model() |>
  food_web(feeding) |>
  mortality(deaths)

same_spec <- default_model() +
  food_web(feeding) +
  mortality(deaths)

m <- build_model(spec)
m$trophic$matrix["grazer", "alga"]       # TRUE
m$mortality["grazer"]                    # 0.02

out <- simulate_model(m, initial = c(alga = 1, grazer = 0.1),
                      times = seq(0, 100, by = 1))
plot(out)
head(as.data.frame(out))
```

`default_model(food_web(feeding), mortality(deaths))` makes the same specification. For programmatic use, an existing component or a sum can be passed to the pipe verb directly, as in `default_model() |> add_components(food_web(feeding), mortality(deaths))`. The native pipe supplies the object as the first argument. This design requires R 4.1 or later. [R pipe documentation](https://stat.ethz.ch/R-manual/R-devel/library/base/html/pipeOp.html)

Temperature illustrates the value of delaying resolution. In the following example the base specification still uses the ordinary bioenergetic model. Adding temperature on a branch selects classic feeding and temperature-scaled rates. The base or either branch can be built first.

```r
base <- default_model(food_web(feeding))
warm <- base + temperature(298.15)
high_k <- base + carrying_capacity(2)

has_component(build_model(base), "bioenergetic_response")  # TRUE
has_component(build_model(warm), "classic_response")       # TRUE
build_model(high_k)$carrying_capacity["alga"]              # 2
```

## Objects and construction

The [implementation architecture](implementation-architecture.md) describes how these objects store parameters, resolve dependencies, evaluate the equations and hand a run to an R solver.

| Object | Created by | What the caller holds |
|---|---|---|
| `end_blueprint` | A component constructor such as `food_web()` or `classic_response()` | One recipe for a concrete component. It may contain recipes for its children. |
| `end_bundle` | Blueprint addition, or `nontrophic_layers()` | An ordered, reusable sequence of blueprints. |
| `end_spec` | `model_spec()` or `default_model()` | User-supplied recipes, policy for choosing defaults, and exclusions. Partial specifications are valid. |
| `end_model` | `build_model()` | Realized components, named parameters, graph, and their provenance. A partial model can answer the queries supported by its components. |
| `end_solution`, `end_topology` | `simulate_model()`, `get_topology()` | A simulation result or a network snapshot. Both retain stable node identities. |

These are S3 value objects. Creating a branch, resolving a model, simulating it, or editing a value returned by an accessor leaves every previously created object usable with its original values. Inputs are ordinary evaluated R values. Data frames use literal column names and character labels. R functions supplied for layer effects or events should be deterministic given their arguments and any captured constants.

```r
model_spec(...)
default_model(..., without = character())
add_components(spec, ...)
replace_component(spec, blueprint)
build_model(spec, seed = NULL)
model_recipe(model, freeze_random = TRUE)
check_model(model, for_simulation = TRUE)
```

- **Start.** Both spec constructors accept zero or more unnamed blueprints or bundles. `model_spec()` uses only the supplied recipes, their embedded children, and their implications. `default_model()` also installs the defaults below. An empty default spec is a legal starting point for a pipe. Its build requires a supplied or inferable food web.
- **Add.** `add_components()` appends the flattened terms to a spec and returns an `end_spec`. Zero additional arguments returns an equivalent spec. `blueprint + blueprint`, `bundle + blueprint`, `blueprint + bundle`, and `bundle + bundle` return flattened bundles. `spec + blueprint` and `spec + bundle` return specs with the left-hand policy. Only binary addition with those operand types is defined. Parenthesize a sum before piping it into a build, as in `(model_spec() + web) |> build_model()`. In particular, two specs might prescribe different defaults, so combining them is an input error. Reuse a bundle to share their common components.
- **Pipe.** Every constructor that normally returns one blueprint has a second public call form, `constructor(spec, <ordinary arguments>)`. It is exactly `add_components(spec, constructor(<ordinary arguments>))`. Dispatch consumes a leading unnamed `end_spec` before matching the remaining arguments, so `spec |> temperature(kelvin = 290)` works as written. All other calls use the standalone signature. A blueprint passed in a child argument still means that child. Consequently `spec |> classic_response(hill_exponent = 1)` works, as does `classic_response(hill_exponent = hill_exponent(1))`. A pipe that starts with a single standalone blueprint can opt into defaults with `food_web(feeding) |> default_model()`. Recipe helpers such as `allometry()`, bundle constructors, and the two immediate adjacency generators retain their ordinary signatures.
- **Replace.** `replace_component()` returns a spec with one explicitly supplied root exchanged in place. It matches by concrete component ID, or by the shared slot for alternate response or growth laws. Flattened bundle members are roots. Zero or multiple matching roots is an error identifying the candidates. Replace a composite root to change one of its owned children. To override a value chosen by the default resolver, simply add a blueprint for that value. Ordinary addition never silently replaces a conflicting user recipe.
- **Build and branch.** `build_model()` takes one spec. It validates all declared components and expands them together. A build can succeed without the four simulation components. `model_recipe()` returns its originating spec, retaining explicit choices and exclusions. By default, sampled food webs and layer topologies in that spec become their realized, labelled matrices, including topologies inside a composite. This makes a parameter sweep on an identical web possible. `freeze_random = FALSE` returns the original random requests.
- **Check readiness.** `check_model()` takes a built model, returns it invisibly on success, and raises a typed condition on failure. With `for_simulation = FALSE` it checks structural consistency. With `TRUE` it also requires a food web with at least one species, one producer growth law, one functional response, metabolism, mortality, and the applicable numerical domains in the component reference. `simulate_model()` performs this check. Missing dependencies of a component that *was* requested are always build errors.
- **Randomness.** Adding and printing components consume no random draws. A build samples the food web first, then random layer topologies in competition, facilitation, interference, refuge order. A single integer seed scopes the build to a temporary R RNG state and restores the caller's state on success or error. `NULL` uses the caller's stream and advances it for any draws. A seed reproduces a build with the same inputs, R RNG kind and package version. A built model is the artifact to reuse when comparing solvers.

## How components resolve

One slot holds each concrete component. Producer growth has two alternative providers (logistic and nutrient intake). Functional response has three (bioenergetic, classic, and linear). Each of the four non-trophic layers occupies its own slot. Component IDs use their constructor names, including `food_web`, `nutrient_nodes`, and `refuge_layer`. Layer subcomponents have IDs such as `refuge_topology`. Family IDs for alternative providers are `producer_growth`, `functional_response`, and, for the set of complete interaction layers, `nontrophic_layer`.

| Source of a component | Build rule | Example |
|---|---|---|
| Explicit root or embedded child | Collect all roots and children. Equivalent recipes for the same component coalesce. Different recipes for the same slot raise an error naming both paths. | `classic_response(hill_exponent = 1)` and a separate `hill_exponent(2)` conflict. |
| Required dependency | A component must exist. Its value is supplied elsewhere unless the component embeds or implies it, or a default rule supplies it. | A scalar `efficiency(0.5)` needs a food web to identify its links. |
| Implied dependency | Infer missing structure from the data. An explicit structure has priority and all data must fit it. | A food web can imply species. A labelled efficiency matrix can imply its web and species. |
| Resolver-created parent | Install only when that family is missing. Fill each missing child with its context-specific default. | `default_model(web, hill_exponent(1))` builds its default response using 1. |
| On-demand default dependency | With the default policy, supply the body-mass or metabolic-class recipe only when something needs it. | A mass-based rate can cause `body_mass(z = 10)` to be added. |

For a composite the caller expressly added, omitted child arguments take **that constructor's documented defaults**. An explicit `NULL` leaves the child for another component to supply. For example, `default_model(web, classic_response(hill_exponent = NULL), hill_exponent(1))` succeeds. `default_model(web, classic_response(), hill_exponent(1))` conflicts with the embedded value of 2. This protects the meaning of a reusable response recipe. Only the resolver-created parent has the fill-missing behaviour. [Julia composition framework](../../upstream/EcologicalNetworksDynamics.jl/src/Framework/add.jl) · [Response constructors](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl)

Equivalent recipes have the same component, variant, and typed arguments after input normalization. For example, `1L` and `1` in a real-valued rate are equivalent. Named parameter maps and fully labelled matrices are compared after alignment. For example, `mortality(c(a = 1, b = 2))` and `mortality(c(b = 2, a = 1))` coalesce. Positions matter for unlabelled data and for explicit node-order declarations. Two different parameterizations, such as a scalar and a vector, remain distinct even when they give the same value in one web. Equality for a user-supplied function uses R's `identical()`, including its environment. Distinct compatible IDs can coexist even if a particular growth law or response does not consume their values. `components()` shows what was installed.

Resolve explicit structure before evaluating implications, irrespective of the order of additions. The following rules fix the order of labels to use with positional data.

1. An explicit `species()` declaration fixes species order and can include isolates. Otherwise use names from the web, taking matrix row order or first encounter in an edge input (consumer then resource in each row). Integer endpoints without another source of names imply `s1` through `sN` for the largest endpoint `N`, retaining gaps.
2. For an unlabelled web, or without a web, complete named species data can supply the order. Where only lengths are available, generate positional names. For nutrients, take an explicit node declaration first, then a labelled producer-by-nutrient matrix or edge table, then complete named nutrient data, then a count. Check all positional dimensions and align other named data to the chosen labels.
3. When two inferences in the same priority class supply the same labels in different orders, use the first declaration in flattened input order, visiting composite children in their documented signature order. Compare other labelled values by name. This tie-break matters when the caller also supplies positional data. An explicit index removes that dependence on declaration order.
4. Without an explicit structure, incompatible inferred node sets, dimensions, or web masks are ambiguous and require an explicit provider. With one, each recipe is checked against it. A specified web may contain more links or isolates than a measurement table. No input silently extends a declared index. The [component reference](component-reference.md) specifies which variants can infer structure.

The [accepted exclusion policy](../porting/decisions.md#persistent-exclusions-for-automatic-providers) persists through additions and recipe replay. `without` accepts an exact character vector of component or family IDs. It suppresses automatic provision of the selected IDs, including implied providers, default children and on-demand defaults. Excluding a family suppresses its default choice. Excluding the concrete choice also suppresses that choice. It never causes a switch to a different ecological law. An explicitly declared or embedded provider is still permitted under the R policy, so a partial recipe can be completed on a later addition. If a required child is excluded with no alternative provider, the build identifies the unmet dependency. For example, excluding `"producer_growth"` yields an inspectable partial model, while excluding `"growth_rate"` alone with default logistic growth leaves an unmet requirement.

## Defaults by ecological context

The resolver applies the table to missing slots after collecting user recipes and their children. A nutrient signal is any of nodes, turnover, supply, concentration, or half-saturation in the nutrient compartment. A layer signal requires a **complete layer blueprint**. Temperature is in kelvin. [Julia default resolver](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl) · [Upstream default-model tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/05-default_model.jl)

| Inputs present | Producer growth | Functional response | Metabolism |
|---|---|---|---|
| Food web alone | Logistic, Miele growth rate, carrying capacity 1 | Bioenergetic | Miele |
| Food web and temperature | Logistic, Binzer growth rate and carrying capacity | Classic, Binzer attack rate and handling time | Binzer |
| Food web and any complete non-trophic layer | Ordinary logistic | Classic, Miele attack rate and handling time | Miele |
| Food web, layer and temperature | Temperature-scaled logistic | Classic, Binzer attack rate and handling time | Binzer |
| Food web and nutrient inputs | Nutrient intake, Miele growth rate | Bioenergetic | Miele |
| Food web, nutrient inputs and temperature | Nutrient intake, Binzer growth rate | Classic, Binzer attack rate and handling time | Binzer |

- All rows default to background mortality 0. Body-mass scaling uses a trophic ratio of 10 and the default metabolic class assigns producers their own class and consumers the invertebrate class. These two recipes are on-demand dependencies.
- Default logistic growth uses producer competition of 1 on the producer diagonal and 0 elsewhere. Nutrient intake supplies one nutrient per producer when no node counts or labels are inferable, turnover 0.25, supply 4, concentration 0.5, and half-saturation 0.15. Each producer is structurally connected to every nutrient.
- Bioenergetic and classic feeding use homogeneous consumer preferences, Miele efficiencies, Hill exponent 2, and intraspecific interference 0. Bioenergetic feeding also uses Miele maximum consumption and half-saturation density 0.5. Passing individual components overrides the resolver's choices.
- A complete layer conflicts with linear or bioenergetic feeding and with nutrient intake. Explicit temperature combined with linear or bioenergetic feeding is rejected under the default policy, as in Julia's default-model guard. In a manual spec temperature can coexist with either for a separately chosen temperature-scaled rate. With no layer, both growth laws support any one of the three responses subject to those temperature rules.
- The table changes recipes that the resolver supplies. In particular, `default_model(web, temperature(290), classic_response())` explicitly requests the classic constructor's ordinary attack and handling recipes. Omitting the explicit response lets the resolver choose the Binzer rates. Explicitly adding raw rates also fixes them at the values supplied.

To choose all four simulation components yourself, start with a manual spec. The following version makes every non-embedded dependency explicit. Removing `metabolism()` yields a model that still supports graph queries and reports the missing rate before simulation.

```r
feeding_law <- bioenergetic_response(hill_exponent = 1)
growth_law <- logistic_growth(growth_rate = 1, carrying_capacity = 2)

manual <- model_spec() + food_web(feeding) +
  body_mass(z = 10) + metabolic_class("all_invertebrates") +
  feeding_law + growth_law + metabolism("miele2019") + mortality(0)
m_manual <- build_model(manual)
check_model(m_manual)
```

## Building on endr

In v1, component registration, dependency hooks, default selection and model property registration are internal to endr. Package authors can compose the built-in recipes, supply a function to a supported layer, and define their own analyses using the public accessors. For example, a package can export `producer_traits <- function(r, K) growth_rate(r) + carrying_capacity(K)`. With endr's constructors imported, `default_model(web) + producer_traits(0.5, 2)` uses that package's parameter choices. [Decision and Julia comparison](../porting/decisions.md#third-party-registration-in-v1)

## Inspecting and revising a model

```r
components(x)
has_component(x, id)
component_catalog(id = NULL)
blueprint_children(blueprint)
property_names(model)
model_property(model, name)
```

- `components(x)` returns a data frame with character columns `id`, `family`, `variant`, `origin`, and `path`. A blueprint, bundle, or spec has one row per declared root or embedded child. A model has one row per provider path. The origin is `"explicit"`, `"embedded"`, `"implied"`, `"default"`, or `"hook"`. An automatically constructed parent and the children it automatically fills use `"default"`. A dependency added on demand uses `"hook"`. Paths identify roots by one-based input position and children by exact argument name. Equivalent declarations retain all paths to their one realized ID.
- `has_component(x, id)` tests an exact concrete or family ID and returns one logical. On a spec it reports declarations, on a model it reports resolved components. Family is the corresponding response, growth or layer family where applicable and the concrete ID otherwise.
- `component_catalog(id = NULL)` describes available constructors. It returns one row per concrete ID and variant with columns `id`, `family`, `variant`, `requires`, `can_imply`, `can_embed`, and `conflicts`. The last four are list-columns of character IDs. Requirements include variant-specific expansion prerequisites. `id` optionally filters by exact component or family. Unknown IDs are errors. [Core variant names](component-reference.md#exact-recipe-variants-for-inspection) · [Layer constructors](interaction-layers.md#constructors)
- `blueprint_children(blueprint)` inspects a single recipe before build. It returns one row per child field, in constructor order, with character columns `field`, `component` and `relation` and a list-column `blueprint`. The relation is `"absent"`, `"embedded"` or `"implied"`. Only an embedded field contains a concrete blueprint. A recipe with no child fields returns zero rows with the same columns. For example, `classic_response()` delegates its body mass and embeds its handling time, while a matrix `food_web()` implies species. Raw declarations infer structure from their data. To carry species identities with a feeding matrix, label both axes. To set the order across components, use a separate `species()` declaration. Individual raw constructors take no child override. [Accepted v1 rule](../porting/decisions.md#structure-in-raw-component-recipes)

For `nutrient_intake()`, the `nodes` field is implied when its one-nutrient-per-producer fallback applies. When an embedded supply vector already establishes the nutrient index, the parent’s `nodes` field is absent and the supply recipe shows the implication. Passing `nodes = NULL` also leaves the field absent. Passing `nodes = nutrient_nodes(2)` embeds that recipe. Julia v0.3.2 embeds its default per-producer blueprint when the constructor has no nutrient data to establish an index. R resolves its fallback at build time. [Julia nutrient intake constructor](../../upstream/EcologicalNetworksDynamics.jl/src/components/producer_growth.jl) · [R inspection tests](../../tests/testthat/test-blueprint-introspection.R)

`property_names()` returns the sorted character paths which the built model can supply. `model_property(m, "trophic.matrix")` and `m$trophic$matrix` return the same value. Paths use exact names, and `$` does no partial matching. A namespace such as `m$trophic` is a named list of its available children. Missing data reports the component needed. Readers can use ordinary R subsetting on the returned vectors and matrices.

| Property path or group | Returned value |
|---|---|
| `species.names`, `species.number`, `species.index` and their `nutrients.*` equivalents | Character vector in compartment order, integer length, and named integer vector mapping each label to its position. Use `names[i]` for the inverse lookup. |
| `trophic.matrix`, `trophic.n_links`, `trophic.levels`, `trophic.herbivory_matrix`, `trophic.carnivory_matrix` | Labelled sparse logical feeding matrix, count, named numeric trophic levels, and the two edge masks distinguished by the resource's role. |
| `producers`, `consumers`, `prey`, `tops` | Each has `mask`, `number`, `indices`, `sparse_index`, `dense_index`. These are a species-named logical vector, count, original indices, named original indices and named positions within the group. `producers.matrix` is the mask of all potential producer pairs. |
| Species traits and rates | Use the concrete ID directly, e.g. `body_mass`, `growth_rate`, `metabolic_class`, `temperature`, `efficiency`, `attack_rate`. Species traits and rates are named length-S vectors, with zeros outside a restricted role for numeric vectors. Graph values are scalars. Feeding coefficients are labelled S × S sparse numeric matrices. Use `consumers.preferences` for the preference matrix and `producers.competition.matrix` and `.mask` for realized producer competition coefficients and structural support. |
| Nutrient parameters | `nutrients.turnover`, `.supply`, `.concentration`, `.half_saturation` are named vectors or producer-by-nutrient matrices. |
| Interaction layers | For each layer name, `<layer>.potential_links.matrix` and `.number` expose eligibility. `<layer>.links.matrix` and `.number` expose realized topology. `<layer>.intensity` and, where defined, `<layer>.functional_form` return the scalar and the R effect function. |
| Whole topology and survival | `get_topology(m)` returns the typed graph. `get_topology(out, date = t)` and `live_nodes()` answer survival queries. The original species order is retained. |

Julia's short property aliases (for example `A`, `r`, `K`, `M`, and `x`) map to their long paths above. R exports one set of property names. A model's `$` accessors are read-only. To change some entries, edit a **copy** of the named data, supply it as a component in the recipe, and rebuild. This also recalculates any derived values that depend on the change.

```r
observed_mass <- m$body_mass
observed_mass["grazer"] <- 8
measured <- build_model(model_recipe(m) + body_mass(observed_mass))
```

Here mass originally came from an automatic dependency. If the recipe already declared an explicit root for mass, use `replace_component(model_recipe(m), body_mass(observed_mass))`. The same pattern works for temperature, so a temperature sweep can hold the network fixed and recompute temperature-dependent rates for each treatment.

## Diagnostics

All package errors inherit from `end_error`, `error`, and `condition`. Each carries `message` and `call`. Contextual errors also include applicable component `id` and recipe `path`. A failed operation never publishes a partly built model.

| Condition | Raised when |
|---|---|
| `end_input_error` | A call has an unknown argument, invalid recipe, unknown ID, wrong shape, invalid label, out-of-range value, or ineligible edge. Where applicable report the offending label or coordinate and the expected dimension or domain. |
| `end_component_conflict` | Two incompatible recipes supply a slot, two laws are mutually exclusive, or the supplied combination violates a model policy. Include both IDs and both paths. |
| `end_missing_component` | A build or a model property requires a missing provider. Include the missing ID and the requesting component or property. |
| `end_incomplete_model` | A structurally valid model is missing simulation requirements. Include all missing simulation slots in `missing`. A present parameter outside its solution-specific domain is an `end_input_error`. |
| `end_generation_error` | A random web cannot satisfy its constraints within the specified attempt limit. Include the generator, target, tolerance and attempts. |
| `end_solver_error` | The chosen R solver fails or produces an invalid trajectory. Include engine, method and the last valid time when available. |

Constructors can reject bad arguments or intrinsically invalid inputs immediately. Cross-component conflicts, names, masks, and implications are checked against the assembled spec at build time. Default selection, randomized topology, and simulation readiness can therefore be inspected and tested independently. The [upstream audit](../porting/upstream-audit.md) gives concrete examples and reference results for a future implementation.
