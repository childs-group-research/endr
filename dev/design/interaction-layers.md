# Non-trophic interaction layers

This reference specifies the proposed R interface for competition for space, facilitation, predator interference, and refuge provisioning. Each layer attaches to the same species and the same food web. An arrow runs **from the species exerting the effect to the species receiving it**. For example, a refuge arrow from eelgrass to a snail modifies attacks on the snail by its predators. [Julia guide to advanced models](../../upstream/EcologicalNetworksDynamics.jl/docs/src/man/advanced-models.md) · [Layer effects in the supplied source](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/effect_nti.jl)

## Which links are possible?

Eligibility is determined by the food web at build time. A producer consumes no species, a consumer consumes at least one species, and a prey species has at least one consumer. A species can be both a consumer and prey. Every non-trophic layer excludes self-links.

| Layer | Actor → recipient | Default symmetry for random draws | Quantity affected |
|---|---|---|---|
| `competition` | Producer → a different producer | Symmetric | Recipient's net production before predation losses and natural mortality |
| `facilitation` | Any species → a different producer | Directed | Recipient's intrinsic producer growth rate |
| `interference` | Consumer → a different consumer with at least one prey species in common | Symmetric | Denominator of the recipient consumer's classic functional response |
| `refuge` | Producer → a different species that is prey | Directed | Attack rate on the recipient for each of its predators |

The competition layer acts alongside the producer competition coefficients inside logistic growth. The interference layer represents interactions between distinct predators. Intraspecific interference remains a separate component of the functional response. [Eligibility rules](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/nontrophic_interactions.jl) · [Logistic growth](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/producer_growth.jl) · [Functional response](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/functional_response.jl)

## Constructors

The four public constructors correspond to Julia's `Competition.Layer`, `Facilitation.Layer`, `Interference.Layer`, and `Refuge.Layer`. Each standalone call produces an unbuilt component. With a leading model specification it appends that blueprint and returns the new specification. In these R signatures, the empty `...` before named options makes those options keyword-only. Unexpected or abbreviated names are errors.

```r
competition_layer(topology, ..., n_links = NULL, connectance = NULL,
                  symmetric = NULL, intensity = 1, functional_form = "default")
facilitation_layer(topology, ..., n_links = NULL, connectance = NULL,
                   symmetric = NULL, intensity = 1, functional_form = "default")
interference_layer(topology, ..., n_links = NULL, connectance = NULL,
                   symmetric = NULL, intensity = 1)
refuge_layer(topology, ..., n_links = NULL, connectance = NULL,
             symmetric = NULL, intensity = 1, functional_form = "default")

layer_topology(layer, topology, ..., n_links = NULL, connectance = NULL,
               symmetric = NULL)
layer_intensity(layer, value)
layer_functional_form(layer, value = "default")
nontrophic_layers(...)
```

- **Topology.** Supply exactly one of an explicit topology, a link count, or a connectance. The `topology` argument may be omitted when supplying either random option. A full layer also accepts a `layer_topology()` blueprint for the same layer, or an explicit `topology = NULL` to require an independently supplied topology. A bare `competition_layer()`, for example, reports a missing topology choice. A standalone `layer_topology()` requires data or a random specification.
- **Explicit links.** Supply a logical or binary numeric species-by-species matrix (base or sparse), a named list such as `list(eelgrass = "snail")`, or a data frame with `from` and `to` columns. A matrix row is the actor and a column the recipient. A fully labelled matrix is reordered along both axes to the model species order. An unlabelled matrix uses that order. Reject partially labelled axes, non-binary entries, missing values, incorrect dimensions, duplicate identifiers on an axis, unknown nodes, duplicate list/table edges, and edges outside the eligibility mask. Omitted list keys or table rows imply absent links. A zero matrix or empty edge table explicitly specifies a layer with no links. Node references follow the common model rules for species names and one-based indices.
- **Intensity.** A single finite number `>= 0` multiplies the summed biomass of the actors targeting each recipient. Each activated layer has its own intensity. A full layer accepts a scalar, a matching `layer_intensity()` blueprint, or `NULL` for an externally supplied intensity. The omitted argument embeds 1.
- **Functional form.** Supply `"default"`, a matching `layer_functional_form()` blueprint, or an R function callable as `f(x, dx)` returning one finite numeric value. The pair consists of the original ecological quantity and the intensity-weighted sum of incoming actor biomasses. Invalid return values identify the offending layer. A full layer accepts `NULL` to require its form separately. Interference has a fixed additive term and rejects any supplied functional form.
- **Separate components.** `layer` accepts one of the four exact strings in the table. `layer_topology()`, `layer_intensity()`, and `layer_functional_form()` correspond to the Julia subcomponents `.Topology`, `.Intensity`, and `.FunctionalForm`. They can be attached independently. For inspection and replacement their IDs use the layer name as prefix, e.g. `"competition_intensity"`. Activation requires the corresponding `*_layer()`. If a layer embeds an intensity and a separate component supplies the same recipe, the two coalesce. Different recipes for the same intensity conflict. Use `intensity = NULL` on the layer to supply that child separately.
- **Batch construction.** `nontrophic_layers(...)` returns a component bundle. Every argument is either a full layer blueprint, or an exact layer name paired with a named list of arguments for that layer's constructor. A named blueprint must match its name. Duplicate layers and unknown settings are errors. An empty call returns an empty bundle. The trophic layer is supplied by `food_web()`. This single helper covers Julia's `NontrophicLayers`, `nontrophic_layers`, and, when used inside `add_components()`, `add_nontrophic_layers!`. Ordinary R lists and `do.call()` support programmatic construction.

In `component_catalog()` and `components()`, an activated layer has variant `"composite"`. A topology has variant `"matrix"`, `"edges"` (list or edge table), `"n_links"`, or `"connectance"`. Intensity uses `"scalar"` and the functional form uses `"default"` or `"function"`. Layer subcomponents use their concrete ID as their family.

Each completed layer depends on body mass and metabolic class as well as its own subcomponents. Its topology depends on the food web. The default model supplies body mass and metabolic class on demand. Supplying any full layer selects the classic response in the automatic recipe. All four layers conflict with an explicit bioenergetic response, linear response, or nutrient-intake growth. A topology or intensity alone supplies data and leaves the automatic response choice unchanged. These rules apply even to an enabled layer with zero links. Use `has_component(m, "nontrophic_layer")` to test for any activated layer. [Julia layer requirements](../../upstream/EcologicalNetworksDynamics.jl/src/components/nontrophic_layers/competition.jl) · [Response conflicts](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl) · [Growth conflicts](../../upstream/EcologicalNetworksDynamics.jl/src/components/producer_growth.jl) · [Default selection](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl)

## Random draws and effect functions

`n_links` is a finite, nonnegative whole scalar counting **directed** edges. `connectance` is a finite scalar in `[0, 1]` and expresses a fraction of eligible links. `symmetric = NULL` takes the default in the table. An explicit logical scalar applies only to random draws. An explicit, biologically valid asymmetric competition matrix is accepted as supplied. [Julia topology tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/data_components/nontrophic_layers/competition.jl)

For a directed draw with `D` eligible directed edges, sample the requested count without replacement, or take `round(connectance * D)` edges. Reverse links may both occur. For a symmetric draw, first collect the `P` unordered pairs for which **both** directions are eligible. Sample `n_links / 2` or `round(connectance * P)` pairs without replacement, and include both arrows of each selected pair. R's ties-to-even rounding applies in both cases. Reject an odd symmetric count or a count larger than capacity. An empty eligible pool yields zero links for any valid connectance and errors for a positive count.

If a facilitation or refuge mask contains a one-way pair, a symmetric draw currently reports the [open decision](../porting/decisions.md#decisions-still-open). Directed draws use the full eligible mask. Julia's symmetric sampler assumes the eligible set is already reciprocal. It checks that the eligible edge count is even, keeps entries with the lower index first, then adds a reverse for every sampled entry. On an asymmetric eligible set this can fail or add an ineligible reverse. The proposed R rule would sample the subset of pairs eligible in both directions. For facilitation among two producers and a grazer there are four eligible arrows. Only the two arrows between producers could form a symmetric pair under this rule. [Julia link sampling](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/nontrophic_interactions.jl)

`build_model(spec, seed = ...)` samples the food web first and then the layers in competition, facilitation, interference and refuge order. Each topology is drawn once even if several equivalent declarations supply it. A seeded build restores the caller's random-number state after success or failure. Use `model_recipe(model)` to keep the realised links fixed when changing another parameter. Use `model_recipe(model, freeze_random = FALSE)` to draw the topologies again.

| Layer | Default action given original quantity `x` and incoming effect `dx` |
|---|---|
| Competition | `if (x < 0) x else max(0, x * (1 - dx))` |
| Facilitation | `x * (1 + dx)` |
| Interference | Add `dx` to the feeding denominator before multiplication by consumer body mass |
| Refuge | `x / (1 + dx)` |

For competition, `x` includes growth and feeding gains less metabolic losses. Predation losses and natural death are applied afterwards. Refuge acts on positive baseline attack rates and bypasses the transformation when its intensity or its link count is zero. A custom function can be a plain scalar R closure, such as `function(x, dx) x / (1 + sqrt(dx))` for refuge. [Default forms](../../upstream/EcologicalNetworksDynamics.jl/src/components/nontrophic_layers/main.jl) · [Order of effects](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/dudt.jl) · [Refuge transformation](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/effect_nti.jl)

A zero baseline attack stays zero, including on a declared feeding link and in a sparse matrix that explicitly stores the zero. With an active, nonempty refuge layer, the function receives each positive baseline attack rate and the pressure on its prey, including a pressure of zero for unprotected prey. The resulting rate enters both the feeding numerator and the shared handling denominator. [Julia example and R decision](../porting/decisions.md#custom-refuge-functions-and-zero-attack-rates)

## Queries and worked example

`potential_links(model, layer)` returns the eligibility mask once a food web exists. `layer_links(model, layer)` requires the corresponding topology and returns the realized mask. Both take a built model, accept the four canonical layer names, and return a species-labelled sparse logical matrix. Use `sum()` on either matrix for the directed count. A missing topology is a missing component error. A present topology with zero links returns an all-false matrix. The Julia counterparts are `model.<layer>.potential_links.matrix`, `model.<layer>.links.matrix`, and their `.number` properties. [Public layer properties and validation](../../upstream/EcologicalNetworksDynamics.jl/src/components/nontrophic_layers/competition/topology.jl)

```r
web <- food_web(data.frame(
  consumer = c("snail", "urchin", "urchin"),
  resource = c("kelp", "kelp", "eelgrass")
))

layers <- nontrophic_layers(
  competition = list(n_links = 2),
  facilitation = list(topology = data.frame(from = "snail", to = "kelp"),
                      intensity = 0.3),
  interference = list(connectance = 1),
  refuge = list(topology = list(eelgrass = "kelp"))
)

spec <- default_model(web) |> add_components(layers)
m <- build_model(spec, seed = 41)
sum(potential_links(m, "facilitation"))    # 6 possible directed links
sum(layer_links(m, "competition"))         # 2 arrows between the two producers
layer_links(m, "interference")["snail", "urchin"]  # TRUE, shared kelp resource
```

The same refuge can be assembled from independent components. Here the topology is reusable, the layer embeds its default functional form, and the explicit external intensity is used exactly once.

```r
providers <- layer_topology("refuge", list(eelgrass = "kelp"))
refuge <- refuge_layer(topology = providers, intensity = NULL) +
  layer_intensity("refuge", 0.25)
m_refuge <- build_model(default_model(web, refuge))
layer_links(m_refuge, "refuge")["eelgrass", "kelp"]  # TRUE
```
