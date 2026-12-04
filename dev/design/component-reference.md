# Core component reference for the R port

These are proposed public R calls. The ecological inputs and presets come from the supplied EcologicalNetworksDynamics.jl 0.3.2 source. The R interface represents Julia symbols with character strings, maps with named vectors or tables, and nested blueprints with ordinary function calls. The Julia-to-R mapping below covers the species compartment, trophic network, traits, rates, growth and feeding behaviours, and nutrient subsystem. [Upstream component guide](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/blob/9ee049a60d76cd62b7ebdaca43d29e2979253005/docs/src/man/components.md) · [Local component index](../../upstream/EcologicalNetworksDynamics.jl/src/components/main.jl)

Read the [interaction layer reference](interaction-layers.md) for competition, facilitation, interference and refuge, and the [simulation and analysis reference](simulation-and-analysis.md) for trajectories and network queries.

## Reading the signatures

In the standalone signatures below, every component call returns one reusable blueprint. Every such constructor also accepts an `end_spec` as its first unnamed argument and returns the augmented specification, as in `default_model() |> food_web(web) |> mortality(0)`. The [construction rules](r-api-proposal.md#objects-and-construction) define this second call form. An argument with no displayed default is required unless its entry supplies an alternative. A lowercase quoted string selects a preset by exact match. Other than the explicitly described character-valued inputs, parameter data are finite numeric values. Components accept whole-valued R numbers wherever an integer is required. Functions check malformed input at construction, then check dimensions, ecological roles and dependencies against the assembled specification at build time.

In a behaviour constructor, a slot accepts its corresponding blueprint or a single value accepted by that blueprint's constructor. A scalar, named vector or matrix can therefore be passed directly. Explicit `NULL` leaves that slot to a separate provider. An omitted slot embeds the displayed default, subject to the nutrient-node inference rule below. Independently specified equal recipes coalesce, while incompatible explicit recipes for the same component fail. For instance, `logistic_growth(carrying_capacity = NULL) + carrying_capacity(2)` is legal. In `default_model(fw, carrying_capacity(2))`, the resolver constructs the logistic parent around the supplied capacity. [Nested blueprint arguments](../../upstream/EcologicalNetworksDynamics.jl/src/components/args_to_fields.jl) · [Default resolver](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl)

### Coordinates and data shapes

Let **S** be the species count, **P** the producer count and **N** the nutrient count. A producer has no outgoing trophic links. A consumer has at least one. A prey species has at least one incoming trophic link. A top species has none. An isolated species therefore counts as both a producer and a top species. Producer order is the subsequence of species order selected by the producer mask. [Role tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/data_components/foodweb.jl)

| Shape in this reference | R representation and interpretation |
|---|---|
| Scalar | One unnamed number. For node or edge data, it fills every eligible coordinate. A length-one **named** vector is a map and designates its named node, even if the model has several nodes. |
| All species or all nutrients | Unnamed vector of exactly S or N values in model order, or a complete named vector in any order, aligned to node labels. A single unnamed value uses the scalar broadcast rule. |
| Producers or consumers | A scalar, an S-vector with zeros at ineligible positions, or a named map of eligible species. Maps may omit eligible species, which receive zero. A complete named S-vector follows the S-vector rule after alignment. A shorter unnamed vector never stands for an ordered subset. |
| Trophic edges | Scalar, S × S matrix, or edge table with columns `consumer`, `resource`, `value`. Only actual feeding links may carry values. Coordinates absent from a table have zero weight. In a matrix zero outside the web is structural. |
| Producer competition | Scalar, S × S matrix, or edge table with columns `producer`, `competitor`, `value`. Both endpoints must be producers. A row is the producer whose growth is affected, and the column is the species exerting competition. |
| Producer × nutrient | Scalar, P × N matrix, or complete table with columns `producer`, `nutrient`, `value`. Each producer–nutrient pair must appear once in a table. A numeric producer endpoint in a table is its one-based **species** index. The positional row of a matrix is its one-based **producer** index. |

Base matrices and sparse numeric or logical matrices from the R Matrix package are accepted for the corresponding numeric or binary shapes. Each matrix is either positional on both axes or fully labelled on both axes, with unique names covering the correct index sets. Labelled axes are rearranged independently into model order. Vectors must be fully named or unnamed. Endpoints in an input table must be unique as pairs, use exact labels or positive one-based whole-number indices, and use one reference type consistently within each axis. Trophic endpoints share one index space and use the same type on both axes. An input with NA, NaN, infinite values, partial names, duplicate keys or unknown references fails. For all edge tables the listed columns are required exactly once. Extra columns are ignored, so an ecological observations table can carry sampling metadata. Factor endpoint columns use their displayed labels. A character label such as `"2"` names a species, while the number 2 indexes the second species. Matrix dimensions and vector lengths never recycle. [Julia input conversion](../../upstream/EcologicalNetworksDynamics.jl/src/GraphDataInputs/convert.jl) · [Shape and template checks](../../upstream/EcologicalNetworksDynamics.jl/src/GraphDataInputs/check.jl)

**Resolved property values.** A graph-level numeric property is a double scalar. Node rates and body masses return ordinary named double vectors, including structural zeros at ineligible species, and metabolic classes return a named character vector. Trophic and producer-competition weights return species-labelled sparse numeric matrices from Matrix. Their masks are species-labelled sparse logical matrices. Nutrient supply and turnover return named double vectors in nutrient order. The two producer-by-nutrient properties return dense double matrices with producer row names and nutrient column names. Single-row and single-column results retain both dimensions. See the [model property paths](r-api-proposal.md#inspecting-and-revising-a-model).

A table row can deliberately record a zero on an allowed edge. For an implied food web its presence identifies a feeding link. For producers' competition it identifies an interaction in the competition mask. The scalar and diagonal/off-diagonal competition recipes use the nonzero entries of the expanded pattern as their structural mask. The R mapping derives the same edge set from a dense matrix and its sparse equivalent. In either representation it uses nonzero entries, including when a sparse matrix explicitly stores a zero. To preserve a zero-valued edge in a species-by-species weighted matrix, provide its topology independently where available, or give the explicit edge table. [Trophic inference from efficiencies](../../upstream/EcologicalNetworksDynamics.jl/src/components/efficiency.jl) · [Competition mask](../../upstream/EcologicalNetworksDynamics.jl/src/components/producers_competition.jl)

## Species and the trophic network

```r
species(x)
food_web(x, n_species = NULL, connectance = NULL, n_links = NULL,
         tol_connectance = NULL, tol_links = NULL, reject_cycles = FALSE,
         reject_if_disconnected = TRUE, max_iterations = 100000L)
niche_model(n_species, connectance = NULL, n_links = NULL)
cascade_model(n_species, connectance = NULL, n_links = NULL)
```

**Species → `species(x)`.** Supply an ordered character vector of nonempty unique labels, or a nonnegative count and obtain `s1`, `s2`, … in order. Species and nutrients share one label space. Explicit species declarations can include isolates. They take precedence over a species list inferred from an edge table. A square matrix must still cover the complete declared species set. [Species](../../upstream/EcologicalNetworksDynamics.jl/src/components/species.jl) · [Node-label uniqueness](../../upstream/EcologicalNetworksDynamics.jl/src/Topologies/checks.jl)

**Foodweb / TrophicLayer → `food_web(x)`.** Supply a square logical or 0/1 adjacency matrix, a table with columns `consumer` and `resource`, or a named list of resource character vectors keyed by consumer, such as `list(fox = "vole", vole = "grass", moss = character())`. Each pair `(i, j)` means species i eats species j. A diagonal entry denotes cannibalism. Raw webs may contain cycles, disconnected components or no links at all. With no explicit species declaration, a labelled matrix uses row order, an unlabelled matrix uses positional order, integer links imply `s1` through `s<max index>`, and named links imply labels in first-encounter order, visiting the consumer then its resource(s) for each row or list entry. Supply `species(...)` for additional isolates or for a zero-row edge table with an otherwise unknown index. An empty adjacency matrix with declared dimensions is unambiguous. [Food-web implementation](../../upstream/EcologicalNetworksDynamics.jl/src/components/foodweb.jl) · [User guide](../../upstream/EcologicalNetworksDynamics.jl/docs/src/man/foodwebs.md) · [Reference ordering](../../upstream/EcologicalNetworksDynamics.jl/src/GraphDataInputs/types.jl)

**Random web.** With `x = "niche"` or `"cascade"`, supply a positive species count S in `n_species`. Niche accepts exactly one of `connectance` (C) or `n_links` (L). Cascade accepts `connectance`. Connectance is L/S², counting diagonal positions in the denominator. Niche requires 0 ≤ C < 0.5 and a positive integer L for a link-count target. Cascade requires 0 ≤ C ≤ (S − 1)/(2S).

By default, `reject_if_disconnected = TRUE` requires the web to be connected when arrow direction is ignored. This requires a target of at least S − 1 links, equivalently C ≥ (S − 1)/S². With `reject_if_disconnected = FALSE`, smaller positive targets are admissible. For both generators, `connectance = 0` produces an S × S matrix with no feeding links when disconnected webs are allowed. A single species is connected even with zero links, so S = 1 also admits zero connectance under the default. [R decision and Julia comparison](../porting/decisions.md#zero-connectance-and-sparse-random-food-webs)

Setting `reject_cycles = TRUE` excludes directed cycles including self-links. Tolerance is absolute and inclusive. Its default is 0.1C or `round(0.1 * n_links)` in link-count mode. Only the tolerance for the chosen target is legal. It must be finite and nonnegative, and the link tolerance must be whole-valued. The rejection flags must be single logicals and the attempt limit a positive whole number. Exhausting the limit is a build error that reports the target, tolerance and attempted draws. Generator-only options supplied with raw data are errors. [Constrained constructors](../../upstream/EcologicalNetworksDynamics.jl/src/components/foodweb.jl) · [Acceptance criteria](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/foodwebs.jl)

The R blueprint draws its graph at `build_model(spec, seed = ...)`. In Julia the equivalent constructor draws immediately. For a single, unconstrained draw use `niche_model()` or `cascade_model()`. These return an S × S logical matrix in generated species order and use the current R random stream for sampling. Both accept either named target, including `n_links` for cascade. Here L sets the target connectance L/S². Both helpers return an all-false matrix at `connectance = 0`. Neither helper retries for the exact link count, cycles or connectivity. Use `food_web(niche_model(...))` to freeze one draw for reuse across specifications. Fixed seeds reproduce the R implementation's draws. [Exported generators](../../upstream/EcologicalNetworksDynamics.jl/src/EcologicalNetworksDynamics.jl) · [Single-draw implementations](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/structural_models.jl)

## Traits, rates and weights

Each table row gives the complete standalone signature. **Plain** is the value supplied by the relevant ordinary default parent or hook. A dash means the ordinary model does not use this component, or the table gives the context elsewhere. A declared preset is accepted only by the rows that list it. The short symbols in the Julia column help readers translate equations and examples.

| Julia | R signature | Raw shape, allowed variants and requirements | Plain |
|---|---|---|---|
| Species mass `BodyMass` (M) | `body_mass(x = NULL, z = NULL)` | Exactly one of raw all-species masses and a nonnegative scalar ratio z. Raw masses require species. z requires a food web and gives Mᵢ = z^(TLᵢ − 1). | `z = 10` when required |
| `MetabolicClass` | `metabolic_class(x)` | All-species character vector/map of `"producer"`, `"invertebrate"`, `"ectotherm"`. A producer must be classified as producer and every consumer must have a consumer class. Alternatively use `"all_invertebrates"` or `"all_ectotherms"` to classify consumers and infer producers. Requires food web. | `"all_invertebrates"` when required |
| `Temperature` (T) | `temperature(kelvin = 293.15)` | Graph scalar in kelvins. Supplying the component activates temperature-aware default selection. | Absent |
| `HillExponent` (h) | `hill_exponent(x)` | Graph scalar. h = 1 and h = 2 give the familiar type II and type III choices. | 2 |
| `GrowthRate` (r) | `growth_rate(x)` | Producers. Also `"miele2019"`, `"binzer2016"` or custom allometry in either form. | `"miele2019"` |
| `CarryingCapacity` (K) | `carrying_capacity(x)` | Producers. Also `"binzer2016"` or custom temperature allometry. | 1 |
| `Mortality` (d) | `mortality(x)` | All species. Also `"miele2019"` or custom non-temperature allometry. | 0 |
| `Metabolism` (x) | `metabolism(x)` | All species. Also `"miele2019"`, `"binzer2016"` or custom allometry in either form. | `"miele2019"` |
| `MaximumConsumption` (y) | `maximum_consumption(x)` | Consumers. Also `"miele2019"` or custom non-temperature allometry. | `"miele2019"` |
| `Efficiency` (e) | `efficiency(x, herbivorous = 0.45, carnivorous = 0.85)` | Trophic edges, values in [0, 1]. `x = "miele2019"` selects the two named coefficients by the resource's trophic role. Customizing those arguments is allowed only with this preset. | `"miele2019"` |
| `ConsumersPreferences` (w) | `consumers_preferences(x = "homogeneous")` | Trophic edges. Homogeneous assigns 1/(number of resources) to each feeding link within a consumer's row. User-specified weights are taken literally. | `"homogeneous"` |
| `ProducersCompetition` (αᵢⱼ) | `producers_competition(x = NULL, diagonal = NULL, off_diagonal = NULL)` | Producer competition. Supply numeric data in x or at least one pattern argument. In pattern mode the defaults for the other argument are diagonal 1, off-diagonal 0, applied only to producer pairs. In scalar-x mode *every* producer pair gets x. | `diagonal = 1` |
| `AttackRate` (aᵣ) | `attack_rate(x)` | Trophic edges. Also `"miele2019"`, `"binzer2016"` or custom temperature allometry. | Miele for standalone classic |
| `HandlingTime` (hₜ) | `handling_time(x)` | Trophic edges. Also `"miele2019"`, `"binzer2016"` or custom temperature allometry. | Miele for standalone classic |
| `HalfSaturationDensity` (B₀) | `half_saturation_density(x)` | Consumers. This is prey biomass at half-saturation and is distinct from a simulation's initial biomass. | 0.5 |
| `IntraspecificInterference` (c) | `intraspecific_interference(x)` | Consumers. A coefficient for interference within each consumer species. | 0 |
| `ConsumptionRate` (αᵢ) | `consumption_rate(x)` | Consumers. Linear response only. | 1 for linear |

Raw numeric inputs in this table must be nonnegative. Species-level raw `body_mass`, `metabolism` and `mortality` require only species. Every producer-, consumer- or link-restricted rate requires the food web, as does metabolic classification. An allometry object for a node or edge additionally requires body mass and metabolic class, and the temperature form requires temperature. The Miele attack and handling formulas require body mass and the food web. They do not use metabolic class. [Body mass](../../upstream/EcologicalNetworksDynamics.jl/src/components/body_mass.jl) · [Metabolic class](../../upstream/EcologicalNetworksDynamics.jl/src/components/metabolic_class.jl) · [Rate and weight tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/data_components)

**Structural inference.** Complete species vectors can supply a species count, and complete all-species maps can supply labels. A positional, role-restricted S-vector can supply S, while a named map limited to eligible roles needs a food web to identify its subset. A trophic edge matrix or table supplied to `efficiency`, `attack_rate`, `handling_time` or `consumers_preferences` can supply the food web when one is missing. For a matrix the implied links are its nonzero entries. For a table they are its recorded pairs. Such an inferred web also satisfies the food-web requirement of `default_model()`. An explicit web can contain links with zero values. A producer-competition matrix cannot imply feeding links. [Efficiency blueprints](../../upstream/EcologicalNetworksDynamics.jl/src/components/efficiency.jl) · [Growth-rate blueprints](../../upstream/EcologicalNetworksDynamics.jl/src/components/growth_rate.jl) · [Mortality blueprints](../../upstream/EcologicalNetworksDynamics.jl/src/components/mortality.jl)

**Trophic levels.** For exact compatibility with this snapshot, start with D equal to the negative row-normalized diet matrix, setting rows with no resources to zero. Replace each Dᵢᵢ with 1 − Dᵢᵢ. Multiply its inverse by the vector of ones, using the Moore–Penrose inverse for singular D. The diagonal instruction matters for cannibals. A one-species self-loop has D = [2] and therefore TL = 0.5 in this source. A chain in producer-to-apex species order gives 1, 2, 3 and, with z = 10, masses 1, 10, 100. [Trophic-level source](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/measures/structure.jl) · [Mass formula](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/foodwebs.jl)

## Exact recipe variants for inspection

`component_catalog()` and `components()` use the strings in this table. Each component ID in a grouped row has exactly the listed variants. Named numeric input selects `map`, including a one-entry named vector. An unnamed numeric scalar selects `scalar`. An unnamed vector of other lengths selects `vector` where permitted. A labelled or unlabelled matrix selects `matrix` in either base or sparse storage. Edge tables and accepted adjacency lists select `edges`. For metabolic classes, a class string is a one-entry `vector` unless it selects one of the two classification presets. A named class vector is a `map`. Raw input is evaluated in the appropriate coordinate space described above.

| Component IDs | Exact variant values |
|---|---|
| `species` | `count`, `names` |
| `food_web` | `matrix`, `edges`, `niche`, `cascade` |
| `body_mass` | `scalar`, `vector`, `map`, `z` |
| `metabolic_class` | `vector`, `map`, `all_invertebrates`, `all_ectotherms` |
| `temperature`, `hill_exponent` | `scalar` |
| `growth_rate`, `metabolism` | `scalar`, `vector`, `map`, `miele2019`, `binzer2016`, `allometry`, `temperature_allometry` |
| `carrying_capacity` | `scalar`, `vector`, `map`, `binzer2016`, `temperature_allometry` |
| `mortality`, `maximum_consumption` | `scalar`, `vector`, `map`, `miele2019`, `allometry` |
| `half_saturation_density`, `intraspecific_interference`, `consumption_rate` | `scalar`, `vector`, `map` |
| `efficiency` | `scalar`, `matrix`, `edges`, `miele2019` |
| `consumers_preferences` | `scalar`, `matrix`, `edges`, `homogeneous` |
| `producers_competition` | `scalar`, `matrix`, `edges`, `diagonal` |
| `attack_rate`, `handling_time` | `scalar`, `matrix`, `edges`, `miele2019`, `binzer2016`, `temperature_allometry` |
| `nutrient_nodes` | `count`, `names`, `per_producer` |
| `nutrient_supply`, `nutrient_turnover` | `scalar`, `vector`, `map` |
| `nutrient_concentration`, `nutrient_half_saturation` | `scalar`, `matrix`, `edges` |
| `classic_response`, `bioenergetic_response`, `linear_response`, `logistic_growth`, `nutrient_intake` | `composite` |

Named presets retain their own variant even if a custom recipe supplies the same coefficients. For custom coefficients, the presence of `activation_energy`, including an explicit zero, selects `temperature_allometry` and requires temperature. Omission or `NULL` selects `allometry`. Each permitted variant corresponds to the constructor documented for that component. The recipe helper `allometry()` and the immediate `niche_model()` and `cascade_model()` generators produce no component rows of their own.

## Custom allometry and named presets

```r
allometry(producer = NULL, invertebrate = NULL, ectotherm = NULL,
          activation_energy = NULL)

growth_rate(allometry(producer = c(a = 1, b = -0.25)))
growth_rate(allometry(producer = c(a = exp(-15.68), b = -0.25),
                      activation_energy = -0.84))
```

`allometry()` returns a recipe accepted as x by the rates identified above. It cannot be added as a model component. Supply a complete named numeric vector per required class with a (prefactor), b (source exponent) and, for edges, c (target exponent). An absent class is `NULL`. Match exactly the populated classes and coefficient names in the corresponding row below, even when the particular web lacks a class. Unknown classes, unused coefficients and omissions produce an error at construction of the consuming component. Coefficients and energy must be finite. The R contract uses one spelling per coefficient and per class. The Julia alias permutations all map to these four arguments. [Allometry vocabulary](../../upstream/EcologicalNetworksDynamics.jl/src/components/allometry_api.jl) · [Interpolation and template checks](../../upstream/EcologicalNetworksDynamics.jl/src/components/allometry.jl)

For nodes, the rate is aᵢ Mᵢ^bᵢ. For feeding links it is aᵢ Mᵢ^bᵢ Mⱼ^cⱼ, so c comes from the **resource** class. A supplied activation energy E in eV multiplies the result by exp[(E/k)(1/T − 1/293.15)], with k = 8.617 × 10⁻⁵ eV/K and T in kelvins. A temperature of 293.15 K gives multiplier one. Named Binzer presets include the signed energies in the table. [Boltzmann factor](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/temperature_dependent_rates.jl)

| Preset and component | Producer (a, b[, c]) | Invertebrate | Ectotherm | E (eV) |
|---|---|---|---|---|
| Miele growth rate | (1, −0.25) | — | — | — |
| Miele mortality | (0.0138, −0.25) | (0.0314, −0.25) | (0.0314, −0.25) | — |
| Miele metabolism | (0, 0) | (0.314, −0.25) | (0.88, −0.25) | — |
| Miele maximum consumption | — | (8, 0) | (4, 0) | — |
| Binzer growth rate | (exp(−15.68), −0.25) | — | — | −0.84 |
| Binzer carrying capacity | (3, 0.28) | — | — | 0.71 |
| Binzer metabolism | (0, −0.31) | (exp(−16.54), −0.31) | (exp(−16.54), −0.31) | −0.69 |
| Binzer attack rate | (0, 0.25, −0.8) | (exp(−13.1), 0.25, −0.8) | (exp(−13.1), 0.25, −0.8) | −0.38 |
| Binzer handling time | (0, −0.45, 0.47) | (exp(9.66), −0.45, 0.47) | (exp(9.66), −0.45, 0.47) | 0.26 |

The Miele handling-time preset on feeding link i → j is 0.3 Mᵢ^(−0.48) Mⱼ^(−0.66). Miele attack rate on that link is 50 Mᵢ^0.45, multiplied by Mⱼ^0.15 when j is a consumer. Building a model checks derived values for finiteness and the same physical ranges as raw values. [Growth](../../upstream/EcologicalNetworksDynamics.jl/src/components/growth_rate.jl) · [Capacity](../../upstream/EcologicalNetworksDynamics.jl/src/components/carrying_capacity.jl) · [Losses](../../upstream/EcologicalNetworksDynamics.jl/src/components/metabolism.jl) · [Maximum consumption](../../upstream/EcologicalNetworksDynamics.jl/src/components/maximum_consumption.jl) · [Attack](../../upstream/EcologicalNetworksDynamics.jl/src/components/attack_rate.jl) · [Handling](../../upstream/EcologicalNetworksDynamics.jl/src/components/handling_time.jl) · [Miele link formulas](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/functional_response.jl)

## Feeding and producer growth

```r
bioenergetic_response(efficiency = "miele2019", maximum_consumption = "miele2019",
                      hill_exponent = 2, consumers_preferences = "homogeneous",
                      intraspecific_interference = 0, half_saturation_density = 0.5)

classic_response(body_mass = NULL, efficiency = "miele2019", hill_exponent = 2,
                 consumers_preferences = "homogeneous", intraspecific_interference = 0,
                 handling_time = "miele2019", attack_rate = "miele2019")

linear_response(consumption_rate = 1, consumers_preferences = "homogeneous",
                efficiency = NULL)

logistic_growth(growth_rate = "miele2019", carrying_capacity = 1,
                producers_competition = list(diagonal = 1))

nutrient_intake(nodes, growth_rate = "miele2019", turnover = 0.25, supply = 4,
                concentration = 0.5, half_saturation = 0.15)
```

The three feeding functions fill the Julia `FunctionalResponse` slot. `logistic_growth()` and `nutrient_intake()` fill its `ProducerGrowth` slot. The fields identify data components used by each law. Linear feeding can be built and inspected before its assimilation efficiency is supplied. Classic needs consumer body masses even when all attack rates and handling times are supplied directly. The default `body_mass = NULL` delegates the mass specification to a separate provider or the default model's hook. Logistic accepts a competition blueprint, raw competition data or a named list containing `diagonal` and/or `off_diagonal`. Its growth uses the focal producer's entire competition row. Nutrient intake accepts its nutrient count, names, or nodes blueprint as its first argument. The omitted `nodes` argument allows inference and otherwise supplies one nutrient per producer. The four short nutrient argument names wrap the corresponding `nutrient_*` constructors. [Feeding composites](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl) · [Growth composites](../../upstream/EcologicalNetworksDynamics.jl/src/components/producer_growth.jl) · [Nutrient-intake cases](../../upstream/EcologicalNetworksDynamics.jl/test/user/code_components/nutrient_intake.jl)

**Linear feeding leaves assimilation efficiency to the caller.** Julia's `LinearResponse()` supplies consumption rate 1 and homogeneous preferences. Both manual and default R specifications follow this behaviour. For a run, specify a separate `efficiency(0.5)` or embed the same value with `linear_response(efficiency = 0.5)`. To select herbivory and carnivory efficiencies of 0.45 and 0.85, supply `efficiency("miele2019")`. For one consumer with consumption rate 2, preference 1, resource biomass 3, consumer biomass 1 and efficiency 0.5, feeding removes 6 biomass units per unit time from the resource and adds 3 to the consumer before other terms. [Decision record](../porting/decisions.md#linear-feeding-efficiency) · [Julia declaration](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl) · [Consumption equation](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/consumption.jl)

For a simulatable model, use one growth behaviour, one feeding behaviour, metabolism and mortality. All four non-trophic layers require classic feeding in a complete model and conflict with nutrient intake. Logistic's `producers_competition` is independent of the optional non-trophic competition layer. Bioenergetic feeding uses metabolism and maximum consumption to scale flux. Efficiency divides its resource-loss term, while classic and linear multiply consumer gains by efficiency. [Declared conflicts](../../upstream/EcologicalNetworksDynamics.jl/src/components/functional_responses.jl) · [Growth conflicts](../../upstream/EcologicalNetworksDynamics.jl/src/components/producer_growth.jl) · [Flux definitions](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/consumption.jl)

The R readiness check catches parameter combinations that make these equations undefined. Classic requires positive mass for consumers, bioenergetic requires positive efficiency on every feeding link and positive consumer half-saturation when h > 0, and logistic requires positive K for each producer with positive growth rate. A producer with zero growth contributes zero logistic growth. Temperature-dependent allometry requires T > 0. All derived parameters must be finite and in the component's allowed range. These are proposed R checks on the assembled model. The Julia data blueprints generally accept zero. [Response denominators](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/inputs/functional_response.jl) · [Growth expressions](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/producer_growth.jl)

## Nutrients

| Julia | R signature | Inputs, role and dependencies | Intake default |
|---|---|---|---|
| `Nutrients.Nodes` | `nutrient_nodes(x = NULL, per_producer = NULL)` | x is a nonnegative count or label vector. Alternatively supply a nonnegative whole number of nutrients per producer, requiring a food web. Omitting both selects one per producer. Generated names are `n1`, `n2`, … . Giving both is an error. | Inferred, else one per producer |
| `Nutrients.Turnover` | `nutrient_turnover(x)` | Scalar or all-nutrient vector of nonnegative turnover rates. Requires nutrient nodes. | 0.25 |
| `Nutrients.Supply` | `nutrient_supply(x)` | Scalar or all-nutrient vector of nonnegative supply concentrations. Requires nutrient nodes. | 4 |
| `Nutrients.Concentration` | `nutrient_concentration(x)` | All P × N nonnegative producer nutrient contents. Requires food web and nutrient nodes. | 0.5 |
| `Nutrients.HalfSaturation` | `nutrient_half_saturation(x)` | All P × N nonnegative half-saturation constants. Requires food web and nutrient nodes. | 0.15 |

All-nutrient vectors or maps imply N or its labels. P × N data imply nutrient nodes from the column count, column names or nutrient endpoints. A scalar cannot establish N. Explicit nutrient nodes take precedence and all inferred dimensions and labels must agree with them. When `nodes` is omitted in an explicit intake blueprint, use compatible inferences first and fall back to one nutrient per producer. `nutrient_intake(nodes = NULL)` suppresses that fallback. In the assembled graph every producer links to every nutrient, including pairs with a coefficient of zero. Intake growth uses the minimum saturation fraction across nutrients, taking the fraction as zero where both concentration in the environment and half-saturation constant are zero. R requires at least one nutrient when simulating nutrient-limited producer growth. [Nutrient nodes](../../upstream/EcologicalNetworksDynamics.jl/src/components/nutrients/nodes.jl) · [Concentration](../../upstream/EcologicalNetworksDynamics.jl/src/components/nutrients/concentration.jl) · [Rectangular input tests](../../upstream/EcologicalNetworksDynamics.jl/test/user/data_components/nutrients/concentration.jl) · [Growth rule](../../upstream/EcologicalNetworksDynamics.jl/src/Internals/model/producer_growth.jl)

For a concrete translation, consider a grazer that eats two producers and requires a model with explicit nitrogen and phosphorus dynamics.

```r
fw <- food_web(list(grazer = c("alga", "diatom")))
content <- matrix(c(0.5, 0.2, 0.4, 0.1), nrow = 2, byrow = TRUE,
                  dimnames = list(c("alga", "diatom"), c("N", "P")))
spec <- default_model(
  fw,
  nutrient_intake(c("N", "P"), supply = c(P = 1, N = 4),
                  concentration = content)
)
m <- build_model(spec)
```

Here species order is grazer, alga, diatom. Nutrient order is N, P, so supply resolves to 4, 1. The concentration matrix has two producer rows and two nutrient columns. The grazer has no row. For the plain model on the same web, its two preference entries both equal 0.5 and its two herbivory efficiencies both equal 0.45.
