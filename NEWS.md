# endr 0.0.0.9000

* `mycorrhizal_intake()` adds host-specific fungal partners and multiple environmental stocks per nutrient. Plants and fungi can draw from different stocks. `host_selectivity()` lets plants reward partners according to the limitation they relieve. Use `fungi` in `simulate_model()` to set initial fungal biomass and `fungal_matrix()` to extract its trajectory. Consumers retain their usual feeding laws. The producer-growth vignette works through the same clover and ryegrass community using named profiles and four tables.

* `simulate_model()` now runs built-in equations through compiled deSolve callbacks. Use `backend` on `build_model()` or `simulate_model()` to select a kernel, and `backend_info()` to inspect the choice. Automatic selection retains R evaluation for custom layer functions. When a signed logistic-linear coefficient exceeds the range of a double, a console message explains the switch to R.

* The installed field guide now includes eleven worked ecological analyses and a reference to model combinations, notation, defaults, and functions. Start with `vignette("alga-grazer", package = "endr")` or follow a 50-species niche food web through an extinction with `vignette("large-food-web", package = "endr")`.

* `components()` now reports nutrient nodes inferred by an explicitly supplied `nutrient_intake()` as `"implied"`. A node recipe passed through `nodes` is reported as `"embedded"`. The component catalogue lists both capabilities.

* `food_web()` now accepts sparse niche and cascade targets when `reject_if_disconnected = FALSE`. Use `connectance = 0` to keep all species with no feeding links. A single species also permits zero connectance under the default connectivity rule.

* `simulate_model()` now reports an empty or disconnected final network, isolated producers, and consumers with no feeding path to a surviving producer. Use `show_degenerated = FALSE` to silence the message.

* Use `blueprint_children()` to inspect which components a recipe embeds, which it can supply automatically, and which fields it leaves for another declaration.

* The vignette “A producer and its grazer” walks through both ways to assemble a model, simulate its trajectory and interpret the species biomasses.

* Use `default_model(..., without = ids)` to suppress automatic component or family defaults throughout a recipe. You can still supply those components explicitly in the original specification or when extending it.

* `shannon_diversity()` returns zero at observations where no species biomass exceeds the cutoff. A single species above the cutoff gives an effective diversity of one.

* Compute richness, persistence, total biomass and effective Shannon diversity for species observations or time series. All four measures now accept simulations with dynamic nutrients and use only species biomasses at each saved time.

* Query the topology of a simulation at any date in its realised interval. A species disappears from the snapshot at its recorded removal time, including between saved observations.
* Inspect species and nutrient networks with `get_topology()`. Remove nodes from a copy, extract labelled adjacency matrices, and identify disconnected groups, isolated producers and consumers without a feeding path to a producer.

* Inspect a simulation with `get_model()`, print its status and solver, plot species biomasses, or convert all saved species and nutrient observations to a long data frame.

* Use `steady_state_control()` to stop when all species and nutrient rates meet your tolerances for consecutive observations. The solution reports the stopping time on the requested grid.

* Schedule harvests, nutrient pulses and other state changes with `state_event()`. Saved observations include all updates at that time, and `extinctions()` identifies species removed by an intervention.

* Simulations now remove species at their first downward threshold crossing. Set per-species thresholds with `extinction_control()` and inspect removal times with `extinctions()`. An extinct prey contributes zero to consumption and handling, including at Hill exponent zero.

* Symmetric layer draws use only pairs eligible in both directions. For facilitation and refuge, one-way links remain available in directed draws.

* Draw non-trophic links by count or connectance. A build seed reproduces the food web and its layers together. Use `model_recipe()` to reuse the realised links in another model.
* Simulate interference between consumers and refuge protection of prey with classic feeding. A zero attack rate stays zero under custom refuge functions for every input format, including sparse matrices that explicitly store zeros.
* Simulate facilitation of producer growth and competition for space, separately or together. Each layer accepts its default effect or a custom scalar function.
* Bundle layers with `nontrophic_layers()`. Compare the possible and realised links for each layer with `potential_links()` and `layer_links()`. Rows are actors and columns are recipients.
* Assemble non-trophic layers for competition, facilitation, interference and refuge. Full layers select classic feeding under the default policy. Individual layer inputs can also be supplied independently.
* Set environmental temperature in kelvin with `temperature()`. Growth, carrying capacity, metabolism, attack and handling can use the Binzer 2016 presets or custom temperature-dependent allometry.
* Use `state_index()` to identify the integrated species and nutrients in order. Extract their time series with `biomass_matrix()` and `nutrient_matrix()`, including one-column and empty selections.
* Simulate nutrient-limited growth by supplying initial nutrient abundances to `simulate_model()`. Each producer grows at the rate set by its most limiting nutrient. Nutrient pools change through environmental turnover and uptake by producers.
* Specify nutrient-limited growth with labelled nutrient pools, turnover, supply, and producer-by-nutrient content and half-saturation matrices.
* A linear model can be built and inspected with assimilation efficiency omitted, as in Julia v0.3.2. Supply efficiency explicitly to simulate with consumer-specific consumption rates and resource preferences.
* Simulate classic feeding with attack rates, prey-specific handling times and consumer body masses. Each feeding link removes gross intake from the prey and adds the assimilated fraction to the consumer.
* Generate niche and cascade food webs at build time with a scoped seed, link or connectance targets, and optional cycle and connectivity checks. Use `model_recipe()` to reuse the sampled web.
* Set species body masses and metabolic classes explicitly or derive them from the food web. Growth, metabolism, mortality and maximum consumption can use Miele presets or custom mass-scaling coefficients.
* Supply producer competition as a labelled matrix or edge table, including observed pairs with zero competition. Node parameters accept full species vectors and role-specific named subsets.
* Inspect available components, their requirements and the properties of a built model. Recover a specification and replace a declared component to build a new branch.
* Resolve species and feeding links from parameter data. Inspect every declaration and its source with `components()`, including equivalent declarations that share a parameter.
* Declare food webs with dense or sparse matrices, named adjacency lists, or character and integer edge tables. Explicit species order applies to both matrix axes.
* Integrate continuous biomass dynamics with LSODAR or RADAU and extract labelled observations on a requested time grid.
* Specify logistic growth and bioenergetic feeding parameters explicitly. The biomass equations account for producer growth, assimilated prey, resource losses, metabolism and mortality.
* Build a default logistic–bioenergetic model from a food web and inspect its named traits, rates and feeding parameters.
* Build named food webs from consumer–resource tables with `model_spec()`, `species()` and `food_web()`. Compose with `+` or `|>`, inspect the sparse feeding matrix, and use `check_model()` to see which simulation components are missing.
* Established the R package scaffold, contributor workflow, and reference to EcologicalNetworksDynamics.jl v0.3.2.
* Adopted `endr` as the package name.
