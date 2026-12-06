# Mycorrhizal nutrient intake

`mycorrhizal_intake()` is a proposed producer-growth recipe for `endr`. It extends explicit nutrient limitation to plants and their host-specific fungi in a shared environment. The user declares who lives with whom, which stocks contain the same element, and which organisms can draw on each stock. A fungal withdrawal goes directly to its sole host. Two phosphorus stocks therefore satisfy one P requirement while retaining separate abundances, supplies and depletion rates. [Model equations](../guide/mycorrhizal-community-model.qmd) · [Implementation plan](../porting/mycorrhizal-intake.md)

## The four mappings

| Argument | Named input | Table columns | What it determines |
|---|---|---|---|
| `hosts` | Character vector named by fungus | `fungus, host` | One producer host per fungus |
| `stocks` | Character vector named by environmental stock | `stock, nutrient` | One nutrient class per stock |
| `root_access` | Shared stock profile or list named by producer | `producer, stock, value` | Direct root access, $a_{ikj}$ |
| `fungal_access` | Shared stock profile or list named by fungus | `fungus, stock, value` | Additional host access per unit fungal biomass, $c_{fkj}$ |

### Membership maps

`hosts` declares the entire fungal community. A host must be a producer in the realised food web. A producer can have zero, one or several fungi. A repeated fungus is an error even if both entries name the same host. Use `hosts = character()` and `fungal_access = list()` for an explicitly fungus-free community. Include a fungus with zero initial biomass to describe an uninoculated treatment of the same community.

`stocks` declares at least one environmental stock. Each stock has a unique label and exactly one class. Stocks in the same class measure different forms of the same element in common units. For one stock per class, `stocks = c("N", "P")` is shorthand for `c(N = "N", P = "P")`. Fungal and stock order follow their declarations. Class order follows first appearance in `stocks`. Producer rows follow food-web producer order, including plants that host no fungi.

Membership tables use the same rules and take declaration order from their rows. Each required column must appear once. Keys and values must be present, nonempty labels. Read factors as displayed. Fungus and stock keys must be unique, while host and nutrient values can repeat. Food-web species, fungi and stocks have disjoint state names. A class may share a label with a stock. Classes label growth requirements, and each stock supplies one environmental state variable. A measurement or initial condition that names an undeclared organism or stock is an error.

### Access profiles and tables

- A numeric vector **named by stock** gives one profile to every actor on the corresponding axis. For example, `root_access = c(labile_P = 1)` gives every producer unit direct access to labile P and zero access to the other stocks.
- A named list supplies one such vector per listed actor. For example, `list(clover = roots, ryegrass = c(roots, bound_P = 0.05))` grants ryegrass weak direct access to bound P. Omitted actors and stocks receive zero. `list()` explicitly sets every route to zero.
- A data frame supplies one measured actor–stock pair per row. Each required column must appear once, in any order. Unrelated metadata columns can be retained. Use actor and stock labels. A missing row denotes zero access. A row with a missing `value` is an error. Both access tables may be empty if they have the required columns.
- A numeric base R or `Matrix` matrix has actor rows and stock columns, including rows and columns with no access. Supply the exact dimensions. Each labelled axis must name its full set exactly once and is reordered independently. An unlabelled axis uses declaration order, or food-web producer order for root rows. Sparse matrix entries default to zero.

Access values are finite and nonnegative. They are coefficients, so their row sums can take any nonnegative value. Reject unknown or repeated coordinates, duplicate profile names, partial names and non-numeric values. Preserve zero rows and unused stocks. This allows a cost-only fungal partner or a soil reserve accessible to neither roots nor fungi. The existing `nutrient_concentration()` table still requires complete producer–class coverage. [Existing nutrient parameter shapes](component-reference.md#coordinates-and-data-shapes)

## Worked example

Clover and ryegrass grow in soil containing nitrate, labile P and bound P. Both take up nitrate and labile P directly. Clover hosts `f1` and `f2`. Both fungi can reach bound P, and `f2` can also reach labile P. Ryegrass competes with clover for the shared labile stock and has no fungal route to bound P. The following calls specify the proposed API.

### Using named profiles

```r
library(endr)

web <- food_web(list(clover = character(), ryegrass = character()))

hosts <- c(f1 = "clover", f2 = "clover")
stocks <- c(nitrate = "N", labile_P = "P", bound_P = "P")
roots <- c(nitrate = 1, labile_P = 1)
fungi <- list(
  f1 = c(bound_P = 0.8),
  f2 = c(labile_P = 0.2, bound_P = 0.4)
)

profile_growth <- mycorrhizal_intake(
  hosts = hosts, stocks = stocks,
  root_access = roots, fungal_access = fungi
)
profile_model <- build_model(default_model(web, profile_growth))
```

### Using tables

The four tables can come directly from observations. Here they are written out in base R so each coefficient can be compared with the profiles. The access rows deliberately use a different order.

```r
host_table <- data.frame(
  fungus = c("f1", "f2"),
  host   = c("clover", "clover")
)
stock_table <- data.frame(
  stock    = c("nitrate", "labile_P", "bound_P"),
  nutrient = c("N",       "P",       "P")
)
root_table <- data.frame(
  producer = c("ryegrass", "clover", "clover", "ryegrass"),
  stock    = c("labile_P", "nitrate", "labile_P", "nitrate"),
  value    = c(1, 1, 1, 1)
)
fungal_table <- data.frame(
  fungus = c("f2", "f1", "f2"),
  stock  = c("bound_P", "bound_P", "labile_P"),
  value  = c(0.4, 0.8, 0.2)
)

table_growth <- mycorrhizal_intake(
  hosts = host_table, stocks = stock_table,
  root_access = root_table, fungal_access = fungal_table
)
table_model <- build_model(default_model(web, table_growth))
```

Both builds produce `c(f1 = "clover", f2 = "clover")` and `c(nitrate = "N", labile_P = "P", bound_P = "P")`. The resolved access matrices have the following rows.

| Route | Actor | nitrate | labile_P | bound_P |
|---|---|---:|---:|---:|
| Root | clover | 1 | 1 | 0 |
| Root | ryegrass | 1 | 1 | 0 |
| Fungal | f1 | 0 | 0 | 0.8 |
| Fungal | f2 | 0 | 0.2 | 0.4 |

For instance, with both P stocks at 1 and both fungi at biomass 0.5, effective P availability is 1.7 for clover and 1 for ryegrass. Clover obtains $1 + 0.2 \times 0.5$ from labile P on the availability scale and $(0.8 + 0.4) \times 0.5$ from bound P. The phosphorus removed from each stock also depends on gross plant production.

```r
for (field in c("hosts", "stocks", "root_access", "fungal_access")) {
  path <- paste0("mycorrhiza.", field)
  stopifnot(identical(model_property(profile_model, path),
                      model_property(table_model, path)))
}
```

## Recipe composition

An ordinary call returns an `end_blueprint`. A leading specification in a pipe gives back an updated `end_spec`. The proposed constructor accepts the following fields.

```text
mycorrhizal_intake(hosts = NULL, stocks = NULL, root_access = NULL,
                   fungal_access = NULL, growth_rate = "miele2019",
                   turnover = 0.25, supply = 4, concentration = 0.5,
                   half_saturation = 0.15, required = TRUE, host_supply = 0.05,
                   fungal_growth = 2, fungal_loss = 1, fungal_yield = 0.4,
                   selectivity = NULL)
```

Each mapping accepts raw data or the corresponding reusable blueprint, `fungal_hosts(x)`, `nutrient_stocks(x)`, `root_access(x)` or `fungal_access(x)`. All four are required to resolve the law. An omitted mapping or explicit `NULL` delegates that field to a separate provider. An explicit empty mapping supplies a value. This distinction lets a model retain the same fungi when a treatment sets every fungal access coefficient to zero.

```r
soil <- nutrient_stocks(stocks)
growth <- mycorrhizal_intake(
  hosts = fungal_hosts(hosts), stocks = NULL,
  root_access = roots, fungal_access = fungi
)
added <- default_model(web) + soil + growth
piped <- default_model(web) |>
  nutrient_stocks(stocks) |>
  mycorrhizal_intake(hosts = hosts, root_access = roots, fungal_access = fungi)
```

`default_model(web, growth)` supplies the other ecological defaults. As a convenience, when the growth slot is open, a mycorrhizal-specific child selects `mycorrhizal_intake()` before the usual nutrient-only inference. For example, `default_model(web, fungal_hosts(hosts), soil, root_access(roots), fungal_access(fungi))` supplies all four mappings separately. An incomplete set reports the missing mapping at build time. The inferred parent fills unoccupied parameter children under the usual temperature and `without` policies. `model_spec()` permits manual composition and inspection of standalone mappings. Competing growth parents conflict and full non-trophic layers follow the existing explicit-nutrient compatibility rules. Consumers use the usual food-web and feeding recipes.

`nutrient_stocks()` establishes the stock index. A redundant `nutrient_nodes()` declaration must agree with its label set or count. The stock declaration controls order. `blueprint_children()`, `components()` and `model_recipe()` expose ordinary child, provider and replay semantics. The four `mycorrhiza.*` paths used above return two named character vectors and two labelled numeric matrices in canonical order and representation. `mycorrhiza.classes` lists classes in order and `mycorrhiza.required` gives the producer-by-class requirement mask. Provenance retains the input form. [Component resolution](r-api-proposal.md#how-components-resolve)

## Parameters and payment

The following field names and defaults are proposed for implementation. They let the four-mapping example run with the package's explicit-nutrient defaults and an illustrative, scaled plant–fungus parameter set. Rates and initial states can be supplied separately for a particular community.

| Field | Coordinates | Default and meaning |
|---|---|---|
| `growth_rate` | Food-web producers, existing `growth_rate()` conventions | `"miele2019"`, potential plant production $r_i$ |
| `turnover`, `supply` | Stock | `0.25` and `4`, renewal rate $D$ and supply level $R$. Set `turnover = 0` on a finite reserve. |
| `concentration`, `half_saturation` | Producer × nutrient class | `0.5` and `0.15`, elemental content per unit of **gross production** $v$ and half-saturation $K^*>0$. |
| `required` | Producer × nutrient class | `TRUE` requires every class. A complete logical matrix can give each producer its own nonempty set. |
| `host_supply` | Producer | `0.05`, cap per unit of host biomass $\sigma_i$ |
| `fungal_growth`, `fungal_loss`, `fungal_yield` | Fungus | `2`, `1` and `0.4`, potential production $r_M$, biomass loss $x_M$ and conversion yield $e$ |
| `selectivity` | Host producer | Omitted or `NULL` uses demand-based payment unless a separate `host_selectivity()` is supplied. |

`turnover`, `supply`, `concentration` and `half_saturation` accept the corresponding existing `nutrient_*()` child or its raw input. Supply and turnover take a scalar or complete stock vector. For example, `turnover = c(nitrate = 0.25, labile_P = 0.25, bound_P = 0)` makes the initial bound P a finite reserve. Content and half-saturation take a scalar, full producer-by-class matrix or complete `producer, nutrient, value` table. The example has three stock turnover rates and two half-saturation values per producer. Scalar content applies on required pairs and is zero elsewhere. A content matrix or table must give zero outside the required set. A required class with zero accessible stock still limits production. The requirement matrix follows the same row/column alignment rules as access matrices.

The new parameter children are `required_nutrients()`, `host_supply()`, `fungal_growth()`, `fungal_loss()` and `fungal_yield()`. Each takes its raw field value. Single-axis rates and selectivity parameters take an unnamed scalar or one value per member, in canonical order or fully named. Reject silent recycling, nonfinite values, negative rates and yields outside $0<e\leq1$. As with ordinary nutrient intake, explicitly passing `NULL` for a required parameter child delegates to another provider. Plant metabolism and mortality use their existing recipes.

By default each fungus requests $q_f=r_{M,f}M_f/e_f$ and the plant offers up to $C_i=\sigma_iP_i$ across all partners. It satisfies all affordable demand. If the cap binds it pays each partner the same fraction of its request. A zero-benefit partner can draw payment in this baseline.

To compare selective hosts on the very same community, add a selectivity child to the baseline specification.

```r
selective_model <- build_model(
  default_model(web, profile_growth) +
    host_selectivity(strength = c(clover = 1, ryegrass = 0), min_benefit = 0.02)
)
```

The same child can be embedded as `selectivity = host_selectivity(strength, min_benefit)`. Supply strength $s_i\in[0,1]$ and an explicit positive minimum benefit $\delta_i$. Benefit is the change in the host's limiting growth factor after removing one fungus's contribution across all sources and recalculating limitation. At zero strength the baseline is recovered exactly. Intermediate strength discounts accepted demand before applying the cap. At strength one only the best demand-bearing partners reaching the threshold qualify. Exact qualifying ties split the available payment in proportion to demand, and no qualifying partner gives zero payment. [Selective transfer equations](../guide/mycorrhizal-community-model.qmd)

## Simulation and inspection

The proposed simulation interface keeps plant and consumer biomasses in `initial` and takes `nutrients` by **stock** and `fungi` by fungus. Each occupied compartment requires finite nonnegative initial values. Use an unnamed scalar to repeat, a complete positional vector or a fully named vector. With no fungi, omit `fungi`. This makes inoculation a change of initial state on the same recipe.

```r
run_community <- function(model) {
  simulate_model(
    model, initial = c(clover = 1, ryegrass = 1), times = 0:5,
    nutrients = c(nitrate = 4, labile_P = 1, bound_P = 1),
    fungi = c(f1 = 0.5, f2 = 0.5)
  )
}
profile_run <- run_community(profile_model)
table_run <- run_community(table_model)
stopifnot(isTRUE(all.equal(as.data.frame(profile_run), as.data.frame(table_run))))
nutrient_matrix(profile_run, c("labile_P", "bound_P"))
fungal_matrix(profile_run, "f1")
```

The proposed state order is food-web species, environmental stocks, then fungi. `state_index()` reports compartments `species`, `nutrients` and `fungi`. `biomass_matrix()` and the existing food-web community measures retain their species scope. `nutrient_matrix()` returns stocks, `fungal_matrix()` returns fungi, and `as.data.frame()` includes every integrated state. Direct root links in the producer–nutrient topology correspond to positive root access. Use `mycorrhiza.hosts` and `mycorrhiza.fungal_access` for fungal routes.

Both payment variants have a planned single-threaded native deSolve backend. `backend = "auto"` chooses a stock-access layout and a feeding kernel from the realised community. `"sparse"` can force sparse feeding, and `"grouped"` can force grouped bioenergetic feeding. `backend_info()` reports the access layout separately. The existing `"dense"` selector applies to signed logistic–linear models. The independent R equations provide the numerical reference. [Measured trade-offs](../benchmarks/mycorrhizal/README.md) · [Selector contract](../porting/mycorrhizal-intake.md#consumer-kernels-and-selection)

Species extinction controls apply to food-web species. A fungus with zero biomass has zero demand and can be inoculated by a scheduled state update. When its host disappears, payment stops and existing fungal biomass decays at its own loss rate. A state event on a community with fungi receives and returns an additional named `fungi` vector. A depleted stock can refill from its supply, and steady-state checks cover every integrated state. [Solver and compatibility checks](../porting/mycorrhizal-intake.md#simulation-and-compatibility)
