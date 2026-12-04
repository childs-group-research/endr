# Julia v0.3.2 model combinations

[cases.tsv](cases.tsv) records construction outcomes for 704 configurations. The [generator](../../../../dev/reference/audit-model-combinations.jl) ran on the clean [pinned release](../../../../upstream/PROVENANCE.md) with Julia 1.12.5, DifferentialEquations 7.17.0, OrdinaryDiffEq 6.105.0, OrdinaryDiffEqDefault 1.11.0 and SciMLBase 2.153.1. Use these expectations from ordinary R tests without loading Julia.

## Inputs

Species order is snail, alga, limpet, kelp. The snail consumes alga. The limpet consumes alga and kelp. Producers occupy positions 2 and 4. Initial species biomasses are 0.12, 0.54, 0.18 and 0.7 in model biomass units. Nutrient-intake cases append two nutrient abundances of 0.8 and 1.2 in model nutrient units. The output times are 0 and 0.25 in model time units.

Each activated layer uses intensity 0.5, its normal functional form where applicable, and one directed actor-to-recipient edge. Competition is kelp → alga, facilitation is limpet → alga, interference is snail → limpet and refuge is kelp → alga. All four links are eligible on this web. Layer subsets occur in that order in the table. The temperature column is either absent or 298.15 K.

| Construction | Supplied inputs beyond web, ordered species, temperature setting and layers |
|---|---|
| `manual` | Both explicit law constructors, `BodyMass(Z=10)`, all-invertebrates metabolic class, Miele metabolism (Binzer when temperature is present), mortality zero. |
| `default` | Both explicit law constructors, the same body mass and metabolic class. The resolver supplies missing rates. |
| `infer` | Both laws inferred. The sole nutrient signal, if present, is two nutrient nodes. |
| `infer-growth` | Explicit feeding. Growth is inferred with or without two nutrient nodes. |
| `infer-feeding` | Explicit growth. Feeding is inferred. |

Explicit growth is `LogisticGrowth()` or `NutrientIntake(2)`. Explicit feeding is the zero-argument constructor for the indicated response. Every explicit linear case supplies `Efficiency(:Miele2019)` separately. An explicit parent's embedded parameters retain their constructor defaults. This matters when comparing `default` with the inference cases at 298.15 K. [Constructor calls and assertions](../../../../dev/reference/audit-model-combinations.jl)

## Reading and comparing a row

The first six columns uniquely identify a case. A dash in an input column denotes absence. The three outcomes are `run`, `temperature-guard` and `layer-conflict`. The temperature guard takes precedence when both restrictions apply in a default build. For a rejected build the resolved parents and numerical columns contain dashes. Check the cause at construction, before integration.

For each successful case compare both resolved parents and all state coordinates. Columns prefixed `d_` give derivatives at time 0 in biomass or nutrient abundance per unit time. Columns prefixed `end_` give states at time 0.25 in the corresponding state units. Logistic rows have no nutrient state and use dashes for those columns. The Julia generator ran the default solver with relative tolerance 1e-9, absolute tolerance 1e-11 and the public default extinction handling. It asserted successful return, exact initial state/order and an empty extinction log.

The R tests build all 704 recipes. They check the cause of each construction error and integrate every successful build with both `lsodar` and `radau`, using relative tolerance 1e-9, absolute tolerance 1e-11 and extinction disabled. After checking labels and state order, they require `abs(actual - expected) <= atol + rtol * abs(expected)` for **each coordinate**. The comparison uses `atol = 1e-12, rtol = 1e-9` for initial derivatives and `atol = 1e-8, rtol = 1e-6` for terminal states. Run these cases with `devtools::test(filter = "model-combinations")`. [R regression tests](../../test-model-combinations.R)

The grazer–alga fixture covers a longer trajectory. A separate analytic test checks the time of a downward extinction crossing. [Grazer–alga fixture](../alga-grazer/README.md) · [Extinction decision](../../../../dev/porting/decisions.md#accepted-decision-on-extinction-timing)
