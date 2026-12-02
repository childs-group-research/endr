# Alga and grazer

This deterministic reference is for testing the R biomass equations and continuous integration of a logistic producer with one bioenergetic consumer. Species order is **alga, grazer**. Rows of the food web are consumers and columns are resources, giving rows `(0, 0)` and `(1, 0)`. The model uses no nutrients or non-trophic layers.

| File | Interpretation |
|---|---|
| [species.csv](species.csv) | Species order, initial biomass and realised species parameters. Zeros at ineligible roles follow the Julia property representation. |
| [feeding.csv](feeding.csv) | All realised trophic links, with preference and assimilation efficiency. |
| [initial-derivatives.csv](initial-derivatives.csv) | Julia's ODE right-hand side evaluated directly at the initial state, in biomass units per model time. |
| [trajectory.csv](trajectory.csv) | Time followed by biomass in each species. The 321 rows cover 0 to 80 inclusive in steps of 0.25. |

The Hill exponent is one. The sole producer has self-competition coefficient one. Biomass and half-saturation density use the same biomass-density unit. Growth, metabolism and mortality rates are per model time. Maximum consumption relative to metabolism, feeding preference, assimilation efficiency and the logistic competition coefficient are dimensionless. The intraspecific interference coefficient is expressed per biomass-density unit.

At the initial state, algal production is 0.25, gross algal biomass removed by the grazer is 0.08, the grazer assimilates 0.04 and grazer metabolism costs 0.02. The hand-calculated slopes are 0.17 for alga and 0.02 for grazer. The test can check each derivative independently of a solver.

## How to compare

Read the CSVs with base R. Compare labels, orientation, state order and the quarter-unit observation grid exactly. Compare initial derivatives with absolute tolerance `1e-14`. For this trajectory, check every species at every saved time using

```r
all(abs(actual - expected) <= 2e-7 + 1e-6 * abs(expected))
```

Here `actual` and `expected` are aligned time-by-species biomass matrices, with finite values and identical dimensions. These tolerances apply to this case only. The solver settings used to generate a trajectory are separate from the tolerance for comparing two solvers.

## Provenance

[EcologicalNetworksDynamics.jl v0.3.2](https://github.com/econetoolbox/EcologicalNetworksDynamics.jl/commit/9ee049a60d76cd62b7ebdaca43d29e2979253005) produced these CSVs with Julia 1.12.5. The guide's Julia environment used DifferentialEquations 7.17.0, OrdinaryDiffEq 6.105.0, OrdinaryDiffEqDefault 1.11.0 and SciMLBase 2.153.1. The generator calls the public `simulate()` wrapper with its default composite algorithm, relative tolerance `1e-8`, absolute tolerance `1e-10`, and `saveat = 0.25`. Julia's default accepted-step extinction rule used a threshold of `1e-12`; neither species reached it. Use `extinction = NULL` for an R comparison of the continuous equations. Tests of the R downward-crossing rule have their own analytic expectations.

See the [generator](../../../../dev/reference/generate-alga-grazer.jl), [regeneration instructions](../../../../dev/reference/README.md) and [original worked model](../../../../dev/guide/ecological-dynamics-guide.qmd#a-producer-and-its-grazer).
