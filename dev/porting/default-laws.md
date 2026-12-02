# Default laws for a bare food web

After the [named food-web task](first-task.md), make `build_model(default_model(...))` select and parameterize the ordinary logistic growth and bioenergetic feeding laws. The caller supplies only the web and species order. Reuse the structural build from the first task. Add the defaults, including dependencies on body mass and metabolic class, through the model resolver so the resulting parameters can be inspected before any simulation. [Resolver design](../design/implementation-architecture.md#from-components-to-a-numerical-plan) · [Bare-web defaults](../design/r-api-proposal.md#defaults-by-ecological-context)

Create `tests/testthat/test-default-model.R` and exercise the public calls through a named two-species web.

```r
labels <- c("alga", "grazer")
web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
m <- build_model(default_model(species(labels), web))

expect_true(has_component(m, "logistic_growth"))
expect_true(has_component(m, "bioenergetic_response"))
expect_identical(check_model(m), m)
expect_equal(m$body_mass, c(alga = 1, grazer = 10))
expect_identical(names(m$metabolism), labels)
expect_true(all(abs(m$metabolism - c(0, 0.314 * 10^(-0.25))) <= 1e-12))
expect_equal(m$efficiency["grazer", "alga"], 0.45)
```

The test should also check the other realised values. Compare labels and component IDs exactly. For the derived metabolic rate, use a numerical comparison with absolute tolerance `1e-12`.

| Quantity | Expected on this web |
|---|---|
| Trophic levels and metabolic classes, in declared order | Levels `c(1, 2)` and classes `c("producer", "invertebrate")` |
| Growth rate and carrying capacity | Each has species values `c(1, 0)` |
| Producer competition | The alga–alga entry is one and the remaining entries are zero |
| Feeding preference and efficiency | Only the grazer–alga entry is positive, with preference 1 and efficiency 0.45 |
| Hill exponent, maximum consumption and half-saturation density | Scalar exponent 2, species values `c(0, 8)` and `c(0, 0.5)` respectively |
| Intraspecific interference and mortality | Both zero for each species |

The [Julia default-model test](../../upstream/EcologicalNetworksDynamics.jl/test/user/05-default_model.jl) establishes the law choices and four required simulation components. The [default resolver](../../upstream/EcologicalNetworksDynamics.jl/src/default_model.jl) selects the parameter recipes. The [R component reference](../design/component-reference.md#custom-allometry-and-named-presets) gives their formulas, and the [property table](../design/r-api-proposal.md#inspecting-and-revising-a-model) gives their R names. The [grazer–alga numerical fixture](../../tests/testthat/fixtures/alga-grazer/README.md) deliberately overrides the exponent, efficiency, metabolism and maximum consumption for a later derivative test.

Run `devtools::test(filter = "default-model")`, then the [contributor checks](../../CONTRIBUTING.md#developing-and-checking-a-change). The `default-laws` behaviour is verified when these checks run through the built model and the two manual food-web tests still pass. Alternative laws, context-dependent defaults and numerical integration have separate tasks.
