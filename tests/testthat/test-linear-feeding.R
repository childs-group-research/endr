test_that("linear feeding removes six biomass units and assimilates three on the reference link", {
  base <- model_spec(species(c("alga", "grazer")), food_web(list(grazer = "alga")),
                     logistic_growth(growth_rate = 0), mortality(0), metabolism(0))
  embedded <- build_model(base + linear_response(consumption_rate = 2, consumers_preferences = 1,
                                                 efficiency = 0.5))
  delegated <- build_model(base + linear_response(consumption_rate = NULL,
                                                  consumers_preferences = NULL, efficiency = NULL) +
                             efficiency(0.5) + consumption_rate(2) + consumers_preferences(1))
  state <- c(alga = 3, grazer = 1)
  for (model in list(embedded, delegated)) {
    expect_identical(check_model(model), model)
    expect_true(has_component(model, "functional_response"))
    expect_false(has_component(model, "hill_exponent"))
    expect_false(has_component(model, "body_mass"))
    expect_identical(model$consumption_rate, c(alga = 0, grazer = 2))
    # Gross removal is 1 * 2 * 1 * 3. The grazer assimilates half.
    flux <- biomass_fluxes(state, model[["plan"]])
    expect_equal(flux$loss, c(alga = 6, grazer = 0), tolerance = 0)
    expect_equal(flux$gain, c(alga = 0, grazer = 3), tolerance = 0)
    expect_equal(flux$derivative, c(alga = -6, grazer = 3), tolerance = 0)
  }
  owned <- components(embedded)
  separate <- components(delegated)
  for (child in c("consumption_rate", "consumers_preferences", "efficiency")) {
    expect_identical(owned$origin[owned$id == child], "embedded")
    expect_identical(separate$origin[separate$id == child], "explicit")
  }
})

test_that("linear rates follow the consumer and edge-specific efficiency scales each gain", {
  labels <- c("fish", "alga", "grazer")
  links <- data.frame(consumer = c("fish", "fish", "grazer"),
                      resource = c("grazer", "alga", "alga"))
  rates <- consumption_rate(c(grazer = 0.5, fish = 2))
  weights <- consumers_preferences(transform(links, value = c(0.5, 0.25, 1)))
  efficiencies <- efficiency(transform(links, value = c(0, 0.75, 0.25)))
  spec <- default_model(species(labels), food_web(links), growth_rate(0), mortality(0), metabolism(0))
  model <- build_model(spec + linear_response(rates, weights, efficiencies))
  expect_identical(model$consumption_rate, c(fish = 2, alga = 0, grazer = 0.5))
  expect_false(has_component(model, "bioenergetic_response"))
  # Fish removes 2 from grazer and 2 from alga. Grazer removes 4 from alga.
  flux <- biomass_fluxes(c(fish = 1, alga = 4, grazer = 2), model[["plan"]])
  expect_equal(flux$loss, c(fish = 0, alga = 6, grazer = 2), tolerance = 0)
  expect_equal(flux$gain, c(fish = 1.5, alga = 0, grazer = 1), tolerance = 0)
  expect_equal(flux$derivative, c(fish = 1.5, alga = -6, grazer = -1), tolerance = 0)
  expect_error(build_model(spec + consumption_rate(c(alga = 1))), class = "end_input_error")

  ordinary <- build_model(spec + linear_response(efficiency = 0.5))
  expect_identical(ordinary$consumption_rate, c(fish = 1, alga = 0, grazer = 1))
  expect_equal(as.numeric(ordinary$consumers$preferences[cbind(c(1, 1, 3), c(3, 2, 2))]),
               c(0.5, 0.5, 1), tolerance = 0)
})

test_that("both ODE solvers reproduce the analytic two-species linear feeding trajectory", {
  spec <- model_spec(species(c("alga", "grazer")), food_web(list(grazer = "alga")),
                     linear_response(consumption_rate = 2, consumers_preferences = 1,
                                     efficiency = 0.5),
                     logistic_growth(growth_rate = 0), metabolism(0), mortality(0))
  times <- c(0, 0.05, 0.25, 0.75, 1)
  # G + 0.5*A stays at 2.5. Substitution gives G' = 2*G*(2.5 - G), G(0)=1.
  grazer <- 2.5 / (1 + 1.5 * exp(-5 * times))
  expected <- cbind(alga = 2 * (2.5 - grazer), grazer = grazer)
  for (method in c("lsodar", "radau")) {
    control <- solver_control(method = method, rtol = 1e-10, atol = 1e-12)
    run <- simulate_model(spec, c(grazer = 1, alga = 3), times, solver = control,
                          extinction = NULL)
    actual <- biomass_matrix(run)
    expect_identical(run$time, times)
    expect_identical(colnames(actual), colnames(expected))
    expect_lt(max(abs(actual - expected)), 1e-8)
  }
})
