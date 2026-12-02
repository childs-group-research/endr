temperature_default_web <- function() {
  # The four-species web used in Julia v0.3.2 test/user/05-default_model.jl.
  species(c("a", "b", "c", "d")) + food_web(list(a = c("b", "c"), b = c("c", "d")))
}

test_that("warm defaults select Binzer coefficients for logistic and nutrient models", {
  web <- temperature_default_web()
  logistic <- build_model(default_model(web, temperature(290)))
  uptake <- build_model(default_model(web, temperature(290), nutrient_nodes(c("N", "P"))))
  expect_true(has_component(logistic, "logistic_growth"))
  expect_true(has_component(uptake, "nutrient_intake"))
  expect_identical(uptake$nutrients$supply, c(N = 4, P = 4))
  expect_false(has_component(uptake, "carrying_capacity"))
  for (model in list(logistic, uptake)) {
    expect_true(has_component(model, "classic_response"))
    expect_identical(check_model(model), model)
    rows <- components(model)
    ids <- c("growth_rate", "metabolism", "attack_rate", "handling_time")
    if (has_component(model, "logistic_growth")) ids <- c(ids, "carrying_capacity")
    matched <- match(ids, rows$id)
    expect_identical(rows$variant[matched], rep("binzer2016", length(ids)))
    expect_identical(rows$origin[matched], rep("default", length(ids)))
    # Pinned Julia's expected producer rate at 290 K (absolute tolerance).
    expected <- c(a = 0, b = 0, c = 1.0799310794944612e-7, d = 1.0799310794944612e-7)
    expect_true(all(abs(model$growth_rate - expected) < 1e-18))
  }
})

test_that("explicit growth and classic feeding retain their own embedded coefficients", {
  web <- temperature_default_web()
  warm <- build_model(default_model(web, temperature(), logistic_growth(), classic_response()))
  ordinary <- build_model(default_model(web, logistic_growth(), classic_response()))
  expect_identical(warm$growth_rate, ordinary$growth_rate)
  expect_identical(warm$carrying_capacity, c(a = 0, b = 0, c = 1, d = 1))
  expect_identical(warm$attack_rate, ordinary$attack_rate)
  expect_identical(warm$handling_time, ordinary$handling_time)
  rows <- components(warm)
  ids <- c("growth_rate", "carrying_capacity", "attack_rate", "handling_time", "metabolism")
  expect_identical(rows$origin[match(ids, rows$id)], c(rep("embedded", 4), "default"))
  expect_identical(rows$variant[match(ids, rows$id)],
                   c("miele2019", "scalar", "miele2019", "miele2019", "binzer2016"))

  # In the upstream example only growth is explicit. Feeding still uses Binzer.
  mixed <- build_model(default_model(web, temperature(), nutrient_intake(turnover = c(1, 2))))
  expect_identical(mixed$growth_rate, ordinary$growth_rate)
  expect_identical(mixed$nutrients$turnover, c(n1 = 1, n2 = 2))
  expect_true(abs(mixed$attack_rate["a", "b"] - 7.686741690921419e-7) < 1e-18)
})

test_that("raw rate inputs override the corresponding temperature defaults", {
  model <- build_model(default_model(temperature_default_web(), temperature(310), growth_rate(2),
                                     carrying_capacity(5), metabolism(0.1),
                                     attack_rate(3), handling_time(0.2)))
  expect_identical(model$growth_rate, c(a = 0, b = 0, c = 2, d = 2))
  expect_identical(model$carrying_capacity, c(a = 0, b = 0, c = 5, d = 5))
  expect_identical(model$metabolism, c(a = 0.1, b = 0.1, c = 0.1, d = 0.1))
  eligible <- as.matrix(model$trophic$matrix) != 0
  expect_equal(as.matrix(model$attack_rate), 3 * eligible, tolerance = 0)
  expect_equal(as.matrix(model$handling_time), 0.2 * eligible, tolerance = 0)
  expect_true(has_component(model, "classic_response"))
})

test_that("the temperature feeding guard applies only to the default policy", {
  web <- temperature_default_web()
  feeding <- list(bioenergetic_response = bioenergetic_response(maximum_consumption = 2),
                  linear_response = linear_response(efficiency = 0.5))
  for (id in names(feeding)) {
    law <- feeding[[id]]
    error <- expect_error(build_model(default_model(web, temperature(290), law)),
                          class = "end_component_conflict")
    expect_setequal(error$id, c("temperature", id))

    model <- build_model(model_spec(web, temperature(290), law, body_mass(1),
                                    metabolic_class("all_invertebrates"),
                                    logistic_growth(growth_rate = 1),
                                    metabolism("binzer2016"), mortality(0)))
    expect_true(has_component(model, id))
    expect_identical(check_model(model), model)
    expect_gt(model$metabolism[["a"]], 0)
    expect_identical(model$metabolism[["c"]], 0)
  }
})
