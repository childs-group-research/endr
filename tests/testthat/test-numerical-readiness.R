test_that("simulation rejects structurally valid models outside the active equation's domain", {
  web <- food_web(list(grazer = "alga"))
  invalid <- list(
    food_web = default_model(food_web(matrix(FALSE, 0L, 0L))),
    body_mass = default_model(web, metabolism(0),
                              classic_response(body_mass = c(grazer = 0, alga = 1),
                                               attack_rate = 1, handling_time = 0)),
    efficiency = default_model(web, bioenergetic_response(efficiency = 0)),
    half_saturation_density = default_model(web, bioenergetic_response(
      half_saturation_density = 0, hill_exponent = 1)),
    carrying_capacity = default_model(web, logistic_growth(growth_rate = 1, carrying_capacity = 0)),
    nutrient_nodes = default_model(web, nutrient_intake(nodes = nutrient_nodes(0), growth_rate = 1))
  )
  for (id in names(invalid)) {
    model <- build_model(invalid[[id]])
    expect_null(model[["plan"]]$cache)
    expect_identical(check_model(model, for_simulation = FALSE), model)
    readiness <- expect_error(check_model(model), class = "end_input_error")
    expect_identical(readiness$id, id)
    simulation <- expect_error(simulate_model(model, 0.5, 0:1), class = "end_input_error")
    expect_identical(simulation$id, id)
  }
})

test_that("zero carrying capacity is valid for a producer with zero growth", {
  model <- build_model(default_model(species("alga"), food_web(matrix(FALSE, 1L, 1L)),
                                     logistic_growth(growth_rate = 0, carrying_capacity = 0),
                                     mortality(0), metabolism(0)))
  expect_identical(check_model(model), model)
  run <- simulate_model(model, initial = 0.5, times = 0:2)
  # With no growth or losses the exact biomass is the initial value.
  expect_identical(unname(biomass_matrix(run)[, "alga"]), rep(0.5, 3L))
})

test_that("rates must realise to finite values before a model can be simulated", {
  web <- food_web(list(grazer = "alga"))
  base <- model_spec(web, body_mass(c(grazer = 1, alga = 2)), metabolic_class("all_invertebrates"))
  rate <- function(a) growth_rate(allometry(producer = c(a = a, b = 2)))
  valid <- build_model(base + rate(2))
  expect_identical(model_property(valid, "growth_rate"), c(grazer = 0, alga = 8))
  overflow <- expect_error(build_model(base + rate(1e308)), class = "end_input_error")
  expect_identical(overflow$id, "growth_rate")
  warm <- base + temperature(0)
  expect_identical(model_property(build_model(warm), "temperature"), 0)
  thermal <- expect_error(simulate_model(warm + growth_rate("binzer2016"), 0.5, 0:1),
                          class = "end_input_error")
  expect_identical(thermal$id, "growth_rate")
})
