one_alga_nutrient_model <- function(law, death_rate = 0) {
  web <- food_web(matrix(FALSE, 1L, 1L, dimnames = list("alga", "alga")))
  build_model(model_spec(web, law, linear_response(efficiency = 1),
                         metabolism(0), mortality(death_rate)))
}

test_that("producer growth and nutrient replacement balance at the guide equilibrium", {
  law <- nutrient_intake("N", growth_rate = 1, half_saturation = 1, supply = 5,
                         turnover = 0.25, concentration = 0.1)
  model <- one_alga_nutrient_model(law, death_rate = 0.5)
  expect_identical(check_model(model), model)
  plan <- model[["plan"]]
  state <- c(alga = 20, N = 1)
  flux <- biomass_fluxes(state, plan)
  expect_equal(flux$production, c(alga = 10), tolerance = 1e-14)
  expect_equal(flux$mortality, c(alga = 10), tolerance = 1e-14)
  expect_equal(flux$nutrient_supply_flux, c(N = 1), tolerance = 1e-14)
  expect_equal(flux$nutrient_uptake, c(N = 1), tolerance = 1e-14)
  expect_equal(biomass_rates(0, state, plan), c(alga = 0, N = 0), tolerance = 1e-14)
  # The v0.3.2 regression starts away from equilibrium and checks both
  # final abundances at t = 2000 with a relative tolerance of 1e-4.
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(model, 1, c(0, 50, 200, 2000), nutrients = 5,
                          solver = solver_control(method = method))
    expect_true(abs(biomass_matrix(run)[4L, "alga"] - 20) <= 20 * 1e-4)
    expect_true(abs(nutrient_matrix(run)[4L, "N"] - 1) <= 1e-4)
  }
})

test_that("each producer's limiting nutrient determines growth and uptake", {
  labels <- c("alga", "grazer", "reed", "fish", "moss")
  plants <- c("alga", "reed", "moss")
  dims <- list(plants, c("N", "P"))
  half <- matrix(c(6, 0, 0, 1, 2, 3), nrow = 3, byrow = TRUE, dimnames = dims)
  content <- matrix(c(0, 0.5, 0.25, 1, 0.5, 0.25), nrow = 3, byrow = TRUE, dimnames = dims)
  law <- nutrient_intake(c("N", "P"), growth_rate = c(alga = 2, reed = 1, moss = 0.5),
                         half_saturation = half, concentration = content,
                         turnover = c(N = 0.5, P = 0.25), supply = c(N = 1, P = 7))
  model <- build_model(model_spec(species(labels), food_web(list(grazer = "alga", fish = "grazer")),
                                  law, linear_response(efficiency = 0.5,
                                      consumption_rate = c(grazer = 0.5, fish = 0.25)),
                                  metabolism(0.125), mortality(0.25)))
  expect_identical(check_model(model), model)
  state <- c(alga = 2, grazer = 1, reed = 4, fish = 2, moss = 3, N = 2, P = 3)
  plan <- model[["plan"]]
  flux <- biomass_fluxes(state, plan)

  # N limits the alga to 1/4 even though its N content is zero. P limits
  # the reed to 3/4. Both nutrients limit moss growth equally at 1/2.
  expect_equal(flux$production, c(alga = 1, grazer = 0, reed = 3, fish = 0, moss = 0.75),
               tolerance = 0)
  expect_equal(flux$gain, c(alga = 0, grazer = 0.5, reed = 0, fish = 0.25, moss = 0),
               tolerance = 0)
  expect_equal(flux$loss, c(alga = 1, grazer = 0.5, reed = 0, fish = 0, moss = 0),
               tolerance = 0)
  # Nutrient uptake uses gross production before grazing, metabolism or death.
  expect_equal(flux$nutrient_uptake, c(N = 1.125, P = 3.6875), tolerance = 0)
  expect_equal(flux$nutrient_supply_flux, c(N = -0.5, P = 1), tolerance = 0)
  expect_equal(flux$nutrient_derivative, c(N = -1.625, P = -2.6875), tolerance = 0)
  expected <- c(alga = -0.75, grazer = -0.375, reed = 1.5, fish = -0.5, moss = -0.375,
                N = -1.625, P = -2.6875)
  expect_equal(biomass_rates(0, state, plan), expected, tolerance = 0)
})

test_that("an empty nutrient pool halts growth even at zero half-saturation", {
  law <- nutrient_intake(c("N", "P"), growth_rate = 2, half_saturation = 0,
                         turnover = c(N = 0.5, P = 0), supply = 4, concentration = 0.25)
  plan <- one_alga_nutrient_model(law)[["plan"]]
  # P is fully saturating. N contributes zero at 0/0 and one as soon as N > 0.
  expect_equal(biomass_rates(0, c(alga = 3, N = 0, P = 1), plan),
               c(alga = 0, N = 2, P = 0), tolerance = 0)
  expect_equal(biomass_rates(0, c(alga = 3, N = 0.5, P = 1), plan),
               c(alga = 6, N = 0.25, P = -1.5), tolerance = 0)
})

test_that("depletion at zero half-saturation retains the last valid saved time", {
  law <- nutrient_intake(2, growth_rate = 2, half_saturation = 0, turnover = c(0.5, 0),
                         supply = 4, concentration = 0.25)
  spec <- default_model(species("plant"), food_web(matrix(FALSE, 1, 1)), law, metabolism(0), mortality(0))
  model <- build_model(spec)
  times <- seq(0, 2, by = 0.125)
  state <- setNames(c(1, 0, 1), c("plant", model[["plan"]]$nutrient_labels))
  expect_equal(unname(reference_rates(model, state)), c(0, 2, 0), tolerance = 0)
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method)
    reference <- expect_error(integrate_states(model, state, times, solver, extinction_control(),
                                                NULL, list(), native = NULL), class = "end_solver_error")
    expect_identical(reference$last_time, 0.75)
    for (request in c("auto", "grouped", "sparse")) {
      ptr <- select_backend(model[["plan"]], request)$pointer
      expect_equal(unname(native_rates(model[["plan"]], state, pointer = ptr)), c(0, 2, 0), tolerance = 0)
      for (input in list(spec, model)) {
        err <- expect_error(simulate_model(input, 1, times, nutrients = c(0, 1), solver = solver,
                                          backend = request), class = "end_solver_error")
        expect_identical(err$method, method)
        expect_identical(err$last_time, reference$last_time)
        expect_identical(err$backend_message, reference$backend_message)
      }
    }
  }
})

test_that("an initially empty nutrient pool recovers through supply over time", {
  law <- nutrient_intake("N", growth_rate = 1, half_saturation = 1, turnover = 0.5,
                         supply = 4, concentration = 0)
  model <- one_alga_nutrient_model(law)
  times <- c(0, 0.25, 1, 2)
  solution <- simulate_model(model, 2, times, nutrients = 0,
                             solver = solver_control(rtol = 1e-10, atol = 1e-12))
  # With zero draw on the pool, N(t) = 4(1 - exp(-t/2)) independently of biomass.
  expect_true(all(abs(nutrient_matrix(solution)[, "N"] - 4 * (1 - exp(-times / 2))) < 1e-8))
  expect_true(all(diff(biomass_matrix(solution)[, "alga"]) > 0))
})

test_that("an empty nutrient index is valid until simulation readiness is checked", {
  model <- one_alga_nutrient_model(nutrient_intake(0, growth_rate = 1))
  expect_identical(check_model(model, for_simulation = FALSE), model)
  expect_identical(model$nutrients$number, 0L)
  expect_error(check_model(model), "at least one nutrient", class = "end_input_error")
})
