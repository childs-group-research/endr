test_that("specifications and built models agree on a nonzero-start observation grid", {
  spec <- model_spec(species(c("alga", "grazer")), food_web(list(grazer = "alga")),
                     nutrient_intake(c("P", "N"), growth_rate = 0, turnover = 0.5, supply = 2),
                     linear_response(efficiency = 1, consumption_rate = 0),
                     metabolism(0), mortality(c(0, 0.25)))
  model <- build_model(spec)
  times <- c(-2, -1.9, 0, 1)
  elapsed <- times - times[1L]
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, rtol = 1e-10, atol = 1e-12,
                            options = list(hini = 0.001, hmax = 0.2, maxsteps = 1000L))
    # Equal initial values broadcast across each independent compartment.
    # The grazer decays by mortality alone; nutrients relax towards supply.
    from_spec <- simulate_model(spec, 1, times, nutrients = 4, solver = solver)
    from_model <- simulate_model(model, c(grazer = 1, alga = 1), times,
                                 nutrients = c(N = 4, P = 4), solver = solver)
    expect_identical(from_spec$time, times)
    expect_identical(from_spec$solver, solver)
    expect_identical(biomass_matrix(from_spec), biomass_matrix(from_model))
    expect_identical(nutrient_matrix(from_spec), nutrient_matrix(from_model))
    expect_equal(biomass_matrix(from_spec)[, "alga"], rep(1, 4L), tolerance = 1e-12)
    expect_true(all(abs(biomass_matrix(from_spec)[, "grazer"] - exp(-0.25 * elapsed)) < 1e-8))
    expect_true(all(abs(nutrient_matrix(from_spec)[, "P"] - (2 + 2 * exp(-0.5 * elapsed))) < 1e-7))
  }
})

test_that("solver controls reject invalid options, tolerance vectors and callback arguments", {
  for (value in list(0, -1, NA_real_, Inf, numeric(), c(1, 2), matrix(1), TRUE)) {
    expect_error(solver_control(rtol = value), class = "end_input_error")
    expect_error(solver_control(atol = value), class = "end_input_error")
  }
  for (options in list(list(hin = 0.1), list(1), list(hmax = 1, hmax = 1),
                       list(hini = -1), list(hmax = 0), list(maxsteps = 1.5),
                       list(maxsteps = as.double(.Machine$integer.max) + 1))) {
    expect_error(solver_control(options = options), class = "end_input_error")
  }
  expect_error(solver_control(engine = "desolve"), class = "end_input_error")
  expect_error(solver_control(method = "lsod"), class = "end_input_error")
  web <- food_web(list(grazer = "alga"))
  sim <- default_model(web)
  for (grid in list(1, c(0, Inf), c(0, NA_real_), c(2, 1), c(1, 1), matrix(0:1))) {
    expect_error(simulate_model(sim, 1, grid), class = "end_input_error")
  }
  for (args in list(list(callback = identity), list(saveat = 0.1), list(hmax = 1),
                    list(solve = solver_control()), list(events = list(identity)))) {
    expect_error(do.call(simulate_model, c(list(sim, 1, 0:1), args)), class = "end_input_error")
  }
  error <- expect_error(simulate_model(model_spec(web), 1, 0:1), class = "end_incomplete_model")
  expect_setequal(error$missing, c("functional_response", "producer_growth", "metabolism", "mortality"))
})

test_that("negative solver output is clipped only within absolute tolerance", {
  # A constant test effect gives B(t) = B(0) - t. Choose the starting
  # biomass so its final value is predictably on either side of -atol.
  model <- default_model(food_web(list(kelp = character(), alga = character())),
                         growth_rate(0), mortality(0), metabolism(0),
                         competition_layer(list(kelp = "alga"),
                                           functional_form = function(x, dx) -1))
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, atol = 1e-4)
    near <- simulate_model(model, 1 - 1e-5, 0:1, solver = solver, extinction = NULL)
    expect_identical(biomass_matrix(near)[2L, ], c(kelp = 0, alga = 0))
    error <- expect_error(simulate_model(model, 1 - 1e-3, 0:1, solver = solver, extinction = NULL),
                          class = "end_solver_error")
    expect_identical(error$method, method)
    expect_identical(error$last_time, 0)
  }
})

test_that("an unrepresentable trajectory yields a solver diagnostic", {
  # B(t) = 1 + 1e308 * t overflows before the requested final observation.
  model <- default_model(food_web(list(kelp = character(), alga = character())),
                         growth_rate(0), mortality(0), metabolism(0),
                         competition_layer(list(kelp = "alga"),
                                           functional_form = function(x, dx) 1e308))
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, options = list(hini = 0.1, maxsteps = 100L))
    error <- expect_error(simulate_model(model, 1, 0:2, solver = solver, extinction = NULL),
                          class = "end_solver_error")
    expect_identical(error$method, method)
    expect_true(is.finite(error$last_time) && error$last_time < 2)
    expect_true(nzchar(error$backend_message))
  }
})
