test_that("both solvers reproduce the entire Julia grazer-alga trajectory", {
  reference <- function(file) utils::read.csv(test_path("fixtures", "alga-grazer", file))
  species_data <- reference("species.csv")
  links <- reference("feeding.csv")
  trajectory <- reference("trajectory.csv")
  labels <- species_data$species
  initial <- setNames(species_data$initial, labels)
  expected <- as.matrix(trajectory[labels])
  model <- build_model(model_spec(
    species(labels), food_web(links),
    logistic_growth(growth_rate = species_data$growth_rate,
                    carrying_capacity = species_data$carrying_capacity),
    bioenergetic_response(efficiency = links$efficiency,
                          maximum_consumption = species_data$maximum_consumption,
                          hill_exponent = 1, consumers_preferences = links$preference,
                          intraspecific_interference = species_data$intraspecific_interference,
                          half_saturation_density = species_data$half_saturation_density),
    metabolism(species_data$metabolism), mortality(species_data$mortality)
  ))
  expect_identical(trajectory$time, seq(0, 80, by = 0.25))
  expect_equal(reference_rates(model, initial), c(alga = 0.17, grazer = 0.02), tolerance = 1e-14)
  fixed <- model_recipe(model)

  for (request in c("auto", "grouped", "sparse")) {
    choice <- select_backend(model[["plan"]], request)
    slope <- native_rates(model[["plan"]], initial, pointer = choice$pointer)
    expect_identical(names(slope), labels)
    expect_true(all(abs(slope - c(0.17, 0.02)) <= 1e-14))
    for (method in c("lsodar", "radau")) {
      control <- solver_control(method = method, rtol = 1e-8, atol = 1e-10)
      run <- simulate_model(model, initial, trajectory$time, solver = control, extinction = NULL,
                            backend = request)
      reordered <- simulate_model(fixed, rev(initial), trajectory$time, solver = control,
                                  extinction = NULL, backend = request)
      for (result in list(run, reordered)) {
        expect_gt(result$native_calls[["rhs"]], 0)
        expect_identical(backend_info(result)$effective, if (request == "auto") "grouped" else request)
        observed <- biomass_matrix(result)
        expect_s3_class(result, "end_solution")
        expect_identical(result$status, "completed")
        expect_identical(result$time, trajectory$time)
        expect_identical(result$solver, control)
        expect_identical(dim(observed), c(321L, 2L))
        expect_identical(colnames(observed), labels)
        expect_identical(observed[1, ], initial)
        expect_true(all(is.finite(observed)))
        expect_true(all(abs(observed - expected) <= 2e-7 + 1e-6 * abs(expected)),
                    info = paste(request, method))
      }
      expect_identical(biomass_matrix(reordered), biomass_matrix(run))
    }
  }
})

test_that("a species called time is kept separate from solver times", {
  empty_web <- food_web(data.frame(consumer = character(), resource = character()))
  spec <- default_model(species("time"), empty_web, growth_rate(0), metabolism(0), mortality(1))
  times <- c(-1, 0, 1)
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(spec, 2, times, solver = solver_control(method = method),
                          extinction = NULL)
    biomass <- biomass_matrix(run)
    expect_identical(run$time, times)
    expect_identical(dim(biomass), c(3L, 1L))
    expect_identical(colnames(biomass), "time")
    # Pure mortality at rate 1 gives B(t) = B(start) * exp(-(t - start)).
    expect_true(all(abs(biomass[, 1L] - 2 * exp(-(times - times[1L]))) <= 2e-7))
  }
})

test_that("a truncated integration yields a diagnostic error rather than a partial solution", {
  empty_web <- food_web(data.frame(consumer = character(), resource = character()))
  model <- build_model(default_model(species("alga"), empty_web, growth_rate(0),
                                     metabolism(0), mortality(1)))
  for (method in c("lsodar", "radau")) {
    # One internal step limited to 0.01 cannot reach the next requested date.
    solver <- solver_control(method = method, options = list(hmax = 0.01, maxsteps = 1L))
    error <- tryCatch(simulate_model(model, 1, c(0, 1, 2), solver = solver, extinction = NULL),
                      end_solver_error = identity)
    expect_s3_class(error, "end_solver_error")
    expect_identical(error$engine, "deSolve")
    expect_identical(error$method, method)
    expect_length(error$last_time, 1L)
    expect_true(is.finite(error$last_time) && error$last_time >= 0 && error$last_time < 1)
  }
})

test_that("simulation requires complete, nonnegative initial biomasses and an increasing grid", {
  spec <- default_model(food_web(data.frame(consumer = "grazer", resource = "alga")))
  model <- build_model(spec)
  expect_error(simulate_model(model, c(alga = 1), c(0, 1), extinction = NULL),
               class = "end_input_error")
  expect_error(simulate_model(model, c(alga = 1, alga = 2), c(0, 1), extinction = NULL),
               class = "end_input_error")
  expect_error(simulate_model(model, c(-1, 2), c(0, 1), extinction = NULL),
               class = "end_input_error")
  expect_error(simulate_model(model, 1, c(0, 1, 1), extinction = NULL),
               class = "end_input_error")
  expect_error(solver_control(method = "unknown"), class = "end_input_error")
})
