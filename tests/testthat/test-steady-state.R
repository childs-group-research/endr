steady_test_model <- function(labels = "alga", deaths = 0) {
  build_model(default_model(species(labels), food_web(matrix(FALSE, length(labels), length(labels))),
                            growth_rate(0), metabolism(0), mortality(deaths)))
}

test_that("steady-state control validates its tolerances and consecutive observation count", {
  for (args in list(list(atol = -1), list(rtol = -1), list(atol = NA_real_), list(rtol = Inf),
                    list(atol = c(1, 1)), list(rtol = matrix(1)), list(atol = TRUE),
                    list(atol = 0, rtol = 0), list(consecutive = 0), list(consecutive = -1L),
                    list(consecutive = 1.5), list(consecutive = c(1L, 2L)), list(consecutive = Inf),
                    list(consecutive = NA_integer_), list(consecutive = TRUE))) {
    expect_error(do.call(steady_state_control, args), class = "end_input_error")
  }
  spec <- steady_test_model()
  expect_error(simulate_model(spec, 1, 0:1, steady_state = TRUE), class = "end_input_error")
  expect_error(simulate_model(spec, 1, 0:1, steady_state = list(atol = 1)), class = "end_input_error")
})

test_that("steady stopping counts requested observations after the start and truncates every projection", {
  model <- steady_test_model()
  dates <- c(5, 5.25, 8, 17, 42)
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method)
    run <- simulate_model(model, 3, dates, solver = solver, steady_state = steady_state_control())
    expect_identical(run$status, "steady_state")
    expect_identical(run$time, dates[1:4])
    expect_identical(dim(biomass_matrix(run)), c(4L, 1L))
    expect_identical(dim(nutrient_matrix(run)), c(4L, 0L))
    expect_identical(as.numeric(biomass_matrix(run)), rep(3, 4L))
    expect_error(extinctions(run, date = 42), class = "end_input_error")
    # With too few observations to complete the consecutive count, a stationary
    # run still reports normal completion at the actual final date.
    short <- simulate_model(model, 3, dates[1:3], solver = solver, steady_state = steady_state_control())
    expect_identical(short$status, "completed")
    expect_identical(short$time, dates[1:3])
    on_last <- simulate_model(model, 3, dates[1:4], solver = solver, steady_state = steady_state_control())
    expect_identical(on_last$status, "steady_state")
    expect_identical(on_last$time, dates[1:4])
    ordinary <- simulate_model(model, 7, dates, solver = solver)
    expect_identical(ordinary$status, "completed")
    expect_identical(ordinary$time, dates)
    expect_identical(as.numeric(biomass_matrix(ordinary)), rep(7, 5L))
    expect_identical(as.numeric(biomass_matrix(run)), rep(3, 4L))
  }
})

test_that("the inclusive absolute and relative derivative bound is evaluated for each state", {
  decay <- steady_test_model(deaths = 1)
  two <- steady_test_model(c("large", "small"), c(0, 1))
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, rtol = 1e-10, atol = 1e-12)
    # B = 10 exp(-t). |B'| <= 0.2 + 0.5 B first holds on this grid at t=4.
    combined <- simulate_model(decay, 10, 0:7, solver = solver, extinction = NULL,
                               steady_state = steady_state_control(atol = 0.2, rtol = 0.5, consecutive = 2))
    expect_identical(combined$time, as.double(0:5))
    expect_identical(combined$status, "steady_state")
    # Per-capita mortality is exactly 1, so the relative-only bound at rtol=1
    # is equality. A stable large state cannot hide a smaller, changing state.
    equal <- simulate_model(two, c(1e6, 1), 0:3, solver = solver,
                            steady_state = steady_state_control(atol = 0, rtol = 1, consecutive = 1))
    expect_identical(equal$time, c(0, 1))
    strict <- simulate_model(two, c(1e6, 1), 0:3, solver = solver,
                             steady_state = steady_state_control(atol = 0, rtol = 0.5, consecutive = 1))
    expect_identical(strict$time, as.double(0:3))
    expect_identical(strict$status, "completed")
  }
})

test_that("a nonqualifying observation breaks a streak even without a discrete event", {
  web <- species(c("clock", "target")) + food_web(matrix(FALSE, 2L, 2L))
  # Clock = 5-t. Target slope equals 0.4, 2, 0.4 and 2/17 at dates 1:4.
  # The clock's absolute slope is exactly 1 at all four observations.
  form <- function(x, dx) if (dx == 0) -1 else 2 / (1 + 4 * (dx - 3)^2)
  model <- default_model(web, logistic_growth(growth_rate = 0), classic_response(), mortality(0), metabolism(0),
                         competition_layer(list(clock = "target"), functional_form = form))
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(model, c(5, 1), c(0:4, 4.5), solver = solver_control(method = method),
                          steady_state = steady_state_control(atol = 1, rtol = 0, consecutive = 2))
    expect_identical(run$status, "steady_state")
    expect_identical(run$time, as.double(0:4))
  }
})

test_that("dynamic nutrients can delay convergence after every species has gone extinct", {
  model <- default_model(species("alga"), food_web(matrix(FALSE, 1L, 1L)),
                         nutrient_intake(c("N", "P"), growth_rate = 0, turnover = c(0, 1), supply = c(1, 4)),
                         mortality(0), metabolism(0))
  for (method in c("lsodar", "radau")) {
    # P' = 4 exp(-t). At t=3 the derivative first falls below 0.3 on this grid.
    run <- simulate_model(model, 0, 0:6, nutrients = c(1, 0), solver = solver_control(method = method),
                          steady_state = steady_state_control(atol = 0.3, rtol = 0, consecutive = 2))
    expect_identical(run$status, "steady_state")
    expect_identical(run$time, as.double(0:4))
    expect_identical(dim(biomass_matrix(run)), c(5L, 1L))
    expect_identical(dim(nutrient_matrix(run)), c(5L, 2L))
    expect_true(all(abs(nutrient_matrix(run)[, "P"] - 4 * (1 - exp(-run$time))) < 2e-7))
    expect_identical(extinctions(run)$cause, "initial")
  }
})

test_that("the last pending intervention runs before counting stationary observations", {
  model <- steady_test_model()
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method)
    calls <- numeric()
    update <- function(time, state, model) {
      calls <<- c(calls, time)
      state$species <- state$species + 1
      state
    }
    events <- list(state_event(c(2.5, 4), update))
    run <- simulate_model(model, 1, 0:7, events = events, solver = solver,
                          steady_state = steady_state_control(consecutive = 2))
    expect_identical(calls, c(2.5, 4))
    expect_identical(run$time, as.double(0:5))
    expect_identical(run$status, "steady_state")
    expect_identical(as.numeric(biomass_matrix(run)), c(1, 1, 1, 2, 3, 3))
  }
})

test_that("steady checks use post-intervention rates and off-grid extinctions clear a partial count", {
  logistic <- default_model(species("alga"), food_web(matrix(FALSE, 1L, 1L)), logistic_growth(growth_rate = 1,
                            carrying_capacity = 1), mortality(0), metabolism(0))
  double <- state_event(2, function(time, state, model) {
    state$species <- state$species * 2
    state
  })
  decay <- steady_test_model(deaths = 1)
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method)
    # At the event B jumps from 1 to 2. The new slope is -2, exceeding
    # 0.1. At t=4 and t=5 the relaxed logistic curve qualifies.
    run <- simulate_model(logistic, 1, c(0, 1, 2, 4, 5, 6), events = list(double), solver = solver,
                          steady_state = steady_state_control(atol = 0.1, rtol = 0, consecutive = 2))
    expect_identical(run$status, "steady_state")
    expect_identical(run$time, c(0, 1, 2, 4, 5))
    expect_identical(unname(biomass_matrix(run)[3L, "alga"]), 2)
    # The decay qualifies at t=1 but its extinction at t=1.5 resets the counter.
    # The off-grid crossing is not a qualifying observation; t=2 and 3 are.
    reset <- simulate_model(decay, 1, 0:5, solver = solver, extinction = extinction_control(exp(-1.5)),
                            steady_state = steady_state_control(atol = 2, rtol = 0, consecutive = 2))
    expect_identical(reset$status, "steady_state")
    expect_identical(reset$time, as.double(0:3))
    expect_lt(abs(extinctions(reset)$time - 1.5), 1e-7)
    expect_identical(as.numeric(biomass_matrix(reset)[3:4, ]), c(0, 0))
  }
})
