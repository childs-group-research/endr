stationary_event_model <- function() {
  labels <- c("time", "alga")
  build_model(default_model(species(labels), food_web(matrix(FALSE, 2L, 2L)),
                            growth_rate(0), metabolism(0), mortality(0)))
}

test_that("callbacks run once at each scheduled time and observations contain the post-update states", {
  built <- stationary_event_model()
  dates <- c(2, 2.5, 3, 4)
  for (method in c("lsodar", "radau")) {
    calls <- numeric()
    observed <- numeric()
    add <- function(time, state, model) {
      expect_identical(model, built)
      expect_identical(names(state), c("species", "nutrients"))
      expect_identical(names(state$species), c("time", "alga"))
      expect_identical(unname(state$nutrients), numeric())
      calls <<- c(calls, time)
      observed <<- c(observed, state$species[["time"]])
      # Initial equality removes alga before the first callback.
      expect_identical(state$species[["alga"]], 0)
      state$species["time"] <- state$species["time"] + 1
      state$species <- rev(state$species)
      state
    }
    double <- function(time, state, model) {
      calls <<- c(calls, time)
      observed <<- c(observed, state$species[["time"]])
      state$species["time"] <- 2 * state$species["time"]
      state
    }
    events <- list(state_event(c(2, 2.25, 3, 4), add), state_event(3, double))
    run <- simulate_model(built, initial = c(1, 0.25), times = dates, events = events,
                          extinction = extinction_control(0.25), solver = solver_control(method = method))
    expect_identical(run$time, dates)
    expect_identical(calls, c(2, 2.25, 3, 3, 4))
    expect_identical(observed, c(1, 2, 3, 4, 8))
    expect_identical(unname(biomass_matrix(run)[, "time"]), c(2, 3, 8, 9))
    expect_true(all(biomass_matrix(run)[, "alga"] == 0))
    expect_identical(extinctions(run), data.frame(index = 2L, species = "alga", time = 2, cause = "initial"))
  }
})

test_that("a coincident threshold crossing precedes interventions in declaration order", {
  web <- species(c("alga", "snail", "kelp")) + food_web(list(snail = "alga"))
  # The snail consumes one unit of alga per time and has zero efficiency.
  # Alga reaches its threshold of 0.5 at t = 0.5 exactly.
  spec <- model_spec(web, logistic_growth(growth_rate = 0), mortality(0), metabolism(0),
                     classic_response(body_mass = 1, efficiency = 0, attack_rate = 1,
                                      handling_time = 0, hill_exponent = 0))
  for (method in c("lsodar", "radau")) {
    seen <- list()
    thin <- function(time, state, model) {
      seen[[length(seen) + 1L]] <<- state$species
      state$species["kelp"] <- 0.2
      state
    }
    double <- function(time, state, model) {
      seen[[length(seen) + 1L]] <<- state$species
      state$species["snail"] <- 2 * state$species["snail"]
      state
    }
    run <- simulate_model(spec, 1, c(0, 0.5, 1), extinction = extinction_control(c(0.5, 0, 0.25)),
                          events = list(state_event(0.5, thin), state_event(0.5, double)),
                          solver = solver_control(method = method))
    expect_identical(seen, list(c(alga = 0, snail = 1, kelp = 1), c(alga = 0, snail = 1, kelp = 0)))
    expect_identical(biomass_matrix(run)[2L, ], c(alga = 0, snail = 2, kelp = 0))
    expect_identical(biomass_matrix(run)[3L, ], biomass_matrix(run)[2L, ])
    records <- extinctions(run)
    expect_identical(records$species, c("alga", "kelp"))
    expect_identical(records$cause, c("threshold", "intervention"))
    expect_true(all(abs(records$time - 0.5) < 1e-7))
  }
})

test_that("interventions preserve nutrient coordinates and recovery after a pulse to zero", {
  labels <- c("reed", "alga")
  model <- build_model(default_model(species(labels), food_web(matrix(FALSE, 2L, 2L)),
                                     nutrient_intake(c("time", "P"), growth_rate = 0, concentration = 0,
                                                     supply = c(2, 3), turnover = c(0.5, 0)),
                                     mortality(0), metabolism(0)))
  reset <- function(time, state, model) {
    expect_identical(names(state$nutrients), c("time", "P"))
    expect_identical(names(state$species), labels)
    list(species = c(alga = 0, reed = 3), nutrients = c(P = 7, time = 0))
  }
  dates <- c(0, 0.5, 1, 2)
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(model, 1, dates, nutrients = c(time = 2, P = 3),
                          events = list(state_event(0.5, reset)),
                          solver = solver_control(method = method, rtol = 1e-9, atol = 1e-12))
    expect_identical(run$time, dates)
    expect_identical(unname(biomass_matrix(run)[, "reed"]), c(1, 3, 3, 3))
    expect_identical(unname(biomass_matrix(run)[, "alga"]), c(1, 0, 0, 0))
    expect_identical(unname(nutrient_matrix(run)[, "P"]), c(3, 7, 7, 7))
    expected <- c(2, 2 * (1 - exp(-0.5 * (dates[-1L] - 0.5))))
    expect_true(all(abs(nutrient_matrix(run)[, "time"] - expected) < 1e-7))
    expect_identical(extinctions(run), data.frame(index = 2L, species = "alga", time = 0.5,
                                                 cause = "intervention"))
  }
})

test_that("explicit zero removals are permanent when threshold detection is disabled", {
  model <- stationary_event_model()
  reduce <- function(time, state, model) {
    state$species <- c(time = 1e-15, alga = 0)
    state
  }
  restore <- function(time, state, model) {
    state$species["alga"] <- 1
    state
  }
  first <- state_event(1, reduce)
  run <- simulate_model(model, 1, 0:2, events = list(first), extinction = NULL)
  expect_identical(biomass_matrix(run)[3L, ], c(time = 1e-15, alga = 0))
  expect_identical(extinctions(run), data.frame(index = 2L, species = "alga", time = 1, cause = "intervention"))
  for (date in c(1, 1.5, 2)) {
    expect_error(simulate_model(model, 1, 0:2, events = list(first, state_event(date, restore)),
                                extinction = NULL), class = "end_input_error")
  }
  expect_error(simulate_model(model, c(1, 0), 0:2, events = list(state_event(0, restore))),
               class = "end_input_error")
  # A revoked update cannot alter the model or a previous successful run.
  expect_identical(biomass_matrix(run)[3L, ], c(time = 1e-15, alga = 0))
})

test_that("event schedules require finite ordered times, update functions and in-range event objects", {
  model <- stationary_event_model()
  keep <- function(time, state, model) state
  for (invalid in list(c(1, 0), c(0.5, 0.5), NA_real_, NaN, Inf, c(0, -Inf), matrix(0), "1", TRUE)) {
    expect_error(state_event(invalid, keep), class = "end_input_error")
  }
  expect_error(state_event(0, 1), class = "end_input_error")
  for (bad in list(list(state_event(-0.01, keep)), list(state_event(2.01, keep)),
                   list(state_event(c(0.5, 2.01), keep)), list(keep), state_event(1, keep), 1)) {
    expect_error(simulate_model(model, 1, 0:2, events = bad), class = "end_input_error")
  }
  never <- function(time, state, model) stop("No event was scheduled")
  run <- simulate_model(model, 1, 0:2, events = list(state_event(numeric(), never)))
  expect_identical(biomass_matrix(run), biomass_matrix(simulate_model(model, 1, 0:2, events = list())))
})

test_that("an update must return both named compartments with every finite nonnegative state", {
  model <- stationary_event_model()
  good <- list(species = c(time = 1, alga = 1), nutrients = numeric())
  returned <- list(NULL, good$species, list(species = good$species),
                   list(species = good$species, pools = numeric()), c(good, list(extra = 3)),
                   list(species = good$species, species = numeric()),
                   list(species = good$species, nutrients = c(N = 1)))
  for (species in list(c(time = 1), c(time = 1, other = 2), c(time = 1, time = 2),
                       c(1, 2), c(time = 1, 2), c(time = -1, alga = 2), c(time = Inf, alga = 2),
                       c(time = NA_real_, alga = 2), matrix(1:2), c(time = "1", alga = "2"))) {
    returned <- c(returned, list(list(species = species, nutrients = numeric())))
  }
  for (result in returned) {
    bad <- state_event(0.5, function(time, state, model) result)
    expect_error(simulate_model(model, 1, 0:1, events = list(bad)), class = "end_input_error")
  }
  mixed <- default_model(food_web(matrix(FALSE, 1L, 1L)), nutrient_intake(c("N", "P"), growth_rate = 0))
  for (nutrients in list(c(2, 3), c(N = 2), c(N = 1, P = -1), c(N = 1, P = Inf), c(N = 1, N = 2))) {
    bad <- state_event(0, function(time, state, model) {
      state$nutrients <- nutrients
      state
    })
    expect_error(simulate_model(mixed, 1, 0:1, nutrients = 1, events = list(bad)), class = "end_input_error")
  }
})
