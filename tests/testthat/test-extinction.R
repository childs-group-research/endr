extinction_decay <- function(labels, deaths) {
  default_model(species(labels), food_web(matrix(FALSE, length(labels), length(labels))),
                logistic_growth(growth_rate = 0), metabolism(0), mortality(deaths))
}

empty_extinction_records <- function() {
  data.frame(index = integer(), species = character(), time = double(), cause = character())
}

test_that("downward extinction time is independent of the observation grid for both solvers", {
  model <- build_model(extinction_decay("alga", 1))
  for (method in c("lsodar", "radau")) {
    control <- solver_control(method = method, rtol = 1e-8, atol = 1e-14)
    for (times in list(c(0, 1, 2), seq(0, 2, 0.125))) {
      run <- simulate_model(model, initial = 1, times = times, solver = control,
                            extinction = extinction_control(0.5))
      records <- extinctions(run)
      expect_identical(run$time, times)
      expect_identical(names(records), c("index", "species", "time", "cause"))
      expect_identical(records$index, 1L)
      expect_identical(records$species, "alga")
      expect_identical(records$cause, "threshold")
      expect_type(records$time, "double")
      expect_lt(abs(records$time - log(2)), 1e-7)
      before <- times < log(2)
      observed <- as.numeric(biomass_matrix(run))
      expect_true(all(abs(observed[before] - exp(-times[before])) < 1e-7))
      expect_true(all(observed[!before] == 0))
      expect_identical(extinctions(run, date = 0), empty_extinction_records())
      expect_identical(extinctions(run, date = records$time), records)
    }
    continuous <- simulate_model(model, 1, c(0, 1, 2), solver = control, extinction = NULL)
    expect_equal(as.numeric(biomass_matrix(continuous)), exp(-c(0, 1, 2)), tolerance = 1e-7)
    expect_identical(extinctions(continuous), empty_extinction_records())
  }
})

test_that("named thresholds distinguish initial equality, positive survivors and exact zeros", {
  labels <- c("small", "equal", "zero", "live")
  spec <- extinction_decay(labels, 0)
  initial <- c(live = 0.2, zero = 0, equal = 0.5, small = 0.1)
  thresholds <- c(equal = 0.5, live = 0.1, small = 0.2, zero = 0)
  records <- data.frame(index = 1:3, species = labels[1:3], time = rep(2.5, 3L), cause = rep("initial", 3L))
  for (threshold in list(thresholds, unname(thresholds[labels]))) {
    run <- simulate_model(spec, initial, c(2.5, 4), extinction = extinction_control(threshold))
    expect_identical(extinctions(run), records)
    expect_identical(biomass_matrix(run)[1L, ], c(small = 0, equal = 0, zero = 0, live = 0.2))
    expect_identical(biomass_matrix(run)[2L, ], biomass_matrix(run)[1L, ])
  }
  disabled <- simulate_model(spec, initial, c(2.5, 4), extinction = NULL)
  expect_identical(extinctions(disabled), data.frame(index = 3L, species = "zero", time = 2.5, cause = "initial"))
  expect_identical(biomass_matrix(disabled)[1L, ], initial[labels])
  default <- simulate_model(spec, c(1e-13, 1e-12, 0, 1e-11), c(-3, -2))
  expect_identical(extinctions(default)$species, labels[1:3])
  expect_identical(extinctions(default)$time, rep(-3, 3L))
  for (date in list(NA_real_, Inf, c(2.5, 4), 2, 5, "3")) {
    expect_error(extinctions(disabled, date = date), class = "end_input_error")
  }
})

test_that("invalid threshold controls are rejected and verbose emits a message per extinction time", {
  spec <- extinction_decay(c("first", "second"), c(1, 1))
  for (bad in list(-1, NA_real_, Inf, c(-0.1, 0.5), c(1, NA_real_), numeric(), matrix(1), "0.5",
                   c(first = 0.5), c(first = 0.5, first = 1), c(first = 0.5, 1),
                   c(first = 0.5, unknown = 0.5), 1:3)) {
    expect_error(simulate_model(spec, 1, 0:1, extinction = extinction_control(bad)), class = "end_input_error")
  }
  for (flag in list(NA, 1L, "yes", c(TRUE, FALSE))) {
    expect_error(extinction_control(0.5, verbose = flag), class = "end_input_error")
  }
  for (verbose in c(FALSE, TRUE)) {
    messages <- character()
    run <- withCallingHandlers(simulate_model(spec, c(0, 1), 0:2, show_degenerated = FALSE,
                                              extinction = extinction_control(0.5, verbose = verbose)),
                               message = function(m) {
                                 messages <<- c(messages, conditionMessage(m))
                                 invokeRestart("muffleMessage")
                               })
    expect_identical(extinctions(run)$cause, c("initial", "threshold"))
    expect_length(messages, if (verbose) 2L else 0L)
  }
})

test_that("simultaneous crossings share a time, while nearby living species remain distinct", {
  labels <- c("first", "second", "later", "steady")
  spec <- extinction_decay(labels, c(1, 1, 1, 0))
  initial <- c(1, 2, exp(1e-5), 0.5 + 1e-11)
  threshold <- extinction_control(c(0.5, 1, 0.5, 0.5))
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, rtol = 1e-10, atol = 1e-13)
    run <- simulate_model(spec, initial, c(0, 0.4, 1), extinction = threshold, solver = solver)
    records <- extinctions(run)
    expect_identical(records$species, labels[1:3])
    expect_identical(records$index, 1:3)
    expect_identical(records$cause, rep("threshold", 3L))
    expect_identical(records$time[1L], records$time[2L])
    expect_true(all(abs(records$time - (log(2) + c(0, 0, 1e-5))) < 1e-7))
    expect_identical(extinctions(run, date = records$time[1])$index, 1:2)
    expect_identical(biomass_matrix(run)[3, ], c(first = 0, second = 0, later = 0, steady = initial[4]))
  }
})

test_that("a tangential touch followed by recovery is not a downward crossing", {
  # Clock biomass C(t) = 1.25 - t. The other producer receives pressure C
  # and has B' = 1 - 2C, hence B(t) = 0.25 + (t - 0.75)^2.
  web <- species(c("clock", "target")) + food_web(matrix(FALSE, 2, 2))
  form <- function(x, dx) if (dx == 0) -1 else 1 - 2 * dx
  spec <- default_model(web, logistic_growth(growth_rate = 0), classic_response(),
                        competition_layer(list(clock = "target"), functional_form = form),
                        metabolism(0), mortality(0))
  times <- c(0, 0.4, 0.75, 1)
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, rtol = 1e-11, atol = 1e-13)
    run <- simulate_model(spec, c(1.25, 0.8125), times, extinction = extinction_control(c(0, 0.25)),
                          solver = solver)
    expect_identical(extinctions(run), empty_extinction_records())
    expect_true(all(abs(biomass_matrix(run)[, "target"] - (0.25 + (times - 0.75)^2)) < 1e-8))
    # Raising the threshold produces an actual downward crossing. Positive
    # forcing after the minimum must not revive the now extinct target.
    crossed <- simulate_model(spec, c(1.25, 0.8125), times, extinction = extinction_control(c(0, 0.3)),
                              solver = solver)
    expect_lt(abs(extinctions(crossed)$time - (0.75 - sqrt(0.05))), 1e-7)
    expect_identical(unname(biomass_matrix(crossed)[3:4, "target"]), c(0, 0))
  }
})

test_that("a nutrient can recover from zero after the last producer is removed", {
  spec <- default_model(species("alga"), food_web(matrix(FALSE, 1, 1)),
                        nutrient_intake("N", growth_rate = 1, turnover = 0.5, supply = 1,
                                       concentration = 1, half_saturation = 1), metabolism(0), mortality(0))
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(spec, initial = 0.1, times = 0:3, nutrients = 0, extinction = extinction_control(0.2),
                          solver = solver_control(method = method, rtol = 1e-9, atol = 1e-13))
    expect_identical(extinctions(run), data.frame(index = 1L, species = "alga", time = 0, cause = "initial"))
    expect_true(all(biomass_matrix(run) == 0))
    expect_true(all(abs(as.numeric(nutrient_matrix(run)) - (1 - exp(-0.5 * (0:3)))) < 1e-7))
  }
})

test_that("a recorded sole prey contributes zero feeding at Hill exponents zero and one", {
  web <- species(c("prey", "consumer")) + food_web(list(consumer = "prey"))
  times <- c(0, 0.25, 1)
  # Parameters match the pinned Julia example. R zeros every feeding link
  # to a recorded extinction, including when threshold detection is disabled.
  for (h in 0:1) {
    classic <- classic_response(body_mass = 1, attack_rate = 1, handling_time = 0, efficiency = 1, hill_exponent = h)
    bio <- bioenergetic_response(maximum_consumption = 4, half_saturation_density = 0.5, efficiency = 1,
                                 hill_exponent = h)
    for (id in c("classic", "bio")) {
      response <- if (id == "classic") classic else bio
      spec <- model_spec(web, logistic_growth(growth_rate = 0), response,
                         metabolism(c(0, if (id == "classic") 0 else 1)), mortality(0))
      run <- simulate_model(spec, c(0, 1), times, extinction = NULL)
      expected <- if (id == "classic") rep(1, length(times)) else exp(-times)
      expect_true(all(biomass_matrix(run)[, "prey"] == 0))
      expect_true(all(abs(biomass_matrix(run)[, "consumer"] - expected) < 1e-7))
      expect_identical(extinctions(run)$species, "prey")
    }
  }
})

test_that("zero-Hill feeding excludes extinct prey from denominators and keeps surviving preferences", {
  labels <- c("dead", "live", "grazer")
  web <- species(labels) + food_web(list(grazer = c("dead", "live")))
  preference <- data.frame(consumer = "grazer", resource = c("dead", "live"), value = c(0.75, 0.25))
  classic <- classic_response(body_mass = 1, attack_rate = 4, handling_time = 1, efficiency = 0.5,
                              hill_exponent = 0, consumers_preferences = preference)
  bio <- bioenergetic_response(maximum_consumption = 10, half_saturation_density = 2, efficiency = 0.5,
                               hill_exponent = 0, consumers_preferences = preference)
  times <- c(0, 0.5, 1)
  for (id in c("classic", "bio")) {
    response <- if (id == "classic") classic else bio
    metabolism_rate <- if (id == "classic") 0 else 0.5
    model <- build_model(model_spec(web, response, logistic_growth(growth_rate = 0), mortality(0),
                                    metabolism(c(0, 0, metabolism_rate))))
    # Classic F = (4*0.25)/(1+4*0.25) = 1/2. Bioenergetic F = 0.25/(1+0.25)
    # = 1/5, giving net per-capita consumer gain 0.5*(10/5 - 1) = 0.5.
    gain <- if (id == "classic") 0.25 else 0.5
    loss_ratio <- if (id == "classic") 2 else 4
    for (method in c("lsodar", "radau")) {
      run <- simulate_model(model, c(0, 12, 1), times, solver = solver_control(method = method))
      biomass <- biomass_matrix(run)
      expect_true(all(biomass[, "dead"] == 0))
      expect_true(all(abs(biomass[, "grazer"] - exp(gain * times)) < 1e-7))
      expect_true(all(abs(biomass[, "live"] - (12 - loss_ratio * expm1(gain * times))) < 5e-7))
      expect_identical(extinctions(run)$species, "dead")
    }
    expect_identical(as.numeric(model$consumers$preferences["grazer", c("dead", "live")]), c(0.75, 0.25))
    expect_true(all(as.matrix(model$trophic$matrix)["grazer", c("dead", "live")]))
  }
})

test_that("a zero threshold at the final endpoint records extinction and returns the post-event state", {
  spec <- model_spec(species(c("alga", "snail")), food_web(list(snail = "alga")),
                     logistic_growth(growth_rate = 0), metabolism(0), mortality(0),
                     classic_response(body_mass = 1, attack_rate = 1, handling_time = 0,
                                      efficiency = 0, hill_exponent = 0))
  # A constant snail removes one unit per time from its only prey until the
  # alga reaches zero, exactly at the last requested observation.
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(spec, c(1, 1), c(0, 0.4, 1), extinction = extinction_control(0),
                          solver = solver_control(method = method))
    expect_identical(extinctions(run)$species, "alga")
    expect_identical(extinctions(run)$cause, "threshold")
    expect_lt(abs(extinctions(run)$time - 1), 1e-7)
    expect_identical(biomass_matrix(run)[3, ], c(alga = 0, snail = 1))
  }
})

test_that("feeding switches to the surviving prey at the crossing within a saved interval", {
  web <- species(c("alga", "reed", "snail")) + food_web(list(snail = c("alga", "reed")))
  preference <- data.frame(consumer = "snail", resource = c("alga", "reed"), value = c(0.75, 0.25))
  spec <- model_spec(web, logistic_growth(growth_rate = 0), metabolism(0), mortality(0),
                     classic_response(body_mass = 1, attack_rate = 4, handling_time = 1, efficiency = 0,
                                      hill_exponent = 0, consumers_preferences = preference))
  # With two prey, the fixed grazer eats the alga at 3/5 and the reed at
  # 1/5. After alga extinction at time 0.5 the reed loss rate becomes 1/2.
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(spec, c(0.4, 4, 1), c(0, 1), extinction = extinction_control(0.1),
                          solver = solver_control(method = method))
    expect_identical(extinctions(run)$species, "alga")
    expect_lt(abs(extinctions(run)$time - 0.5), 1e-7)
    expect_equal(biomass_matrix(run)[2L, ], c(alga = 0, reed = 3.65, snail = 1), tolerance = 1e-7)
  }
})

test_that("a crossing too close to advance the solver clock raises a diagnostic", {
  model <- extinction_decay("alga", 1)
  # The analytic crossing occurs less than half a floating-point time step
  # after t = 10. A terminal root cannot be distinguished from the restart.
  for (method in c("lsodar", "radau")) {
    error <- tryCatch(simulate_model(model, 1 + 2 * .Machine$double.eps, c(10, 11),
                                     extinction = extinction_control(1),
                                     solver = solver_control(method = method)),
                      end_solver_error = identity)
    expect_s3_class(error, "end_solver_error")
    expect_identical(error$method, method)
    expect_identical(error$last_time, 10)
  }
})
