test_that("classic feeding shares handling time across prey and assimilates gross removals", {
  labels <- c("alga", "fish", "reed")
  links <- data.frame(consumer = c("fish", "fish"), resource = c("alga", "reed"))
  weights <- function(values) transform(links, value = values)
  model <- build_model(model_spec(
    species(labels), food_web(links),
    logistic_growth(growth_rate = c(alga = 0.8, reed = 0.4), carrying_capacity = 2),
    classic_response(body_mass = c(reed = 2, fish = 2.5, alga = 1),
                     efficiency = weights(c(0.6, 0)), hill_exponent = 2,
                     consumers_preferences = weights(c(0.25, 0.75)),
                     intraspecific_interference = 0.4,
                     handling_time = weights(c(0.5, 0.2)), attack_rate = weights(c(2, 5))),
    metabolism(c(0.03, 0.12, 0.01)), mortality(c(0.02, 0.08, 0.04))
  ))
  expect_identical(check_model(model), model)
  state <- c(alga = 0.8, fish = 0.5, reed = 0.4)
  # Both prey contribute to the time budget, including the zero-efficiency reed.
  alga_intake <- 0.25 * 2 * 0.8^2
  reed_intake <- 0.75 * 5 * 0.4^2
  denominator <- 2.5 * (1 + 0.4 * 0.5 + 0.5 * alga_intake + 0.2 * reed_intake)
  q_alga <- 0.5 * alga_intake / denominator
  q_reed <- 0.5 * reed_intake / denominator
  gain <- c(alga = 0, fish = 0.6 * q_alga, reed = 0)
  loss <- c(alga = q_alga, fish = 0, reed = q_reed)
  growth <- c(alga = 0.8 * 0.8 * (1 - 0.8/2), fish = 0, reed = 0.4 * 0.4 * (1 - 0.4/2))
  respiration <- state * c(0.03, 0.12, 0.01)
  death <- state * c(0.02, 0.08, 0.04)
  fluxes <- biomass_fluxes(state, model[["plan"]])
  expect_equal(fluxes$gain, gain, tolerance = 1e-14)
  expect_equal(fluxes$loss, loss, tolerance = 1e-14)
  expect_equal(fluxes$production, growth, tolerance = 1e-14)
  expect_equal(fluxes$metabolism, respiration, tolerance = 1e-14)
  expect_equal(fluxes$mortality, death, tolerance = 1e-14)
  expect_equal(fluxes$derivative, growth + gain - loss - respiration - death, tolerance = 1e-14)
})

test_that("classic requires positive consumer mass even with raw attack and handling", {
  web <- food_web(list(fish = "alga"))
  spec <- model_spec(species(c("fish", "alga")), web, logistic_growth(growth_rate = 0),
                     metabolism(0), mortality(0))
  raw <- classic_response(attack_rate = 2, handling_time = 0, efficiency = 0, hill_exponent = 1)
  error <- tryCatch(build_model(spec + raw), end_missing_component = identity)
  expect_s3_class(error, "end_missing_component")
  expect_true("body_mass" %in% error$missing)
  expect_error(check_model(build_model(spec + raw + body_mass(c(fish = 0, alga = 1)))),
               class = "end_input_error")

  model <- build_model(spec + raw + body_mass(c(fish = 4, alga = 0)))
  expect_identical(check_model(model), model)
  flux <- biomass_fluxes(c(fish = 2, alga = 3), model[["plan"]])
  expect_identical(flux$gain, c(fish = 0, alga = 0))
  expect_equal(flux$loss, c(fish = 0, alga = 2 * 2 * 3 / 4), tolerance = 0)
  alternate <- bioenergetic_response(efficiency = 0, maximum_consumption = 2)
  expect_error(check_model(build_model(spec + alternate)), class = "end_input_error")
})

test_that("Miele attack rates use the resource's role and handling times use both masses", {
  labels <- c("fish", "alga", "grazer")
  web <- food_web(list(fish = c("grazer", "alga"), grazer = "alga"))
  mass <- body_mass(c(alga = 3, grazer = 7, fish = 13))
  model <- build_model(model_spec(species(labels), web, mass,
                                  attack_rate("miele2019"), handling_time("miele2019")))
  # The prey mass factor for attack applies on fish -> grazer alone.
  attack <- handling <- matrix(0, 3, 3, dimnames = list(labels, labels))
  attack["fish", "grazer"] <- 50 * 13^0.45 * 7^0.15
  attack["fish", "alga"] <- 50 * 13^0.45
  attack["grazer", "alga"] <- 50 * 7^0.45
  handling["fish", "grazer"] <- 0.3 * 13^(-0.48) * 7^(-0.66)
  handling["fish", "alga"] <- 0.3 * 13^(-0.48) * 3^(-0.66)
  handling["grazer", "alga"] <- 0.3 * 7^(-0.48) * 3^(-0.66)
  expect_equal(as.matrix(model$attack_rate), attack, tolerance = 1e-12)
  expect_equal(as.matrix(model$handling_time), handling, tolerance = 1e-12)
  expect_false(has_component(model, "metabolic_class"))
  expect_error(build_model(model_spec(web, attack_rate("miele2019"))), class = "end_missing_component")
  expect_error(build_model(model_spec(web, handling_time("miele2019"))), class = "end_missing_component")
})

test_that("classic mass can be delegated, embedded or supplied by the default policy", {
  web <- food_web(list(fish = "alga"))
  plain <- classic_response()
  expected_children <- c("efficiency", "hill_exponent", "consumers_preferences",
                         "intraspecific_interference", "handling_time", "attack_rate")
  present <- components(plain)
  expect_identical(present$id[present$origin == "embedded"], expected_children)
  expect_identical(present$variant[present$origin == "embedded"],
                   c("miele2019", "scalar", "homogeneous", "scalar", "miele2019", "miele2019"))
  expect_false(has_component(plain, "body_mass"))
  mass <- body_mass(c(alga = 2, fish = 4))
  depends <- build_model(model_spec(web, classic_response(body_mass = NULL), mass))
  owns <- build_model(model_spec(web, classic_response(body_mass = mass)))
  for (name in c("body_mass", "attack_rate", "handling_time")) {
    expect_identical(model_property(depends, name), model_property(owns, name))
  }
  embedded <- components(owns)
  expect_identical(embedded$path[embedded$id == "body_mass"], "roots[2].body_mass")
  expect_error(build_model(model_spec(web, classic_response(body_mass = mass), body_mass(1))),
               class = "end_component_conflict")
  supplied <- build_model(default_model(web, plain))
  records <- components(supplied)
  expect_identical(records$origin[records$id == "body_mass"], "hook")
  expect_equal(supplied$body_mass, c(fish = 10, alga = 1), tolerance = 1e-12)
  mixed <- build_model(model_spec(web, mass, classic_response(handling_time = NULL),
                                  handling_time(0.25)))
  expect_identical(as.numeric(mixed$handling_time["fish", "alga"]), 0.25)
  expect_error(build_model(model_spec(web, mass, plain, handling_time(0.25))),
               class = "end_component_conflict")
})

test_that("replacement exchanges the response family and incompatible response laws conflict", {
  web <- food_web(list(fish = "alga"))
  original <- default_model(web, bioenergetic_response())
  branch <- replace_component(original, classic_response())
  expect_identical(branch, default_model(web, classic_response()))
  expect_identical(replace_component(branch, bioenergetic_response()), original)
  for (spec in list(original, branch)) expect_true(has_component(build_model(spec), "functional_response"))
  expect_false(has_component(build_model(branch), "bioenergetic_response"))
  expect_false(has_component(build_model(original), "classic_response"))
  error <- tryCatch(build_model(original + classic_response()), end_component_conflict = identity)
  expect_s3_class(error, "end_component_conflict")
  expect_setequal(error$id, c("classic_response", "bioenergetic_response"))
  expect_setequal(error$path, c("roots[2]", "roots[3]"))
})

test_that("both ODE methods reproduce the pinned Julia classic-chain endpoint", {
  # EcologicalNetworksDynamics.jl v0.3.2 test/user/06-basic_pipelines.jl,
  # lines 98-115. The pinned Julia test uses isapprox on the final vector
  # with relative 2-norm tolerance 1e-3. Species are ordered predator first.
  labels <- c("predator", "grazer", "producer")
  model <- build_model(default_model(species(labels), food_web(list(predator = "grazer",
                                                grazer = "producer")), classic_response()))
  expected <- c(predator = 0.30245442377904147, grazer = 0.1507782858041653,
                producer = 0.8351420883977096)
  norm2 <- function(x) sqrt(sum(x^2))
  for (method in c("lsodar", "radau")) {
    times <- seq(0, 500, by = 10)
    run <- simulate_model(model, 0.5, times, solver = solver_control(method = method),
                          extinction = NULL)
    expect_identical(run$status, "completed")
    expect_identical(run$time, times)
    endpoint <- biomass_matrix(run)[length(times), ]
    expect_identical(names(endpoint), labels)
    expect_lte(norm2(endpoint - expected), 1e-3 * max(norm2(expected), norm2(endpoint)))
  }
})
