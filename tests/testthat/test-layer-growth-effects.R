growth_layer_base <- function(algal_rate = 2) {
  model_spec(
    species(c("snail", "alga", "kelp", "reed")), food_web(list(snail = "alga")),
    logistic_growth(growth_rate = c(alga = algal_rate), carrying_capacity = 6),
    classic_response(body_mass = 1, attack_rate = 0.25, handling_time = 0,
                     efficiency = 0.5, hill_exponent = 1),
    metabolic_class("all_invertebrates"),
    metabolism(c(snail = 0.25, alga = 0.25, kelp = 0, reed = 0)),
    mortality(c(snail = 0.125, alga = 0.125, kelp = 0, reed = 0))
  )
}

growth_layer_slopes <- function(spec, state = c(snail = 2, alga = 3, kelp = 4, reed = 1)) {
  model <- build_model(spec)
  biomass_rates(0, state, model[["plan"]])
}

test_that("facilitation precedes crowding and competition follows metabolic loss", {
  base <- growth_layer_base()
  facilitation <- facilitation_layer(list(snail = "alga", reed = "alga"), intensity = 0.5)
  links <- list(kelp = "alga", reed = "alga")
  competition <- competition_layer(links, intensity = 0.125)
  # Gross algal production is 3; metabolic loss is 0.75. The snail eats
  # 1.5, assimilates 0.75, respires 0.5 and loses 0.25 to mortality.
  # The alga loses a further 0.375 to mortality after competition.
  expect_equal(growth_layer_slopes(base), c(snail = 0, alga = 0.375, kelp = 0, reed = 0), tolerance = 0)
  # Snail and reed raise r from 2 to 5. Gross production becomes 7.5.
  expect_equal(growth_layer_slopes(base + facilitation),
               c(snail = 0, alga = 4.875, kelp = 0, reed = 0), tolerance = 0)
  # Incoming competition pressure is (4 + 1)/8. Positive net production
  # retains 3/8 before subtracting predation loss and background mortality.
  expect_equal(growth_layer_slopes(base + competition),
               c(snail = 0, alga = -1.03125, kelp = 0, reed = 0), tolerance = 0)
  expect_equal(growth_layer_slopes(base + facilitation + competition),
               c(snail = 0, alga = 0.65625, kelp = 0, reed = 0), tolerance = 0)
  expect_equal(growth_layer_slopes(base + competition_layer(links, intensity = 0.25)),
               c(snail = 0, alga = -1.875, kelp = 0, reed = 0), tolerance = 0)

  # Above carrying capacity, gross growth is -9. Default competition
  # passes a negative net unchanged, whereas facilitation multiplies growth.
  crowded <- c(snail = 2, alga = 9, kelp = 4, reed = 1)
  expect_equal(growth_layer_slopes(base + competition, crowded)[["alga"]], -16.875, tolerance = 0)
  expect_equal(growth_layer_slopes(base + facilitation, crowded)[["alga"]], -30.375, tolerance = 0)
})

test_that("custom growth forms receive the intrinsic rate and net production in their own units", {
  # A custom transformation can give growth to a producer with zero base r.
  aid <- facilitation_layer(list(snail = "alga", reed = "alga"), intensity = 0.5,
                            functional_form = function(x, dx) x + dx^2)
  shade <- competition_layer(list(kelp = "alga", reed = "alga"), intensity = 0.125,
                             functional_form = layer_functional_form("competition", function(x, dx) x / (1 + 2 * dx)))
  base <- growth_layer_base(algal_rate = 0)
  # Effective r is 1.5^2. Multiply by B(1 - B/K) = 1.5, and subtract
  # metabolic loss 0.75 to get 2.625. The competition function divides by 2.25.
  expected <- c(snail = 0, alga = 2.625 / 2.25 - 1.875, kelp = 0, reed = 0)
  expect_equal(growth_layer_slopes(base + aid + shade), expected, tolerance = 1e-14)
})

test_that("custom growth forms receive zero pressure for producers without incoming effects", {
  base <- growth_layer_base()
  empty <- data.frame(from = character(), to = character())
  for (layer in c("competition", "facilitation")) {
    make <- if (layer == "competition") competition_layer else facilitation_layer
    expected <- if (layer == "competition") c(snail = 0, alga = 1.375, kelp = 1, reed = 1) else
      c(snail = 0, alga = 1.875, kelp = 4/3, reed = 5/6)
    form <- function(x, dx) x + 1 + dx
    for (recipe in list(make(empty, functional_form = form),
                        make(list(kelp = "alga"), intensity = 0, functional_form = form))) {
      expect_equal(growth_layer_slopes(base + recipe), expected, tolerance = 1e-14)
    }
  }
})

test_that("both solvers reproduce Julia growth-layer endpoints on the four-species web", {
  fixture <- utils::read.delim(test_path("fixtures", "model-combinations", "cases.tsv"), na.strings = "-")
  cases <- subset(fixture, construction == "manual" & growth_request == "logistic" &
                    feeding_request == "classic" & is.na(temperature_K) &
                    layers %in% c("competition", "facilitation", "competition+facilitation"))
  expect_identical(nrow(cases), 3L)
  initial <- c(snail = 0.12, alga = 0.54, limpet = 0.18, kelp = 0.7)
  base <- model_spec(species(names(initial)), food_web(list(snail = "alga", limpet = c("alga", "kelp"))),
                     body_mass(z = 10), metabolic_class("all_invertebrates"),
                     logistic_growth(), classic_response(), metabolism("miele2019"), mortality(0))
  aid <- facilitation_layer(list(limpet = "alga"), intensity = 0.5)
  shade <- competition_layer(list(kelp = "alga"), intensity = 0.5)
  for (row in seq_len(nrow(cases))) {
    layer <- switch(cases$layers[row], competition = shade, facilitation = aid, shade + aid)
    model <- build_model(base + layer)
    expect_identical(check_model(model), model)
    observed <- biomass_rates(0, initial, model[["plan"]])
    expected <- as.numeric(cases[row, paste0("d_", names(initial))])
    expect_true(all(abs(observed - expected) <= 1e-12 + 1e-9 * abs(expected)))
    terminal <- as.numeric(cases[row, paste0("end_", names(initial))])
    for (method in c("lsodar", "radau")) {
      solver <- solver_control(method = method, rtol = 1e-9, atol = 1e-11)
      run <- simulate_model(model, initial, c(0, 0.25), extinction = NULL, solver = solver)
      observed <- biomass_matrix(run, names(initial))[2L, ]
      expect_true(all(abs(observed - terminal) <= 1e-8 + 1e-6 * abs(terminal)), info = method)
    }
  }
})

test_that("invalid scalar effect results identify the layer during rate evaluation", {
  base <- growth_layer_base()
  for (layer in c("competition", "facilitation")) {
    make <- if (layer == "competition") competition_layer else facilitation_layer
    for (value in list(NA_real_, Inf, numeric(), c(1, 2), "1", TRUE, matrix(1))) {
      bad <- make(list(kelp = "alga"), functional_form = function(x, dx) value)
      expect_error(growth_layer_slopes(base + bad), layer, class = "end_input_error")
    }
  }
})
