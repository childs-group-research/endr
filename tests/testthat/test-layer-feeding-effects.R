feeding_layer_base <- function() {
  mass <- c(snail = 2, alga = 1, limpet = 4, kelp = 1, reed = 1)
  model_spec(species(names(mass)), food_web(list(snail = "alga", limpet = c("alga", "kelp"))),
             logistic_growth(growth_rate = 0), metabolism(0), mortality(0),
             metabolic_class("all_invertebrates"),
             classic_response(body_mass = mass, attack_rate = 2, handling_time = 0.5,
                              hill_exponent = 1, efficiency = 0.5,
                              intraspecific_interference = c(snail = 0.25, limpet = 0.125)))
}

feeding_layer_flux <- function(spec) {
  state <- c(snail = 2, alga = 3, limpet = 4, kelp = 2, reed = 2)
  model <- build_model(spec)
  biomass_fluxes(state, model[["plan"]])
}

expect_feeding_losses <- function(flux, snail_alga, limpet_alga, limpet_kelp) {
  loss <- c(snail = 0, alga = snail_alga + limpet_alga, limpet = 0, kelp = limpet_kelp, reed = 0)
  gain <- c(snail = snail_alga / 2, alga = 0, limpet = (limpet_alga + limpet_kelp) / 2,
            kelp = 0, reed = 0)
  expect_equal(flux$loss, loss, tolerance = 1e-14)
  expect_equal(flux$gain, gain, tolerance = 1e-14)
  expect_equal(flux$derivative, gain - loss, tolerance = 1e-14)
}

test_that("interference adds incoming actor biomass to the recipient's entire feeding denominator", {
  base <- feeding_layer_base()
  # For each consumer B_i / M_i = 1. Intraspecific interference is 0.5.
  # The snail attack numerator is 6. The limpet's two numerators are 3 and 2.
  # Each consumer spends half the sum of its numerators on handling.
  expect_feeding_losses(feeding_layer_flux(base), 6/4.5, 3/4, 2/4)
  on_limpet <- interference_layer(list(snail = "limpet"), intensity = 0.5)
  expect_feeding_losses(feeding_layer_flux(base + on_limpet), 6/4.5, 3/5, 2/5)
  on_snail <- interference_layer(list(limpet = "snail"), intensity = 0.5)
  expect_feeding_losses(feeding_layer_flux(base + on_snail), 6/6.5, 3/4, 2/4)
  inactive <- interference_layer(list(limpet = "snail"), intensity = 0)
  expect_feeding_losses(feeding_layer_flux(base + inactive), 6/4.5, 3/4, 2/4)
})

test_that("refuge follows the prey and alters both attack and shared handling time", {
  base <- feeding_layer_base()
  links <- list(kelp = "alga", reed = "alga")
  refuge <- refuge_layer(links, intensity = 0.25)
  # Pressure on alga is (2 + 2) / 4 = 1. Every predator's attack on alga
  # halves, freeing up the limpet's handling time for the unprotected kelp.
  expect_feeding_losses(feeding_layer_flux(base + refuge), 3/3, 1.5/3.25, 2/3.25)
  interference <- interference_layer(list(snail = "limpet"), intensity = 0.5)
  expect_feeding_losses(feeding_layer_flux(base + refuge + interference), 3/3, 1.5/4.25, 2/4.25)
  # An active custom form also sees positive attacks on unprotected prey at
  # dx = 0. Here it sets attacks on alga to 4 and the attack on kelp to 3.
  custom <- refuge_layer(links, intensity = 0.25, functional_form = function(x, dx) x + 1 + dx)
  expect_feeding_losses(feeding_layer_flux(base + custom), 12/7.5, 6/6, 3/6)
})

test_that("inactive refuge bypasses the function while invalid active responses identify the layer", {
  base <- feeding_layer_base()
  trap <- function(x, dx) stop("Unexpected refuge call")
  empty <- data.frame(from = character(), to = character())
  links <- list(kelp = "alga")
  for (layer in list(refuge_layer(empty, intensity = 1, functional_form = trap),
                     refuge_layer(links, intensity = 0, functional_form = trap))) {
    expect_feeding_losses(feeding_layer_flux(base + layer), 6/4.5, 3/4, 2/4)
  }
  for (value in list(Inf, NaN, numeric(), c(1, 2), TRUE, "one")) {
    bad <- refuge_layer(links, functional_form = function(x, dx) value)
    expect_error(feeding_layer_flux(base + bad), "refuge", class = "end_input_error")
  }
})

test_that("interference, refuge and the four-layer guide agree with pinned Julia runs", {
  fixture <- utils::read.delim(test_path("fixtures", "model-combinations", "cases.tsv"), na.strings = "-")
  queries <- c("interference", "refuge", "interference+refuge", "competition+facilitation+interference+refuge")
  cases <- subset(fixture, construction == "manual" & growth_request == "logistic" &
                    feeding_request == "classic" & is.na(temperature_K) & layers %in% queries)
  expect_setequal(cases$layers, queries)
  initial <- c(snail = 0.12, alga = 0.54, limpet = 0.18, kelp = 0.7)
  web <- species(names(initial)) + food_web(list(snail = "alga", limpet = c("alga", "kelp")))
  base <- model_spec(web, body_mass(z = 10), metabolic_class("all_invertebrates"),
                     logistic_growth(), classic_response(), metabolism("miele2019"), mortality(0))
  recipes <- list(competition = competition_layer(list(kelp = "alga"), intensity = 0.5),
                  facilitation = facilitation_layer(list(limpet = "alga"), intensity = 0.5),
                  interference = interference_layer(list(snail = "limpet"), intensity = 0.5),
                  refuge = refuge_layer(list(kelp = "alga"), intensity = 0.5))
  for (row in seq_len(nrow(cases))) {
    ids <- strsplit(cases$layers[row], "+", fixed = TRUE)[[1L]]
    model <- build_model(base + do.call(nontrophic_layers, recipes[ids]))
    expect_identical(check_model(model), model)
    rates <- biomass_rates(0, initial, model[["plan"]])
    expected <- as.numeric(cases[row, paste0("d_", names(initial))])
    terminal <- as.numeric(cases[row, paste0("end_", names(initial))])
    # Per-coordinate tolerances from the committed Julia combination fixture.
    expect_true(all(abs(rates - expected) <= 1e-12 + 1e-9 * abs(expected)))
    for (method in c("lsodar", "radau")) {
      solver <- solver_control(method = method, rtol = 1e-9, atol = 1e-11)
      run <- simulate_model(model, initial, c(0, 0.25), solver = solver, extinction = NULL)
      endpoint <- biomass_matrix(run, names(initial))[2L, ]
      expect_true(all(abs(endpoint - terminal) <= 1e-8 + 1e-6 * abs(terminal)), info = method)
    }
  }
  # The guide starts all species at 0.1 and lets the layer bundle select
  # classic feeding. These initial slopes were evaluated with Julia v0.3.2.
  guide <- build_model(default_model(web, do.call(nontrophic_layers, recipes)))
  guide_slopes <- c(snail = -0.012328589233536733, alga = 0.07227802037202333,
                    limpet = -0.012440857077920944, kelp = 0.0840623376046517)
  expect_equal(biomass_rates(0, rep(0.1, 4), guide[["plan"]]), guide_slopes, tolerance = 1e-12)
  models <- list(control = build_model(default_model(web, classic_response())), layered = guide)
  published <- list(control = c(snail = 0.0470, alga = 0.2043, limpet = 0.8098, kelp = 0.2236),
                    layered = c(snail = 0.1762, alga = 0.2250, limpet = 0.8354, kelp = 0.2327))
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method, rtol = 1e-9, atol = 1e-11)
    for (id in names(models)) {
      run <- simulate_model(models[[id]], initial = 0.1, times = c(0, 100), solver = solver, extinction = NULL)
      # The published table reports biomass at time 100 to four decimal places.
      expect_identical(round(biomass_matrix(run, names(initial))[2L, ], 4), published[[id]])
    }
  }
})
