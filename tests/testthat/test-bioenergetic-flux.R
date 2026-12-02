test_that("the explicitly parameterized alga and grazer reproduce Julia's biomass fluxes", {
  reference <- function(file) utils::read.csv(test_path("fixtures", "alga-grazer", file))
  nodes <- reference("species.csv")
  edges <- reference("feeding.csv")
  slopes <- reference("initial-derivatives.csv")
  labels <- nodes$species
  producer <- match(edges$resource, labels)
  consumer <- match(edges$consumer, labels)
  state <- setNames(nodes$initial, labels)

  make_model <- function(death_rates) {
    build_model(model_spec(
      species(labels), food_web(edges),
      logistic_growth(growth_rate = nodes$growth_rate[producer],
                      carrying_capacity = nodes$carrying_capacity[producer]),
      bioenergetic_response(efficiency = edges$efficiency,
                            maximum_consumption = nodes$maximum_consumption[consumer],
                            hill_exponent = 1, consumers_preferences = edges$preference,
                            intraspecific_interference = nodes$intraspecific_interference[consumer],
                            half_saturation_density = nodes$half_saturation_density[consumer]),
      metabolism(nodes$metabolism), mortality(death_rates)
    ))
  }

  model <- make_model(nodes$mortality)
  expect_identical(check_model(model), model)
  expect_identical(model$species$names, labels)
  expect_true(model$trophic$matrix["grazer", "alga"])
  expect_false(model$trophic$matrix["alga", "grazer"])
  flux <- biomass_fluxes(state, model[["plan"]])
  # Compare absolute errors in biomass units per unit time, component by component.
  expect_flux <- function(actual, expected) {
    expect_length(actual, length(expected))
    expect_true(all(abs(as.numeric(actual) - expected) <= 1e-14))
  }
  expect_flux(flux$production, c(0.25, 0))
  expect_flux(flux$gain, c(0, 0.04))
  expect_flux(flux$loss, c(0.08, 0))
  expect_flux(flux$metabolism, c(0, 0.02))
  expect_flux(flux$mortality, c(0, 0))
  expect_identical(slopes$species, labels)
  expect_flux(flux$derivative, slopes$derivative)

  # Independent background mortality also removes biomass from the producer.
  losses <- biomass_fluxes(state, make_model(c(0.1, 0.3))[["plan"]])
  expect_flux(losses$mortality, c(0.05, 0.03))
  expect_flux(losses$derivative, slopes$derivative - c(0.05, 0.03))
})

test_that("the default model uses its resolved parameters in the biomass equation", {
  web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
  model <- build_model(default_model(species(c("alga", "grazer")), web))
  flux <- biomass_fluxes(c(alga = 0.5, grazer = 0.1), model[["plan"]])
  x <- 0.314 * 10^(-0.25)
  # At B_resource = half-saturation, F = 0.5, including for the default h = 2.
  expected <- c(0.25 - 0.4 * x / 0.45, 0.3 * x)
  expect_length(flux$derivative, 2L)
  expect_true(all(abs(flux$derivative - expected) <= 1e-14))
})
