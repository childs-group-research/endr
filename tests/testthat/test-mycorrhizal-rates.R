test_that("direct delivery debits each source and balances all four states", {
  law <- mycorrhizal_intake(c(f = "plant"), c(labile = "P", bound = "P"), c(labile = 1), c(bound = 1),
                            growth_rate = 1, concentration = .6, half_saturation = 1, host_supply = .1,
                            fungal_growth = 1, fungal_yield = .5, fungal_loss = .2, turnover = 0)
  m <- build_model(default_model(food_web(list(plant = character())), law, metabolism(0), mortality(.05)))
  get <- function(state) biomass_fluxes(state, m[["plan"]])
  x <- get(c(1, 1, 2, .5))
  expect_myco_rates(x$exchange$available, 2)
  expect_myco_rates(x$production, 2/3)
  expect_myco_rates(x$exchange$root_flux, c(.2, 0))
  expect_myco_rates(x$exchange$fungal_flux, c(0, .2))
  expect_myco_rates(x$derivative, c(31/60, -.2, -.2, -.05))
  expect_myco_rates(get(c(0, 1, 2, .5))$derivative, c(0, 0, 0, -.1))
  expect_myco_rates(get(c(1, 0, 0, .5))$derivative, c(-.15, 0, 0, -.05))
  expect_myco_rates(get(c(1, 0, 2, 0))$derivative, c(-.05, 0, 0, 0))
})

test_that("shared source withdrawals and payment caps respect host membership", {
  m <- build_model(default_model(myco_web(), myco_law(growth_rate = 1)))
  x <- biomass_fluxes(c(1, 1, 1, 1, 1, .5, .5), m[["plan"]])
  expect_myco_rates(x$exchange$available[, "P"], c(1.7, 1))
  expect_myco_rates(sum(x$nutrient_uptake[-1]), sum(.5 * x$production))
  expect_myco_rates(x$nutrient_uptake, colSums(x$exchange$root_flux) + colSums(x$exchange$fungal_flux))
  m <- build_model(default_model(myco_web(),
    mycorrhizal_intake(c(a = "clover", b = "clover", c = "ryegrass"), "N", c(N = 1), list(),
                       growth_rate = 1, host_supply = c(.3, .4), fungal_growth = 1, fungal_yield = 1)))
  calc <- function(state) biomass_fluxes(state, m[["plan"]])
  x <- calc(c(1, 1, 0, .2, .4, .1))
  expect_myco_rates(x$exchange$payment, c(.1, .2, .1))
  expect_myco_rates(x$production, c(0, 0))
  expect_myco_rates(x$nutrient_derivative, 1)
  expect_myco_rates(calc(c(0, 1, 1, .2, .4, 0))$exchange$payment, c(0, 0, 0))
})
