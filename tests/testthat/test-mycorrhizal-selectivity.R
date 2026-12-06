test_that("payments vary continuously to the strict endpoint with exact thresholds and ties", {
  get <- function(...) biomass_fluxes(rep(1, 4), selective_case(...)[["plan"]])$exchange
  beta <- 4 * log(2)
  expect_myco_rates(get()$payment, c(.5, .5))
  expect_myco_rates(get(0)$payment, c(.5, .5))
  expect_myco_rates(get(.5)$benefit, c(.25, 0))
  expect_myco_rates(get(beta/(1+beta))$payment, c(2/3, 1/3))
  for (s in c(1 - 1e-12, 1)) expect_myco_rates(get(s, .25)$payment, c(1, 0))
  expect_myco_rates(get(1, .5)$payment, c(0, 0))
  expect_myco_rates(get(1, rates = c(0, 1))$payment, c(0, 0))
  tie <- get(1, 1/16, access = c(P = 1), rates = c(1, 2))
  expect_myco_rates(tie$benefit, rep(1/12, 2))
  expect_myco_rates(tie$payment, c(1/3, 2/3))
  expect_myco_rates(get(1, .75, access = list(a = c(P = 1e20)))$payment, c(0, 0))
  for (bad in list(c(2, 1), c(-.1, .1), c(.1, 0))) {
    expect_error(host_selectivity(bad[1], bad[2]), class = "end_input_error")
  }
})

test_that("a specialist can prevent a switch of limiting class", {
  law <- mycorrhizal_intake(c(a = "clover", b = "ryegrass"), c("N", "P"), c(N = 1, P = .5),
                            c(P = 1.5), half_saturation = 1, selectivity = host_selectivity(c(1, 0), .1))
  flux <- biomass_fluxes(rep(1, 6), build_model(default_model(myco_web(), law))[["plan"]])$exchange
  expect_myco_rates(flux$benefit, c(1/6, 0))
})

test_that("zero strength recovers baseline trajectories and the strict winner persists", {
  for (method in c("lsodar", "radau")) {
    run <- function(m) simulate_model(m, 1, c(0, .1, .2), nutrients = 1, fungi = 1,
                                      solver = solver_control(method = method), show_degenerated = FALSE)
    a <- run(selective_case())
    b <- run(selective_case(0))
    expect_myco_states(as.data.frame(b)$value, as.data.frame(a)$value)
    win <- run(selective_case(1, .01))
    expect_myco_states(win$fungi[, 2], exp(-win$time))
    expect_true(all(win$fungi[-1, 1] > win$fungi[-1, 2]))
  }
})
