myco_web <- function() food_web(list(clover = character(), ryegrass = character()))
myco_hosts <- c(f1 = "clover", f2 = "clover")
myco_stocks <- c(nitrate = "N", labile_P = "P", bound_P = "P")
myco_roots <- c(nitrate = 1, labile_P = 1)
myco_fungi <- list(f1 = c(bound_P = .8), f2 = c(labile_P = .2, bound_P = .4))
myco_law <- function(...) mycorrhizal_intake(myco_hosts, myco_stocks, myco_roots, myco_fungi, ...)

expect_myco_rates <- function(actual, expected) {
  expect_equal(length(actual), length(expected))
  expect_true(all(abs(as.numeric(actual) - as.numeric(expected)) <= 1e-12 + 1e-9 * abs(as.numeric(expected))))
}
expect_myco_states <- function(actual, expected) {
  expect_identical(dim(actual), dim(expected))
  expect_true(all(abs(actual - expected) <= 1e-8 + 1e-6 * abs(expected)))
}

selective_case <- function(s = NULL, delta = 1/8, access = list(a = c(P = 2)), rates = c(1, 1)) {
  select <- if (!is.null(s)) host_selectivity(s, delta)
  law <- mycorrhizal_intake(c(a = "p", b = "p"), "P", c(P = 1), access, selectivity = select,
                            growth_rate = 1, host_supply = 1, fungal_yield = 1, fungal_growth = rates,
                            half_saturation = 1)
  build_model(default_model(food_web(list(p = character())), law))
}
