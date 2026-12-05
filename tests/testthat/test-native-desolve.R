decay_model <- function(deaths = 1, labels = "plant") {
  build_model(default_model(species(labels), food_web(matrix(FALSE, length(labels), length(labels))),
                            logistic_growth(growth_rate = 0), mortality(deaths), metabolism(0)))
}

test_that("both deSolve methods invoke the registered derivative and their own root ABI", {
  registered <- getDLLRegisteredRoutines(getLoadedDLLs()[["endr"]])$.C
  names <- c("endr_rhs", "endr_root_lsodar", "endr_root_radau")
  expect_identical(unname(vapply(registered[names], `[[`, integer(1), "numParameters")), c(6L, 7L, 5L))
  model <- decay_model()
  for (method in c("lsodar", "radau")) {
    solver <- solver_control(method = method)
    continuous <- simulate_model(model, 1, 0:2, solver = solver, extinction = NULL,
                                 show_degenerated = FALSE)
    expect_gt(continuous$native_calls[["rhs"]], 0)
    expect_identical(continuous$native_calls[["root"]], 0)
    expect_true(all(abs(biomass_matrix(continuous)[, 1] - exp(-(0:2))) < 1e-7))
    crossing <- simulate_model(model, 1, 0:2, solver = solver, extinction = extinction_control(0.5),
                               show_degenerated = FALSE)
    expect_true(all(crossing$native_calls > 0))
    expect_lt(abs(extinctions(crossing)$time - log(2)), 1e-7)
    expect_identical(unname(biomass_matrix(crossing)[, 1]), c(1, 0, 0))
  }
})

test_that("native root scaling evaluates the slope at every supplied state and excludes pools", {
  model <- build_model(default_model(species(c("falling", "dead", "growing")),
                                     food_web(matrix(FALSE, 3, 3)), nutrient_intake(2, growth_rate = 1),
                                     metabolism(0), mortality(c(2, 0, 0))))
  plan <- model[["plan"]]
  initial <- c(1e-12, 0, 1, 0.5, 1)
  threshold <- c(5e-13, 0, 0.5)
  live <- c(TRUE, FALSE, TRUE)
  segment <- .Call(C_endr_segment, plan$cache$sparse, live, initial, threshold)
  active <- which(live)
  for (y in list(initial, c(4.9e-13, 0, 0.51, 0.5, 0.75), c(5e-13, 0, 0.5, 0, 1), initial)) {
    slope <- reference_rates(model, y, live)
    expected <- downward_root_values(y[active] - threshold[active], slope[active],
                                     initial[active] - threshold[active])
    expect_equal(.Call(C_endr_segment_values, segment, y, TRUE), expected, tolerance = 1e-14)
    expect_equal(.Call(C_endr_segment_values, segment, y, FALSE), unname(slope), tolerance = 1e-14)
  }
  expect_identical(.Call(C_endr_segment_counts, segment), c(rhs = 0, root = 0))
})
