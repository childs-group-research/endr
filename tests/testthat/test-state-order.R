state_order_spec <- function() {
  model_spec(
    species(c("reed", "grazer", "alga")), food_web(list(grazer = "alga")),
    nutrient_intake(c("time", "P"), growth_rate = 0,
                    turnover = c(time = 0.25, P = 0.5), supply = c(time = 10, P = 2)),
    linear_response(efficiency = 1, consumption_rate = 0), mortality(0), metabolism(0)
  )
}

test_that("both solvers report species then nutrients in their original model order", {
  model <- build_model(state_order_spec())
  species_labels <- c("reed", "grazer", "alga")
  nutrient_labels <- c("time", "P")
  expected_index <- data.frame(state_index = 1:5, compartment = rep(c("species", "nutrients"), c(3, 2)),
                               index = c(1:3, 1:2), name = c(species_labels, nutrient_labels))
  times <- c(-1, 0.5, 2, 8)
  elapsed <- times - times[1L]
  for (method in c("lsodar", "radau")) {
    control <- solver_control(method = method, rtol = 1e-10, atol = 1e-12)
    run <- simulate_model(model, initial = c(alga = 9, reed = 7, grazer = 3), times = times,
                          nutrients = c(P = 8, time = 4), solver = control, extinction = NULL)
    expect_identical(run$time, times)
    expect_identical(state_index(run), expected_index)
    biomass <- biomass_matrix(run)
    nutrients <- nutrient_matrix(run)
    expect_type(biomass, "double")
    expect_type(nutrients, "double")
    expect_identical(dim(biomass), c(4L, 3L))
    expect_identical(dim(nutrients), c(4L, 2L))
    expect_identical(colnames(biomass), species_labels)
    expect_identical(colnames(nutrients), nutrient_labels)
    expect_identical(biomass[1L, ], c(reed = 7, grazer = 3, alga = 9))
    expect_identical(nutrients[1L, ], c(time = 4, P = 8))
    expect_equal(unname(biomass), matrix(c(7, 3, 9), 4L, 3L, byrow = TRUE), tolerance = 1e-12)
    # With zero uptake each nutrient independently approaches its supply.
    expect_true(all(abs(nutrients[, "time"] - (10 - 6 * exp(-0.25 * elapsed))) < 1e-7))
    expect_true(all(abs(nutrients[, "P"] - (2 + 6 * exp(-0.5 * elapsed))) < 1e-7))
  }
})

test_that("matrix selectors retain dimensions and follow the requested order", {
  run <- simulate_model(state_order_spec(), initial = c(7, 3, 9), times = 0:2, nutrients = c(4, 8))
  expect_identical(biomass_matrix(run, I(1L)), biomass_matrix(run)[, "reed", drop = FALSE])
  views <- list(species = biomass_matrix, nutrients = nutrient_matrix)
  for (extract in views) {
    full <- extract(run)
    labels <- colnames(full)
    expect_identical(extract(run, rev(labels)), full[, rev(seq_along(labels)), drop = FALSE])
    expect_identical(extract(run, c(2, 1)), full[, 2:1, drop = FALSE])
    expect_identical(extract(run, labels[2]), full[, 2L, drop = FALSE])
    expect_identical(extract(run, 1L), full[, 1L, drop = FALSE])
    for (empty in list(integer(), character())) {
      selected <- extract(run, empty)
      expect_identical(dim(selected), c(3L, 0L))
      expect_type(selected, "double")
    }
    for (invalid in list("absent", rep(labels[1], 2L), NA_character_, c(1, 1), NA_integer_,
                         0, -1, ncol(full) + 1, 1.5, Inf, NaN, TRUE, matrix(1L))) {
      expect_error(extract(run, invalid), class = "end_input_error")
    }
  }
  expect_error(biomass_matrix(run, "time"), class = "end_input_error")
  expect_error(nutrient_matrix(run, "reed"), class = "end_input_error")
})

test_that("nutrient initial values align independently of species initials", {
  model <- build_model(state_order_spec())
  run <- simulate_model(model, initial = c(7, 3, 9), times = 0:1, nutrients = c(4, 8))
  expect_identical(biomass_matrix(run)[1L, ], c(reed = 7, grazer = 3, alga = 9))
  expect_identical(nutrient_matrix(run)[1L, ], c(time = 4, P = 8))
  recycled <- simulate_model(model, initial = 1L, times = 0:1, nutrients = 0L)
  expect_identical(biomass_matrix(recycled)[1L, ], c(reed = 1, grazer = 1, alga = 1))
  expect_identical(nutrient_matrix(recycled)[1L, ], c(time = 0, P = 0))

  expect_error(simulate_model(model, initial = 1, times = 0:1), class = "end_input_error")
  for (invalid in list(numeric(), 1:3, c(time = 1), c(time = 1, 2), c(time = 1, time = 2),
                       c(reed = 1, P = 2), c(1, -1), c(1, NA_real_), c(Inf, 2), matrix(1:2),
                       c("1", "2"))) {
    expect_error(simulate_model(model, initial = 1, times = 0:1, nutrients = invalid),
                 class = "end_input_error")
  }
})

test_that("logistic growth reports only species, including with structural nutrient nodes", {
  base <- model_spec(food_web(list(grazer = "alga")), logistic_growth(growth_rate = 0),
                     linear_response(efficiency = 1, consumption_rate = 0), mortality(0), metabolism(0))
  structural <- build_model(base + nutrient_nodes(c("N", "P")))
  expect_identical(structural$nutrients$number, 2L)
  for (model in list(build_model(base), structural)) {
    run <- simulate_model(model, initial = 1, times = 0:2)
    expected <- data.frame(state_index = 1:2, compartment = rep("species", 2L), index = 1:2,
                           name = model$species$names)
    expect_identical(state_index(run), expected)
    expect_identical(dim(nutrient_matrix(run)), c(3L, 0L))
    expect_type(nutrient_matrix(run), "double")
    expect_identical(nutrient_matrix(run, integer()), nutrient_matrix(run))
    expect_error(nutrient_matrix(run, "N"), class = "end_input_error")
    expect_error(simulate_model(model, initial = 1, times = 0:2, nutrients = 1),
                 class = "end_input_error")
  }
})
