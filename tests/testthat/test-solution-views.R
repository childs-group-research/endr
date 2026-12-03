mixed_view_solution <- function() {
  labels <- c("time", "rock weed", "3-snail")
  model <- default_model(species(labels), food_web(matrix(FALSE, 3L, 3L)),
                         nutrient_intake(c("pore N", "P/D"), growth_rate = 0,
                                         turnover = c(0.5, 0), supply = c(5, 0)),
                         metabolism(0), mortality(c(0, 0.02, 0.01)))
  simulate_model(model, c("3-snail" = 6, time = 2, "rock weed" = 4), c(-8.5, 2, 13, 27),
                 nutrients = c("P/D" = 1e6, "pore N" = 3), solver = solver_control(method = "radau"))
}

test_that("the long table follows the saved time grid and the model's complete state order", {
  run <- mixed_view_solution()
  table <- as.data.frame(run)
  species <- c("time", "rock weed", "3-snail")
  nutrients <- c("pore N", "P/D")
  labels <- c(species, nutrients)
  compartments <- c(rep("species", 3L), rep("nutrients", 2L))
  expect_identical(class(table), "data.frame")
  expect_identical(names(table), c("time", "compartment", "name", "value"))
  expect_identical(vapply(table, typeof, character(1)),
                   c(time = "double", compartment = "character", name = "character", value = "double"))
  expect_identical(table$time, rep(run$time, each = 5L))
  expect_identical(table$compartment, rep(compartments, length(run$time)))
  expect_identical(table$name, rep(labels, length(run$time)))
  expect_identical(table$value[1:5], c(2, 4, 6, 3, 1e6))
  expect_identical(state_index(run), data.frame(state_index = 1:5, compartment = compartments,
                                               index = c(1:3, 1:2), name = labels))
  for (i in seq_along(run$time)) {
    row <- table$time == run$time[i]
    expect_identical(table$value[row], as.numeric(c(biomass_matrix(run)[i, ], nutrient_matrix(run)[i, ])))
  }
  expect_identical(biomass_matrix(run, rev(species)), biomass_matrix(run)[, 3:1, drop = FALSE])
  expect_identical(nutrient_matrix(run, c(2L, 1L)), nutrient_matrix(run)[, 2:1, drop = FALSE])
  table$value[1L] <- -100
  matrix <- nutrient_matrix(run)
  matrix[, 1L] <- 0
  expect_identical(as.data.frame(run)$value[1L], 2)
  expect_identical(as.numeric(nutrient_matrix(run)[1L, ]), c(3, 1e6))
})

test_that("get_model recovers a realised random graph for reuse and independent revisions", {
  labels <- paste("taxon", 8:1)
  spec <- default_model(species(labels),
                        food_web("cascade", n_species = 8, connectance = 0.25, tol_connectance = 1,
                                 reject_if_disconnected = FALSE),
                        layer_topology("facilitation", connectance = 0.5), logistic_growth(growth_rate = 0),
                        classic_response(body_mass = 1, attack_rate = 0, handling_time = 0),
                        mortality(0.2), metabolism(0))
  model <- build_model(spec, seed = 12)
  initial <- setNames(1:8, labels)
  run <- simulate_model(model, rev(initial), c(0, 0.5, 1))
  before <- as.data.frame(run)
  captured <- get_model(run)
  expect_identical(captured, model)
  expect_identical(captured$trophic$matrix, model$trophic$matrix)
  expect_identical(layer_links(captured, "facilitation"), layer_links(model, "facilitation"))
  expect_identical(as.data.frame(simulate_model(captured, initial, run$time)), before)
  # Rebuilding a frozen recipe keeps both sampled networks and changes the mortality rate.
  edited <- build_model(replace_component(model_recipe(captured), mortality(0.4)), seed = 99)
  second <- simulate_model(edited, initial, run$time)
  expect_identical(get_model(second)$trophic$matrix, get_model(run)$trophic$matrix)
  expect_identical(layer_links(get_model(second), "facilitation"), layer_links(captured, "facilitation"))
  expect_true(all(biomass_matrix(second)[3L, ] < biomass_matrix(run)[3L, ]))
  retrieved <- get_model(run)$mortality
  retrieved[1L] <- 9
  expect_identical(get_model(run)$mortality, setNames(rep(0.2, 8L), labels))
  expect_identical(as.data.frame(run), before)
  expect_error(get_model(spec), class = "end_input_error")
})

test_that("print reports the realised interval, status, dimensions and solver", {
  run <- mixed_view_solution()
  output <- tolower(paste(capture.output(print(run)), collapse = " "))
  for (piece in c("completed", "-8\\.5", "\\b27\\b", "desolve", "radau", "\\b4\\b",
                  "species", "\\b3\\b", "nutrient", "\\b2\\b")) {
    expect_match(output, piece)
  }
  expect_match(output, "time|observation|saved")
})

test_that("base plotting returns the solution invisibly and scales to species observations", {
  run <- mixed_view_solution()
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  result <- withVisible(plot(run, xaxs = "i", yaxs = "i"))
  expect_false(result$visible)
  expect_identical(result$value, run)
  limits <- graphics::par("usr")
  expect_equal(limits[1:2], range(run$time), tolerance = 1e-12)
  # P/D is 1e6; drawing nutrient data would change the vertical range.
  expect_lte(limits[3L], min(biomass_matrix(run)))
  expect_gte(limits[4L], max(biomass_matrix(run)))
  expect_lt(limits[4L], 100)
  plot(run, xlab = "Sampling date", ylab = "Biomass", main = "Species only",
       xlim = c(-12, 29), ylim = c(0, 8), xaxs = "i", yaxs = "i", col = c("red", "black", "blue"), lty = 2)
  expect_equal(graphics::par("usr"), c(-12, 29, 0, 8), tolerance = 1e-12)
})

test_that("steady-state and legacy species-only solutions expose exactly their saved rows", {
  model <- default_model(species("time"), food_web(matrix(FALSE, 1L, 1L)), growth_rate(0), mortality(0), metabolism(0))
  stopped <- simulate_model(model, 4, c(1, 3, 5, 7, 11), steady_state = steady_state_control(consecutive = 2))
  expected <- data.frame(time = c(1, 3, 5), compartment = rep("species", 3L), name = rep("time", 3L),
                         value = rep(4, 3L))
  expect_identical(as.data.frame(stopped), expected)
  expect_identical(dim(nutrient_matrix(stopped)), c(3L, 0L))
  expect_match(paste(capture.output(print(stopped)), collapse = " "), "steady_state")
  # Older species-only solutions predate the nutrient matrix and extinction log.
  legacy <- stopped
  legacy[["nutrients"]] <- NULL
  legacy[["extinctions"]] <- NULL
  expect_identical(as.data.frame(legacy), expected)
  expect_identical(state_index(legacy), state_index(stopped))
  expect_identical(extinctions(legacy), extinctions(stopped))
  expect_identical(get_model(legacy), get_model(stopped))
})
