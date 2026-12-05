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

test_that("native restarts apply continuous removals and off-grid interventions once", {
  model <- decay_model(c(1, 0), c("first", "second"))
  harvest <- state_event(1.375, function(time, state, model) {
    state$species["second"] <- 0
    state
  })
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(model, 1, 0:3, solver = solver_control(method = method),
                          extinction = extinction_control(c(0.5, 0.25)), events = list(harvest),
                          steady_state = steady_state_control(consecutive = 1), show_degenerated = FALSE)
    expect_true(all(run$native_calls > 0))
    expect_identical(run$time, c(0, 1, 2))
    expect_identical(run$status, "steady_state")
    log <- extinctions(run)
    expect_identical(log$species, c("first", "second"))
    expect_identical(log$cause, c("threshold", "intervention"))
    expect_lt(abs(log$time[1] - log(2)), 1e-7)
    expect_identical(log$time[2], 1.375)
    expect_identical(unname(biomass_matrix(run)), cbind(c(1, 0, 0), c(1, 1, 0)))
  }
})

test_that("native bindings restore the previous owner after errors and interrupts", {
  a <- decay_model()
  b <- decay_model(2)
  segment <- function(m) .Call(C_endr_segment, m[["plan"]]$cache$pointer, TRUE, 1, numeric())
  outer <- segment(a)
  with_native_segment(outer, {
    for (class in c("error", "interrupt")) {
      caught <- tryCatch(with_native_segment(segment(b), {
        gc()
        signalCondition(structure(list(message = "unwind test", call = NULL),
                                  class = c(class, "condition")))
      }), error = identity, interrupt = identity)
      expect_s3_class(caught, class)
      expect_identical(.Call(C_endr_bound_segment), outer)
    }
  })
  expect_null(.Call(C_endr_bound_segment))
  for (method in c("lsodar", "radau")) {
    bad <- solver_control(method = method, options = list(maxsteps = 1L, hmax = 0.01))
    e <- expect_error(simulate_model(a, 1, 0:1, solver = bad), class = "end_solver_error")
    expect_identical(e$method, method)
    expect_identical(e$engine, "deSolve")
    expect_true(is.finite(e$last_time) && nzchar(e$backend_message))
    for (m in list(a, b, a)) {
      run <- simulate_model(m, 1, 0:1, solver = solver_control(method = method), show_degenerated = FALSE)
      expect_lt(abs(biomass_matrix(run)[2, 1] - exp(-m$mortality[1])), 1e-7)
      expect_true(all(run$native_calls > 0))
    }
  }
})

test_that("saved and legacy models recover native storage without redrawing", {
  spec <- default_model(food_web("cascade", n_species = 8, connectance = 0.25,
                                 tol_connectance = 1, reject_if_disconnected = FALSE),
                        facilitation_layer(connectance = 0.5))
  model <- build_model(spec, seed = 3)
  expected <- simulate_model(model, 0.3, c(0, 0.1), show_degenerated = FALSE)
  legacy <- model
  legacy[["backend"]] <- NULL
  legacy[["plan"]][["cache"]] <- NULL
  legacy_run <- simulate_model(legacy, 0.3, c(0, 0.1), show_degenerated = FALSE)
  expect_true(all(legacy_run$native_calls > 0))
  expect_identical(biomass_matrix(legacy_run), biomass_matrix(expected))
  serialized <- serialize(model, NULL)
  copy <- unserialize(serialized)
  expect_false(.Call(C_endr_plan_alive, copy[["plan"]]$cache$pointer))
  simulate_model(copy, 0.3, c(0, 0.1), show_degenerated = FALSE)
  expect_true(.Call(C_endr_plan_alive, copy[["plan"]]$cache$pointer))

  input <- tempfile()
  output <- tempfile()
  on.exit(unlink(c(input, output)))
  saveRDS(model, input)
  args <- shQuote(c(test_path("fixtures", "resume-native-model.R"), input, output,
                    system.file(package = "endr"), .libPaths()))
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", args),
                    stdout = TRUE, stderr = TRUE)
  expect_null(attr(status, "status"), info = paste(status, collapse = "\n"))
  restored <- readRDS(output)
  expect_identical(restored$web, model$trophic$matrix)
  expect_identical(restored$layer, layer_links(model, "facilitation"))
  expect_identical(restored$biomass, biomass_matrix(expected))
  expect_identical(restored$arity, c(endr_rhs = 6L, endr_root_lsodar = 7L, endr_root_radau = 5L))
  expect_length(restored$crossings, 2L)
  expect_true(all(abs(restored$crossings - log(2)) <= 1e-7))
})

test_that("native root scaling evaluates the slope at every supplied state and excludes pools", {
  model <- build_model(default_model(species(c("falling", "dead", "growing")),
                                     food_web(matrix(FALSE, 3, 3)), nutrient_intake(2, growth_rate = 1),
                                     metabolism(0), mortality(c(2, 0, 0))))
  plan <- model[["plan"]]
  initial <- c(1e-12, 0, 1, 0.5, 1)
  threshold <- c(5e-13, 0, 0.5)
  live <- c(TRUE, FALSE, TRUE)
  segment <- .Call(C_endr_segment, plan$cache$pointer, live, initial, threshold)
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
