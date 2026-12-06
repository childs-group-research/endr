test_that("native solves match the independent driver across inoculation and host extinction", {
  web <- food_web(list(grazer = "p"))
  for (selection in list(NULL, host_selectivity(1, .1))) {
    law <- mycorrhizal_intake(c(f = "p"), "P", list(), c(P = 1), turnover = 0, growth_rate = 0,
                              host_supply = 0, fungal_loss = 1, selectivity = selection)
    spec <- default_model(web, law, linear_response(consumption_rate = 0, efficiency = 1),
                          mortality(c(grazer = 0, p = 1)), metabolism(0))
    model <- build_model(spec)
    change <- state_event(.25, function(t, s, m) { s$fungi["f"] <- .5; s$nutrients["P"] <- 2; s })
    later <- state_event(.25, function(t, s, m) { s$fungi["f"] <- 2 * s$fungi["f"]; s })
    events <- list(change, later)
    times <- c(0, .25, .5, 1, 1.5)
    control <- extinction_control(.5)
    steady <- steady_state_control(consecutive = 1)
    for (method in c("lsodar", "radau")) {
      solver <- solver_control(method = method, rtol = 1e-10, atol = 1e-12)
      ref <- integrate_states(model, c(grazer = 1, p = 1, P = 0, f = 0),
                              times, solver, control, steady, events, native = NULL)
      for (input in list(spec, model)) {
        run <- simulate_model(input, 1, times, nutrients = 0, fungi = 0, solver = solver,
                              extinction = control, steady_state = steady, events = events, show_degenerated = FALSE)
        expect_true(all(run$native_calls > 0))
        expect_identical(backend_info(run)$adapter, "native")
        expect_identical(run$time, ref$time)
        expect_identical(run$status, ref$status)
        expect_identical(state_index(run)$name, colnames(ref$states))
        expect_myco_states(cbind(run$biomass, run$nutrients, run$fungi), ref$states)
        log <- extinctions(run)
        expect_identical(log$species, "p")
        expect_identical(log$cause, "threshold")
        expect_lt(abs(log$time - log(2)), 1e-7)
        expect_lt(abs(log$time - ref$log$time[ref$log$species == "p"]), 1e-7)
        expect_myco_states(run$fungi[5,1], exp(-1.25))
      }
    }
  }
})

test_that("restored and nested native plans preserve independent segment state", {
  m <- selective_case(.4)
  p <- m[["plan"]]
  seg <- function(y) .Call(C_endr_segment, p$cache$pointer, TRUE, y, .1)
  y <- rep(1, 4)
  outer <- seg(y)
  with_native_segment(outer, {
    expect_error(with_native_segment(seg(y * 2), stop("inner test")), "inner test")
    expect_identical(.Call(C_endr_bound_segment), outer)
    expect_myco_rates(.Call(C_endr_segment_values, outer, y, FALSE), biomass_rates(0, y, p))
  })
  expect_null(.Call(C_endr_bound_segment))
  input <- tempfile()
  output <- tempfile()
  on.exit(unlink(c(input, output)))
  saveRDS(m, input)
  args <- shQuote(c(test_path("fixtures", "resume-mycorrhizal.R"), input, output,
                    system.file(package = "endr"), .libPaths()))
  result <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", args), stdout = TRUE, stderr = TRUE)
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
  restored <- readRDS(output)
  run <- simulate_model(m, 1, c(0, .1), nutrients = 1, fungi = .3, show_degenerated = FALSE)
  expect_identical(restored$data, as.data.frame(run))
  expect_identical(restored$backend, backend_info(run))
  expect_true(all(restored$calls > 0))
})
