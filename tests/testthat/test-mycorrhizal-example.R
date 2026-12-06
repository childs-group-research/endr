test_that("the installed clover and ryegrass examples reproduce the two mappings and their native trajectories", {
  script <- system.file("examples", "mycorrhizal-community.R", package = "endr", mustWork = TRUE)
  example <- new.env(parent = globalenv())
  sys.source(script, envir = example)
  stock_names <- c("nitrate", "labile_P", "bound_P")
  plant_names <- c("clover", "ryegrass")
  fungus_names <- c("f1", "f2")
  roots <- matrix(c(1, 1, 0, 1, 1, 0), 2, byrow = TRUE, dimnames = list(plant_names, stock_names))
  fungi <- matrix(c(0, 0, .8, 0, .2, .4), 2, byrow = TRUE, dimnames = list(fungus_names, stock_names))

  for (model in list(example$profile_model, example$table_model)) {
    m <- model$mycorrhiza
    expect_identical(m$hosts, c(f1 = "clover", f2 = "clover"))
    expect_identical(m$stocks, c(nitrate = "N", labile_P = "P", bound_P = "P"))
    expect_identical(m$classes, c("N", "P"))
    expect_identical(as.matrix(m$root_access), roots)
    expect_identical(as.matrix(m$fungal_access), fungi)
  }

  for (run in list(example$profile_run, example$table_run)) {
    expect_identical(run$time, as.double(0:5))
    expect_identical(state_index(run)$name, c(plant_names, stock_names, fungus_names))
    expect_identical(backend_info(run)$adapter, "native")
    expect_identical(backend_info(run)$feeding_stage, "empty")
    expect_gt(run$native_calls[["rhs"]], 0)
  }
  for (extract in list(biomass_matrix, nutrient_matrix, fungal_matrix)) {
    expect_myco_states(extract(example$profile_run), extract(example$table_run))
  }
  # f2 is unfunded over this short interval and loses biomass at rate one.
  selective <- fungal_matrix(example$selective_run)
  expect_myco_states(selective[, "f2"], .5 * exp(-example$selective_run$time))
  expect_gt(selective[2, "f1"], selective[2, "f2"])
})
