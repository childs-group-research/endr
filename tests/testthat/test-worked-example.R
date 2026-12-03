test_that("both vignette workflows reproduce the grazer and alga reference trajectory", {
  script <- system.file("examples", "alga-grazer.R", package = "endr", mustWork = TRUE)
  output <- tempfile(fileext = ".pdf")
  example <- new.env(parent = globalenv())
  grDevices::pdf(output)
  tryCatch(
    sys.source(script, envir = example),
    finally = grDevices::dev.off()
  )
  expect_gt(file.size(output), 0)
  unlink(output)

  reference <- utils::read.csv(test_path("fixtures", "alga-grazer", "trajectory.csv"))
  expected <- as.matrix(reference[c("alga", "grazer")])
  piped_run <- simulate_model(example$piped_model, example$initial, example$times,
                              solver = example$control, extinction = NULL)
  for (run in list(example$run, piped_run)) {
    biomass <- biomass_matrix(run)
    expect_identical(run$time, reference$time)
    expect_identical(dimnames(biomass), dimnames(expected))
    expect_true(all(abs(biomass - expected) <= 2e-7 + 1e-6 * abs(expected)))
  }
  expect_identical(round(example$last, 6), c(alga = 0.092531, grazer = 0.168433))
})
