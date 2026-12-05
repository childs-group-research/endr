test_that("reference derivatives preserve signed self-links and a masked diet", {
  fish <- build_model(cannibal_spec())
  grazer <- build_model(masked_diet_spec())
  expect_equal(reference_rates(fish, c(1, 1)), c(plant = -0.5, fish = 0.1), tolerance = 1e-14)
  expect_equal(reference_rates(grazer, c(0, 12, 1), c(FALSE, TRUE, TRUE)),
               c(dead = 0, live = -2, grazer = 0.5), tolerance = 1e-14)
  # A zero living prey contributes its diet weight at Hill exponent zero.
  expect_equal(reference_rates(grazer, c(0, 12, 1)),
               c(dead = -3.75, live = -1.25, grazer = 2), tolerance = 1e-14)
})

test_that("kernel eligibility cases have the specified realised laws and active functions", {
  cases <- backend_law_cases()
  for (i in seq_len(nrow(cases))) {
    model <- build_model(cases$spec[[i]])
    plan <- model[["plan"]]
    if (cases$case[i] == "partial") {
      expect_null(plan)
      expect_error(check_model(model), class = "end_incomplete_model")
    } else {
      expect_identical(plan$response, cases$feeding[i])
      expect_identical(plan$growth, cases$growth[i])
      if (cases$case[i] %in% c("full layer", "custom layer")) {
        expect_named(plan$layers, "facilitation")
        form <- if (cases$case[i] == "full layer") default_layer_functions$facilitation else `+`
        expect_identical(plan$layers$facilitation$functional_form, form)
      } else {
        expect_length(plan$layers, 0L)
      }
    }
  }
})

test_that("signed occupancy fixtures straddle both automatic linear cutoffs", {
  cases <- data.frame(size = c(127L, 128L, 128L, 130L), nnz = c(3277L, 3276L, 3277L, 3380L),
                      dense = c(FALSE, FALSE, TRUE, TRUE))
  for (i in seq_len(nrow(cases))) {
    size <- cases$size[i]
    model <- build_model(linear_density_spec(size, cases$nnz[i]))
    plan <- model[["plan"]]
    expect_length(plan$consumer, 0)
    expect_length(plan$producer, size)
    # With unit growth and capacity, the signed matrix is exactly minus crowding.
    occupied <- Matrix::nnzero(-plan$parameters$producers_competition)
    expect_equal(occupied, cases$nnz[i])
    expect_identical(size >= 128 && occupied / size^2 >= 0.20, cases$dense[i])
  }
})
