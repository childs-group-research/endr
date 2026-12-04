test_that("standalone link-count and connectance targets give the same single draw", {
  for (draw in list(cascade_model, niche_model)) {
    by_count <- withr::with_seed(2, list(draw(8, n_links = 16L), draw(8, n_links = 16L)))
    by_fraction <- withr::with_seed(2, list(draw(8, connectance = 0.25), draw(8, 0.25)))
    expect_identical(by_count, by_fraction)
    expect_false(identical(by_count[[1L]], by_count[[2L]]))
    first <- by_count[[1L]]
    expect_type(first, "logical")
    expect_identical(dim(first), c(8L, 8L))
    expect_null(dimnames(first))
    # The first R draw at this seed misses the target in both generators.
    expect_false(sum(first) == 16L)
    expect_false(any(first[8L, ]))
    if (identical(draw, cascade_model)) {
      expect_false(any(first[lower.tri(first, diag = TRUE)]))
    } else {
      # Species are sorted by decreasing niche rank. Each diet is an interval.
      for (i in seq_len(nrow(first))) expect_true(all(diff(which(first[i, ])) == 1L))
    }
    method <- if (identical(draw, cascade_model)) "cascade" else "niche"
    constrained <- food_web(method, n_species = 8, connectance = 0.25,
                            tol_connectance = 0, reject_if_disconnected = FALSE,
                            reject_cycles = FALSE, max_iterations = 1)
    expect_error(build_model(model_spec(constrained), seed = 2), class = "end_generation_error")
  }
})

test_that("a standalone cascade accepts the empty and complete ranked webs", {
  size <- 5L
  empty <- matrix(FALSE, size, size)
  complete <- upper.tri(empty)
  withr::with_seed(7, {
    expect_identical(cascade_model(size, connectance = 0), empty)
    expect_identical(cascade_model(size, n_links = 0L), empty)
    expect_identical(cascade_model(size, connectance = (size - 1) / (2 * size)), complete)
    expect_identical(cascade_model(size, n_links = 10L), complete)
    expect_identical(cascade_model(1L, n_links = 0L), matrix(FALSE, 1, 1))
  })
})

test_that("standalone generators reject incompatible targets before drawing", {
  for (draw in list(cascade_model, niche_model)) {
    for (invalid in list(list(8), list(8, connectance = 0.25, n_links = 16),
                         list(8, n_links = -1), list(8, n_links = 1.5),
                         list(8, connectance = -0.1), list(8, connectance = Inf),
                         list(0, connectance = 0.1), list(2.5, connectance = 0.1),
                         list(8, connectance = 0.25, max_iterations = 10))) {
      expect_error(do.call(draw, invalid), class = "end_input_error")
    }
  }
  expect_error(cascade_model(5, n_links = 11), class = "end_input_error")
  expect_error(cascade_model(5, connectance = 0.41), class = "end_input_error")
  expect_error(niche_model(8, n_links = 0), class = "end_input_error")
  expect_error(niche_model(8, connectance = 0.5), class = "end_input_error")
  expect_error(niche_model(8, n_links = 32), class = "end_input_error")
})
