test_that("zero connectance gives an edgeless web with every requested species", {
  labels <- c("kelp", "limpet", "wrack", "mussel", "crab")
  empty <- matrix(FALSE, 5L, 5L, dimnames = list(labels, labels))
  for (generator in c("niche", "cascade")) {
    web <- food_web(generator, n_species = 5, connectance = 0, reject_if_disconnected = FALSE,
                    reject_cycles = TRUE, max_iterations = 1L)
    spec <- model_spec(species(labels), web)
    model <- build_model(spec, seed = 3)
    expect_identical(as.matrix(model$trophic$matrix), empty)
    expect_identical(model$trophic$n_links, 0L)
    expect_length(disconnected_components(model), 5L)
    frozen <- model_recipe(model)
    rows <- components(frozen)
    expect_identical(rows$variant[rows$id == "food_web"], "matrix")
    expect_identical(as.matrix(build_model(frozen, seed = 11)$trophic$matrix), empty)
    expect_identical(model_recipe(model, freeze_random = FALSE), spec)

    # A single vertex is connected even without a feeding link.
    single <- food_web(generator, n_species = 1L, connectance = 0)
    adjacency <- build_model(model_spec(single), seed = 3)$trophic$matrix
    expect_identical(unname(as.matrix(adjacency)), matrix(FALSE, 1L, 1L))
  }
})

test_that("standalone zero connectance gives an all-FALSE logical matrix", {
  withr::local_seed(13)
  for (draw in list(cascade_model, niche_model)) {
    for (n in c(1L, 5L)) {
      expect_identical(draw(n, connectance = 0), matrix(FALSE, n, n))
    }
  }
  expect_error(niche_model(5, n_links = 0L), class = "end_input_error")
  expect_error(food_web("niche", n_species = 5, n_links = 0L, reject_if_disconnected = FALSE),
               class = "end_input_error")
})

test_that("positive targets below the connected minimum can realise sparse webs", {
  # Exactly two feeding links among five species cannot connect all five.
  for (generator in c("niche", "cascade")) {
    by_fraction <- food_web(generator, n_species = 5, connectance = 2/25, tol_connectance = 0,
                            reject_if_disconnected = FALSE)
    model <- build_model(model_spec(by_fraction), seed = 17)
    expect_identical(model$trophic$n_links, 2L)
    expect_gt(length(disconnected_components(model)), 1L)
    if (generator == "niche") {
      by_count <- food_web("niche", n_species = 5, n_links = 2L, tol_links = 0,
                           reject_if_disconnected = FALSE)
      from_count <- build_model(model_spec(by_count), seed = 17)
      expect_identical(from_count$trophic$matrix, model$trophic$matrix)
    }
    # No matrix of this size has a fractional link. The ordinary retry limit applies.
    impossible <- food_web(generator, n_species = 5, connectance = 1.5/25, tol_connectance = 0,
                           reject_if_disconnected = FALSE, max_iterations = 2L)
    error <- expect_error(build_model(model_spec(impossible), seed = 17), class = "end_generation_error")
    expect_identical(error$attempts, 2L)
  }
})

test_that("the connected minimum for five species is exactly four links", {
  for (generator in c("niche", "cascade")) {
    for (target in c(0, 2/25)) {
      expect_error(food_web(generator, n_species = 5, connectance = target), class = "end_input_error")
    }
    minimum <- food_web(generator, n_species = 5, connectance = 4/25, tol_connectance = 0)
    model <- build_model(model_spec(minimum), seed = 17)
    expect_identical(model$trophic$n_links, 4L)
    expect_length(disconnected_components(model), 1L)
  }
  expect_error(food_web("niche", n_species = 5, n_links = 2L), class = "end_input_error")
})
