# Keep each test independent, including the case where the caller has never
# initialized R's random-number generator.
with_web_test_rng <- function(code) {
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) saved <- .GlobalEnv$.Random.seed
  on.exit({
    if (had_seed) {
      assign(".Random.seed", saved, .GlobalEnv)
    } else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  force(code)
}

# Non-empty directed paths. In particular, a self-link makes its node cyclic.
web_reachability <- function(x) {
  for (k in seq_len(nrow(x))) {
    x <- x | outer(x[, k], x[k, ], "&")
  }
  x
}

test_that("standalone draws use the current stream and preserve rank and interval constraints", {
  with_web_test_rng({
    for (draw in list(cascade_model, niche_model)) {
      set.seed(12)
      before <- .GlobalEnv$.Random.seed
      result <- draw(8, connectance = 0.25)
      expect_false(identical(.GlobalEnv$.Random.seed, before))
      expect_true(is.matrix(result) && is.logical(result))
      expect_identical(dim(result), c(8L, 8L))
      set.seed(12)
      expect_identical(draw(8, n_links = 16L), result)
      expect_false(any(result[8, ]))
      if (identical(draw, cascade_model)) {
        expect_false(any(result[lower.tri(result, diag = TRUE)]))
      } else {
        for (i in seq_len(nrow(result))) {
          resources <- which(result[i, ])
          if (length(resources)) expect_identical(resources, seq(min(resources), max(resources)))
        }
      }
    }
    complete_cascade <- cascade_model(8, connectance = 7/16)
    expect_identical(unname(complete_cascade), upper.tri(matrix(FALSE, 8, 8)))
  })
})

test_that("cycle and connectivity filters independently reject and retry niche draws", {
  with_web_test_rng({
    draw <- function() niche_model(6, connectance = 0.2)
    request <- function(acyclic, connected) {
      model_spec(food_web("niche", n_species = 6, connectance = 0.2,
                          tol_connectance = 0.5, reject_cycles = acyclic,
                          reject_if_disconnected = connected, max_iterations = 2L))
    }
    set.seed(1)
    first <- draw()
    second <- draw()
    expect_true(any(diag(web_reachability(first))))
    expect_false(any(diag(web_reachability(second))))
    expect_false(all(web_reachability(second | t(second))))
    cycle_filtered <- build_model(request(TRUE, FALSE), seed = 1)
    expect_identical(unname(as.matrix(cycle_filtered$trophic$matrix)), unname(second))

    set.seed(3)
    first <- draw()
    second <- draw()
    expect_false(all(web_reachability(first | t(first))))
    expect_true(all(web_reachability(second | t(second))))
    expect_true(any(diag(web_reachability(second))))
    connected <- build_model(request(FALSE, TRUE), seed = 3)
    expect_identical(unname(as.matrix(connected$trophic$matrix)), unname(second))
  })
})

test_that("constraints accept inclusive tolerances in link or connectance units", {
  # The first niche draw has ten links, one more than nine. round(0.1*9) is one.
  niche <- food_web("niche", n_species = 6, n_links = 9, reject_if_disconnected = FALSE,
                    max_iterations = 1L)
  expect_identical(build_model(model_spec(niche), seed = 3)$trophic$n_links, 10L)
  # The first cascade draw has nineteen links, exactly three outside the target.
  cascade <- food_web("cascade", n_species = 8, connectance = 0.25,
                      tol_connectance = 3/64, reject_if_disconnected = FALSE,
                      max_iterations = 1L)
  model <- build_model(model_spec(cascade), seed = 2)
  expect_identical(model$trophic$n_links, 19L)
  expect_equal(mean(as.matrix(model$trophic$matrix)), 0.25 + 3/64, tolerance = 0)
  close <- food_web("cascade", n_species = 8, connectance = 0.25, tol_connectance = 2/64,
                    reject_if_disconnected = FALSE, max_iterations = 1L)
  expect_error(build_model(model_spec(close), seed = 2), class = "end_generation_error")
  default_cascade <- food_web("cascade", n_species = 8, connectance = 0.25)
  model <- build_model(model_spec(default_cascade), seed = 12)
  adjacency <- as.matrix(model$trophic$matrix)
  expect_lte(abs(mean(adjacency) - 0.25), 0.025)
  expect_true(all(web_reachability(adjacency | t(adjacency))))
})

test_that("construction is deterministic and equivalent random roots share one draw", {
  with_web_test_rng({
    set.seed(43)
    before <- .GlobalEnv$.Random.seed
    for (generator in c("niche", "cascade")) {
      recipe <- food_web(generator, n_species = 8L, connectance = 0.25,
                         tol_connectance = 1, reject_if_disconnected = FALSE)
      terms <- recipe + recipe
      labels <- paste0("taxon-", rev(seq_len(8L)))
      spec <- model_spec(terms, species(labels))
      invisible(capture.output(print(recipe), print(terms), print(spec)))
      expect_identical(.GlobalEnv$.Random.seed, before)

      set.seed(43)
      draw <- if (generator == "niche") niche_model else cascade_model
      expected <- draw(8, connectance = 0.25)
      stream_after_one <- .GlobalEnv$.Random.seed
      set.seed(43)
      model <- build_model(spec)
      expect_identical(.GlobalEnv$.Random.seed, stream_after_one)
      expect_identical(dimnames(model$trophic$matrix), list(labels, labels))
      expect_identical(unname(as.matrix(model$trophic$matrix)), unname(expected))
      providers <- components(model)
      expect_setequal(providers$path[providers$id == "food_web"], c("roots[1]", "roots[2]"))
      set.seed(43)
    }
    first <- food_web("cascade", n_species = 8, connectance = 0.25)
    other <- food_web("cascade", n_species = 8, connectance = 0.30)
    expect_error(build_model(model_spec(first + other)), class = "end_component_conflict")
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_error(build_model(model_spec(first, food_web(matrix(0, 8, 8)))),
                 class = "end_component_conflict")
    expect_identical(.GlobalEnv$.Random.seed, before)
  })
})

test_that("seeded builds restore the caller's RNG on success, exhaustion and later errors", {
  with_web_test_rng({
    request <- food_web("cascade", n_species = 8, connectance = 0.25,
                        tol_connectance = 1, reject_if_disconnected = FALSE)
    # No 8 by 8 binary matrix has exactly this positive connectance.
    impossible <- food_web("niche", n_species = 8, connectance = 0.201, tol_connectance = 0,
                           reject_if_disconnected = FALSE, max_iterations = 3L)
    invalid_data <- model_spec(request, growth_rate(c(absent = 1)))
    for (initially_seeded in c(TRUE, FALSE)) {
      set.seed(53)
      before <- .GlobalEnv$.Random.seed
      if (!initially_seeded) rm(".Random.seed", envir = .GlobalEnv)
      check_caller <- function() {
        expect_identical(exists(".Random.seed", .GlobalEnv, inherits = FALSE), initially_seeded)
        if (initially_seeded) expect_identical(.GlobalEnv$.Random.seed, before)
      }
      build_model(model_spec(request), seed = 9)
      check_caller()
      error <- tryCatch(build_model(model_spec(impossible), seed = 9), end_generation_error = identity)
      expect_s3_class(error, "end_generation_error")
      expect_identical(error$generator, "niche")
      expect_equal(error$target, 0.201, tolerance = 0)
      expect_equal(error$tolerance, 0, tolerance = 0)
      expect_identical(error$attempts, 3L)
      check_caller()
      expect_error(build_model(invalid_data, seed = 9), class = "end_input_error")
      check_caller()
    }
  })
})

test_that("recovered recipes freeze labelled realisations or replay the original request", {
  for (generator in c("niche", "cascade")) {
    labels <- paste0("node", 8:1)
    web <- food_web(generator, n_species = 8, connectance = 0.25,
                    tol_connectance = 1, reject_if_disconnected = FALSE)
    spec <- default_model(species(labels), web, web)
    model <- build_model(spec, seed = 3)
    fixed <- model_recipe(model)
    original <- model_recipe(model, freeze_random = FALSE)
    expect_identical(original, spec)
    rows <- components(fixed)
    expect_identical(rows$variant[rows$id == "food_web"], rep("matrix", 2L))
    expect_identical(build_model(fixed, seed = 99)$trophic$matrix, model$trophic$matrix)
    expect_identical(build_model(original, seed = 3)$trophic$matrix, model$trophic$matrix)
    expect_false(identical(as.matrix(build_model(original, seed = 99)$trophic$matrix),
                           as.matrix(model$trophic$matrix)))
    expect_identical(build_model(fixed)$species$names, labels)
    expect_identical(model_recipe(model, freeze_random = FALSE), original)
  }
})

test_that("random web inputs reject inconsistent targets, bounds and controls", {
  for (args in list(
    list("niche", n_species = 0, connectance = 0.25),
    list("niche", n_species = 8.5, connectance = 0.25),
    list("niche", n_species = 8), list("niche", n_species = 8, connectance = 0.2, n_links = 12),
    list("niche", n_species = 8, connectance = 0.5), list("niche", n_species = 8, n_links = 33),
    list("cascade", n_species = 8, connectance = 0.45), list("cascade", n_species = 8, n_links = 16),
    list("niche", n_species = 8, n_links = 8.5), list("niche", n_species = 8, n_links = 3),
    list("cascade", n_species = 8, connectance = 0.05, reject_if_disconnected = TRUE),
    list("niche", n_species = 8, n_links = 12, tol_connectance = 0.01),
    list("niche", n_species = 8, connectance = 0.25, tol_links = 1),
    list("niche", n_species = 8, n_links = 12, tol_links = 0.1),
    list("cascade", n_species = 8, connectance = 0.2, tol_connectance = -1),
    list("niche", n_species = 8, connectance = 0.2, tol_connectance = Inf),
    list("cascade", n_species = 8, connectance = 0.2, max_iterations = 0),
    list("niche", n_species = 8, connectance = 0.2, max_iterations = 1.5),
    list("niche", n_species = 8, connectance = 0.2, reject_cycles = 1),
    list("niche", n_species = 8, connectance = 0.2, reject_if_disconnected = NA),
    list(matrix(0, 2, 2), tol_connectance = 0.1),
    list(data.frame(consumer = "vole", resource = "grass"), reject_cycles = FALSE)
  )) {
    expect_error(do.call(food_web, args), class = "end_input_error")
  }
})
