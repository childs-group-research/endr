sampling_web <- function() {
  plants <- c("kelp", "alga", "reed")
  species(c("snail", plants, "limpet", "urchin")) +
    food_web(list(snail = plants, limpet = plants, urchin = plants))
}

draw_test_layer <- function(web, layer, ..., seed = 17) {
  model <- build_model(model_spec(web, layer_topology(layer, ...)), seed = seed)
  as.matrix(layer_links(model, layer))
}

test_that("each layer samples its eligible links with its documented symmetry default", {
  web <- sampling_web()
  model <- build_model(model_spec(web))
  for (layer in c("competition", "facilitation", "interference", "refuge")) {
    eligible <- as.matrix(potential_links(model, layer))
    symmetric <- layer %in% c("competition", "interference")
    count <- if (symmetric) 2L else 1L
    links <- draw_test_layer(web, layer, n_links = count)
    expect_identical(links, draw_test_layer(web, layer, n_links = count, symmetric = symmetric))
    expect_identical(dimnames(links), dimnames(eligible))
    expect_type(links, "logical")
    expect_equal(sum(links), count)
    expect_false(any(links & !eligible))
    expect_identical(identical(links, t(links)), symmetric)
    expect_identical(draw_test_layer(web, layer, connectance = 1), eligible)
    expect_false(any(draw_test_layer(web, layer, connectance = 0)))
    directed <- draw_test_layer(web, layer, n_links = 1L, symmetric = FALSE)
    expect_equal(sum(directed), 1)
    expect_true(all(eligible[directed]))
    # Use an entirely reciprocal pool for explicit symmetric facilitation.
    # On the other three layers the original test web already has that property.
    reciprocal_web <- if (layer == "facilitation") {
      species(c("kelp", "alga", "reed")) + food_web(matrix(FALSE, 3L, 3L))
    } else web
    pair <- draw_test_layer(reciprocal_web, layer, n_links = 2L, symmetric = TRUE)
    expect_equal(sum(pair), 2)
    expect_identical(pair, t(pair))
  }
})

test_that("connectance rounds directed counts or unordered pairs and respects capacity", {
  web <- sampling_web()
  # Six directed competition links give three unordered pairs. Half of
  # three rounds to two pairs; one sixth of three rounds to zero pairs.
  expect_equal(sum(draw_test_layer(web, "competition", connectance = 0.5)), 4)
  expect_equal(sum(draw_test_layer(web, "competition", connectance = 1/6)), 0)
  # There are 15 directed facilitation links on the same web.
  expect_equal(sum(draw_test_layer(web, "facilitation", connectance = 0.5)), 8)
  expect_equal(sum(draw_test_layer(web, "facilitation", connectance = 1/6)), 2)
  for (layer in c("competition", "interference", "refuge")) {
    expect_error(draw_test_layer(web, layer, n_links = 8, symmetric = TRUE), class = "end_error")
    expect_error(draw_test_layer(web, layer, n_links = 3, symmetric = TRUE), class = "end_error")
  }
  expect_error(draw_test_layer(web, "facilitation", n_links = 16), class = "end_error")
  empty <- species("kelp") + food_web(matrix(FALSE, 1L, 1L))
  for (layer in c("competition", "facilitation", "interference", "refuge")) {
    for (connectance in c(0, 0.5, 1)) {
      expect_false(any(draw_test_layer(empty, layer, connectance = connectance)))
    }
    expect_false(any(draw_test_layer(empty, layer, n_links = 0)))
    expect_error(draw_test_layer(empty, layer, n_links = 2), class = "end_error")
  }
})

test_that("layer requests require exactly one valid explicit or random topology", {
  web <- sampling_web()
  edge <- list(alga = "kelp")
  for (args in list(list(n_links = 1, connectance = 0.5), list(topology = edge, n_links = 0),
                    list(topology = edge, connectance = 0), list(topology = edge, symmetric = TRUE),
                    list(n_links = -1), list(n_links = 0.5), list(n_links = Inf),
                    list(n_links = NA_real_), list(n_links = c(1, 2)), list(connectance = -0.1),
                    list(connectance = 1.1), list(connectance = NaN), list(connectance = c(0, 1)),
                    list(n_links = 1, symmetric = 1), list(n_links = 1, symmetric = NA),
                    list(n_links = 1, symmetric = c(TRUE, FALSE)))) {
    expect_error(do.call(layer_topology, c(list(layer = "competition"), args)), class = "end_error")
    expect_error(do.call(competition_layer, args), class = "end_error")
  }
  # Explicit asymmetric competition remains usable after adding random options.
  raw <- build_model(default_model(web, competition_layer(edge)))
  expect_true(layer_links(raw, "competition")["alga", "kelp"])
  expect_false(layer_links(raw, "competition")["kelp", "alga"])
})

test_that("the catalogue, pipes and named layer bundles expose the random constructors", {
  for (layer in c("competition", "facilitation", "interference", "refuge")) {
    rows <- component_catalog(paste0(layer, "_topology"))
    variants <- match(c("n_links", "connectance"), rows$variant)
    expect_false(anyNA(variants))
    expect_true(all(vapply(rows$requires[variants], function(ids) "food_web" %in% ids, logical(1))))
  }
  base <- default_model(sampling_web())
  piped <- base |>
    competition_layer(n_links = 2) |>
    refuge_layer(topology = NULL) |>
    layer_topology("refuge", connectance = 0.5, symmetric = FALSE)
  bundle <- nontrophic_layers(competition = list(n_links = 2L),
                              refuge = list(connectance = 0.5, symmetric = FALSE))
  a <- build_model(piped, seed = 15)
  b <- build_model(base + bundle, seed = 15)
  for (layer in c("competition", "refuge")) {
    expect_true(has_component(a, paste0(layer, "_layer")))
    expect_identical(layer_links(a, layer), layer_links(b, layer))
  }
})

test_that("seeded layer-only builds restore the caller's stream on success and later failure", {
  withr::local_preserve_seed()
  first <- layer_topology("competition", n_links = 2L)
  good <- model_spec(sampling_web(), first)
  # Competition is sampled first; the refuge request then exceeds capacity.
  bad <- good + layer_topology("refuge", n_links = 100L)
  for (present in c(TRUE, FALSE)) {
    set.seed(34)
    saved <- .GlobalEnv$.Random.seed
    if (!present) rm(".Random.seed", envir = .GlobalEnv)
    check_rng <- function() {
      expect_identical(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE), present)
      if (present) expect_identical(.GlobalEnv$.Random.seed, saved)
    }
    sampled <- build_model(good, seed = 2)
    check_rng()
    expect_identical(layer_links(build_model(good, seed = 2), "competition"),
                     layer_links(sampled, "competition"))
    expect_error(build_model(bad, seed = 2), class = "end_error")
    check_rng()
  }
})

test_that("equivalent declarations share one draw and conflicting requests consume none", {
  withr::local_preserve_seed()
  web <- sampling_web()
  set.seed(91)
  before <- .GlobalEnv$.Random.seed
  layer <- competition_layer(n_links = 2)
  same <- layer_topology("competition", n_links = 2L, symmetric = TRUE)
  single <- default_model(web, layer)
  duplicate <- single + same
  invisible(capture.output(print(duplicate)))
  expect_identical(.GlobalEnv$.Random.seed, before)
  both <- build_model(duplicate)
  after <- .GlobalEnv$.Random.seed
  expect_false(identical(after, before))
  set.seed(91)
  once <- build_model(single)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(layer_links(both, "competition"), layer_links(once, "competition"))
  providers <- components(both)
  expect_setequal(providers$origin[providers$id == "competition_topology"], c("embedded", "explicit"))
  for (other in list(layer_topology("competition", n_links = 4),
                     layer_topology("competition", n_links = 2, symmetric = FALSE),
                     layer_topology("competition", connectance = 1/3),
                     layer_topology("competition", list(alga = "kelp")))) {
    expect_error(build_model(single + other), class = "end_component_conflict")
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
  random_web <- food_web("cascade", n_species = 8, connectance = 0.25)
  conflict <- model_spec(random_web, layer, layer_topology("competition", n_links = 4))
  expect_error(build_model(conflict), class = "end_component_conflict")
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("recipe recovery freezes every provider path or replays its original request", {
  withr::local_preserve_seed()
  web <- sampling_web()
  spec <- default_model(web, competition_layer(n_links = 2), layer_topology("competition", n_links = 2),
                        refuge_layer(topology = NULL), layer_topology("refuge", connectance = 0.5),
                        layer_topology("facilitation", n_links = 3))
  model <- build_model(spec, seed = 11)
  frozen <- model_recipe(model)
  recipe <- model_recipe(model, freeze_random = FALSE)
  expect_identical(recipe, spec)
  rows <- components(frozen)
  topologies <- endsWith(rows$id, "_topology")
  expect_identical(rows$variant[topologies], rep("matrix", 4L))
  expect_identical(rows$origin[topologies], c("embedded", "explicit", "explicit", "explicit"))
  set.seed(88)
  before <- .GlobalEnv$.Random.seed
  replayed <- build_model(frozen)
  expect_identical(.GlobalEnv$.Random.seed, before)
  seeded <- build_model(recipe, seed = 11)
  for (layer in c("competition", "refuge", "facilitation")) {
    expected <- layer_links(model, layer)
    expect_identical(layer_links(replayed, layer), expected)
    expect_identical(layer_links(seeded, layer), expected)
  }
  expect_false(has_component(replayed, "facilitation_layer"))
})

test_that("joint sampling draws the web first and layers in canonical order regardless of declarations", {
  withr::local_preserve_seed()
  web <- food_web("cascade", n_species = 12L, connectance = 0.18, tol_connectance = 1,
                  reject_if_disconnected = FALSE)
  names <- c("competition", "facilitation", "interference", "refuge")
  requests <- lapply(names, layer_topology, connectance = 0.5)
  # Advance one stream through the five independent public requests in the
  # documented order. The web from seed 7 has at least 12 eligible links in each layer.
  set.seed(7)
  sampled <- build_model(model_spec(web))
  raw <- food_web(sampled$trophic$matrix)
  expected <- lapply(seq_along(names), function(i) {
    layer_links(build_model(model_spec(raw, requests[[i]])), names[i])
  })
  for (terms in list(c(list(web), requests), c(rev(requests), list(web)))) {
    model <- build_model(do.call(model_spec, terms), seed = 7)
    expect_identical(model$trophic$matrix, sampled$trophic$matrix)
    for (i in seq_along(names)) expect_identical(layer_links(model, names[i]), expected[[i]])
    fixed <- build_model(model_recipe(model), seed = 99)
    expect_identical(fixed$trophic$matrix, sampled$trophic$matrix)
    for (i in seq_along(names)) expect_identical(layer_links(fixed, names[i]), expected[[i]])
  }
})
