kelp_layer_example <- function() {
  labels <- c("snail", "kelp", "urchin", "eelgrass")
  web <- species(labels) + food_web(list(snail = "kelp", urchin = c("kelp", "eelgrass")))
  # Actor and recipient are in columns one and two respectively.
  mask <- function(from, to) {
    value <- matrix(FALSE, 4L, 4L, dimnames = list(labels, labels))
    value[cbind(from, to)] <- TRUE
    value
  }
  eligible <- list(competition = mask(c(2, 4), c(4, 2)),
                   facilitation = mask(c(1, 1, 2, 3, 3, 4), c(2, 4, 4, 2, 4, 2)),
                   interference = mask(c(1, 3), c(3, 1)),
                   refuge = mask(c(2, 4), c(4, 2)))
  realised <- list(competition = eligible$competition, facilitation = mask(1, 2),
                   interference = eligible$interference, refuge = mask(4, 2))
  constructors <- list(competition = competition_layer, facilitation = facilitation_layer,
                       interference = interference_layer, refuge = refuge_layer)
  list(labels = labels, web = web, eligible = eligible, realised = realised, constructors = constructors)
}

test_that("layer bundles preserve declaration order and check named settings", {
  refuge <- refuge_layer(list(eelgrass = "kelp"))
  form <- function(x, dx) x * (1 + 2 * dx)
  bundle <- nontrophic_layers(refuge, facilitation = list(topology = list(snail = "kelp"),
                                                          functional_form = form))
  roots <- components(bundle)
  expect_identical(roots$id[roots$origin == "explicit"], c("refuge_layer", "facilitation_layer"))
  model <- build_model(default_model(kelp_layer_example()$web, bundle))
  expect_identical(model$facilitation$functional_form, form)
  expect_identical(components(nontrophic_layers(refuge = refuge)), components(refuge))
  expect_s3_class(nontrophic_layers(), "end_bundle")
  expect_equal(nrow(components(nontrophic_layers())), 0L)
  expect_error(nontrophic_layers(refuge, refuge), class = "end_input_error")
  expect_error(nontrophic_layers(facilitation = refuge), class = "end_input_error")
  expect_error(nontrophic_layers(ref = list(topology = list(eelgrass = "kelp"))),
               class = "end_input_error")
  expect_error(nontrophic_layers(refuge = list(top = list(eelgrass = "kelp"))),
               class = "end_input_error")
  expect_error(nontrophic_layers(layer_intensity("refuge", 1)), class = "end_input_error")
})

test_that("the kelp web exposes four eligible and realised actor-by-recipient masks", {
  kelp <- kelp_layer_example()
  # Deterministic equivalents of the complete competition and interference
  # draws in the guide. Facilitation and refuge each use a single directed link.
  layers <- nontrophic_layers(
    competition = list(topology = kelp$realised$competition),
    facilitation = list(topology = data.frame(from = "snail", to = "kelp"), intensity = 0.3),
    interference_layer(list(snail = "urchin", urchin = "snail")),
    refuge = refuge_layer(list(eelgrass = "kelp"))
  )
  model <- build_model(default_model(kelp$web) + layers)
  for (layer in names(kelp$eligible)) {
    eligible <- potential_links(model, layer)
    realised <- layer_links(model, layer)
    for (matrix in list(eligible, realised)) {
      expect_true(inherits(matrix, "sparseMatrix"))
      expect_type(as.matrix(matrix), "logical")
      expect_identical(dimnames(matrix), list(kelp$labels, kelp$labels))
    }
    expect_identical(as.matrix(eligible), kelp$eligible[[layer]])
    expect_identical(as.matrix(realised), kelp$realised[[layer]])
    group <- model_property(model, layer)
    expect_identical(group$potential_links$matrix, eligible)
    expect_identical(group$links$matrix, realised)
    expect_equal(group$potential_links$number, sum(kelp$eligible[[layer]]), tolerance = 0)
    expect_equal(group$links$number, sum(kelp$realised[[layer]]), tolerance = 0)
  }
})

test_that("standalone and separately provided topologies accept matrices, tables and lists", {
  kelp <- kelp_layer_example()
  for (layer in names(kelp$constructors)) {
    make <- kelp$constructors[[layer]]
    target <- kelp$realised[[layer]]
    pairs <- which(target, arr.ind = TRUE)
    indices <- data.frame(from = pairs[, 1L], to = pairs[, 2L])
    named <- data.frame(from = kelp$labels[indices$from], to = kelp$labels[indices$to])
    # Reorder the two axes independently before supplying a sparse matrix.
    sparse <- Matrix::Matrix(target[c(3, 2, 4, 1), c(4, 3, 1, 2)], sparse = TRUE)
    for (data in list(sparse, unname(1L * target), indices, named, split(named$to, named$from))) {
      topology <- layer_topology(layer, data)
      child <- build_model(model_spec(kelp$web, topology))
      expect_identical(as.matrix(layer_links(child, layer)), target)
      expect_false(has_component(child, "nontrophic_layer"))
      composite <- if (layer == "interference") {
        make(topology = NULL, intensity = NULL)
      } else {
        make(topology = NULL, intensity = NULL, functional_form = NULL) + layer_functional_form(layer)
      }
      full <- build_model(default_model(kelp$web, composite, topology, layer_intensity(layer, 0)))
      expect_identical(as.matrix(layer_links(full, layer)), target)
      expect_true(has_component(full, paste0(layer, "_layer")))
    }
  }
})

test_that("refuge can target a consumer that is prey and interference requires shared prey", {
  web <- food_web(list(snail = "alga", fish = "snail", clam = "alga", moss = character()))
  model <- build_model(model_spec(web))
  refuge <- potential_links(model, "refuge")
  expect_true(refuge["moss", "snail"])
  expect_false(refuge["snail", "moss"])
  expect_false(refuge["alga", "moss"])
  expect_false(refuge["moss", "fish"])
  competition <- potential_links(model, "competition")
  expect_false(competition["moss", "snail"])
  interference <- potential_links(model, "interference")
  expect_true(interference["snail", "clam"])
  expect_false(interference["snail", "fish"])
  expect_error(build_model(model_spec(web, layer_topology("interference", list(snail = "fish")))),
               class = "end_input_error")
})

test_that("queries distinguish an absent food web, a missing topology and an empty topology", {
  kelp <- kelp_layer_example()
  no_web <- build_model(model_spec(species(kelp$labels)))
  web <- build_model(model_spec(kelp$web))
  blank <- matrix(FALSE, 4L, 4L, dimnames = list(kelp$labels, kelp$labels))
  for (layer in names(kelp$constructors)) {
    expect_error(potential_links(no_web, layer), class = "end_missing_component")
    expect_error(build_model(model_spec(species(kelp$labels), layer_topology(layer, blank))),
                 class = "end_missing_component")
    expect_identical(as.matrix(potential_links(web, layer)), kelp$eligible[[layer]])
    absent <- expect_error(layer_links(web, layer), class = "end_missing_component")
    expect_identical(absent$missing, paste0(layer, "_topology"))
    partial <- build_model(model_spec(kelp$web, layer_intensity(layer, 1)))
    expect_error(layer_links(partial, layer), class = "end_missing_component")
    expect_identical(as.matrix(potential_links(partial, layer)), kelp$eligible[[layer]])
    empty <- build_model(model_spec(kelp$web, layer_topology(layer, blank)))
    expect_identical(as.matrix(layer_links(empty, layer)), blank)
    expect_equal(model_property(empty, paste0(layer, ".links.number")), 0, tolerance = 0)
  }
  for (query in list(layer_links, potential_links)) {
    expect_error(query(web, "refu"), class = "end_input_error")
    expect_error(query(model_spec(kelp$web), "refuge"), class = "end_input_error")
  }
})

test_that("layer input checks reject invalid edges and preserve valid unpaired arrows", {
  kelp <- kelp_layer_example()
  for (layer in names(kelp$constructors)) {
    resolve <- function(x) build_model(model_spec(kelp$web, layer_topology(layer, x)))
    target <- kelp$realised[[layer]]
    first <- which(target, arr.ind = TRUE)[1L, ]
    positive <- data.frame(from = kelp$labels[first[1L]], to = kelp$labels[first[2L]])
    expect_error(resolve(rbind(positive, positive)), class = "end_input_error")
    repeated <- setNames(list(rep(positive$to, 2L)), positive$from)
    expect_error(resolve(repeated), class = "end_input_error")
    expect_error(resolve(list(kelp = "kelp")), class = "end_input_error")
    expect_error(resolve(list(unknown = "kelp")), class = "end_input_error")
    expect_error(resolve(data.frame(from = 1L, to = 5L)), class = "end_input_error")
    expect_error(resolve(data.frame(from = NA_character_, to = "kelp")), class = "end_input_error")
    expect_error(resolve(data.frame(consumer = "snail", resource = "kelp")), class = "end_input_error")
    wrong <- target
    wrong[1L, 1L] <- TRUE
    expect_error(resolve(wrong), class = "end_input_error")
    partial <- target
    dimnames(partial) <- list(kelp$labels, NULL)
    duplicate <- target
    rownames(duplicate)[2L] <- rownames(duplicate)[1L]
    nonbinary <- target * 1L
    nonbinary[1L, 1L] <- 2L
    missing <- target
    missing[1L, 1L] <- NA
    for (invalid in list(partial, duplicate, nonbinary, missing, matrix(FALSE, 3L, 3L),
                         matrix(FALSE, 3L, 4L))) {
      expect_error(resolve(invalid), class = "end_input_error")
    }
    impossible <- switch(layer, competition = list(snail = "kelp"), facilitation = list(kelp = "snail"),
                         interference = list(snail = "kelp"), refuge = list(snail = "kelp"))
    expect_error(resolve(impossible), class = "end_input_error")
  }
  unpaired <- build_model(model_spec(kelp$web, layer_topology("competition", list(eelgrass = "kelp"))))
  expect_true(layer_links(unpaired, "competition")["eelgrass", "kelp"])
  expect_false(layer_links(unpaired, "competition")["kelp", "eelgrass"])
})
