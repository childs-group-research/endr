test_that("explicit logistic growth retains nutrient topology with and without a full layer", {
  labels <- c("alga", "kelp", "grazer")
  nutrients <- c("N", "P")
  web <- species(labels) + food_web(list(grazer = "alga"))
  spec <- default_model(web, logistic_growth(), nutrient_nodes(nutrients))
  expected <- matrix(c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE), 3L,
                     dimnames = list(labels, nutrients))
  cases <- list(bioenergetic_response = spec,
                classic_response = spec + competition_layer(list(kelp = "alga")))
  for (response in names(cases)) {
    model <- build_model(cases[[response]])
    expect_true(has_component(model, response))
    expect_false(has_component(model, "nutrient_intake"))
    expect_identical(as.matrix(adjacency_matrix(model, target = "nutrients")), expected)
    run <- simulate_model(model, initial = 0.3, times = c(0, 0.2))
    index <- state_index(run)
    expect_identical(index$name, labels)
    expect_identical(index$compartment, rep("species", 3L))
    expect_identical(dim(nutrient_matrix(run)), c(2L, 0L))
  }
})

test_that("orphan layer parts expose their topology without activating feeding or growth effects", {
  labels <- c("alga", "kelp", "grazer", "limpet")
  web <- species(labels) + food_web(list(grazer = "alga", limpet = "alga"))
  spec <- default_model(web)
  solve <- function(model) {
    biomass_matrix(simulate_model(model, initial = c(0.6, 0.3, 0.2, 0.1), times = 0:2))
  }
  baseline <- solve(spec)
  edges <- list(competition = list(kelp = "alga"), facilitation = list(grazer = "alga"),
                interference = list(grazer = "limpet"), refuge = list(kelp = "alga"))
  for (layer in names(edges)) {
    link <- edges[[layer]]
    parts <- layer_topology(layer, link) + layer_intensity(layer, 3)
    if (layer != "interference") {
      parts <- parts + layer_functional_form(layer, function(x, dx) stop("inactive form called"))
    }
    model <- build_model(spec + parts)
    expect_false(has_component(model, paste0(layer, "_layer")))
    expect_true(has_component(model, "bioenergetic_response"))
    expected <- matrix(FALSE, 4L, 4L, dimnames = list(labels, labels))
    expected[names(link), link[[1L]]] <- TRUE
    expect_identical(as.matrix(adjacency_matrix(model, edge = layer)), expected)
    # Identical equations, starting conditions, solver and observation grid.
    expect_identical(solve(model), baseline)
  }
})

test_that("inferred, explicit and duplicate logistic parents choose the same growth law", {
  web <- food_web(list(grazer = "alga"))
  inferred <- default_model(web)
  explicit <- inferred + logistic_growth()
  duplicate <- explicit + logistic_growth()
  reference <- biomass_matrix(simulate_model(inferred, 0.3, 0:2))
  for (spec in list(explicit, duplicate)) {
    model <- build_model(spec)
    expect_true(has_component(model, "logistic_growth"))
    expect_identical(biomass_matrix(simulate_model(model, 0.3, 0:2)), reference)
  }
  records <- components(build_model(duplicate))
  expect_identical(records$path[records$id == "logistic_growth"], c("roots[2]", "roots[3]"))
  conflict <- expect_error(build_model(explicit + nutrient_intake()), class = "end_component_conflict")
  expect_setequal(conflict$id, c("logistic_growth", "nutrient_intake"))
})
