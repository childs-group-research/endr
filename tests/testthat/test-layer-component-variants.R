test_that("direct, embedded and separate random layer topologies realise the same links", {
  web <- food_web(list(snail = "kelp", urchin = c("kelp", "eelgrass")))
  constructors <- list(competition = competition_layer, facilitation = facilitation_layer,
                       interference = interference_layer, refuge = refuge_layer)
  for (layer in names(constructors)) {
    make <- constructors[[layer]]
    topology <- layer_topology(layer, n_links = 1L, symmetric = FALSE)
    direct <- build_model(default_model(web, make(n_links = 1L, symmetric = FALSE)), seed = 57L)
    embedded <- build_model(default_model(web, make(topology)), seed = 57L)
    separate <- build_model(default_model(web, make(topology = NULL), topology), seed = 57L)
    target <- layer_links(direct, layer)
    expect_equal(sum(target), 1)
    expect_identical(layer_links(embedded, layer), target)
    expect_identical(layer_links(separate, layer), target)
    expect_identical(model_property(direct, paste0(layer, ".intensity")), 1)
    for (child in c("topology", "intensity")) {
      id <- paste(layer, child, sep = "_")
      expected <- if (child == "intensity") "scalar" else c("matrix", "edges", "n_links", "connectance")
      expect_setequal(component_catalog(id)$variant, expected)
    }
  }
})

test_that("layer intensities and functions can be inspected without a topology", {
  for (layer in c("competition", "facilitation", "interference", "refuge")) {
    for (bad in list(-1, Inf, NA_real_, c(0, 1))) {
      expect_error(layer_intensity(layer, bad), class = "end_input_error")
    }
    intensity <- layer_intensity(layer, 0L)
    standalone <- build_model(model_spec(intensity))
    expect_identical(model_property(standalone, paste0(layer, ".intensity")), 0)
    expect_false(has_component(standalone, "nontrophic_layer"))
  }

  # Evaluate the inspected default at original quantity 4 and pressure 0.5.
  expected <- c(competition = 2, facilitation = 6, refuge = 4 / 1.5)
  for (layer in names(expected)) {
    id <- paste0(layer, "_functional_form")
    path <- paste0(layer, ".functional_form")
    expect_setequal(component_catalog(id)$variant, c("default", "function"))
    model <- build_model(model_spec(layer_functional_form(layer)))
    expect_equal(model_property(model, path)(4, 0.5), unname(expected[layer]), tolerance = 1e-14)
    add <- build_model(model_spec(layer_functional_form(layer, `+`)))
    expect_identical(model_property(add, path)(4, 0.5), 4.5)
    expect_error(layer_functional_form(layer, function(x, dx, third) 1), class = "end_input_error")
  }
  expect_error(layer_functional_form("interference", `+`), class = "end_input_error")
  expect_error(interference_layer(n_links = 0, functional_form = `+`), class = "end_input_error")
})

test_that("a primitive effect uses R's two-argument call at simulation time", {
  labels <- c("alga", "kelp")
  base <- default_model(species(labels), food_web(matrix(FALSE, 2, 2)), growth_rate(0),
                        metabolism(0), mortality(0),
                        competition_layer(list(kelp = "alga"), functional_form = NULL))
  initial <- c(alga = 1, kelp = 2)
  run <- function(model) simulate_model(model, initial, 0:1)

  unary <- build_model(base + layer_functional_form("competition", sqrt))
  expect_identical(check_model(unary), unary)
  error <- expect_error(run(unary), class = "end_input_error")
  expect_identical(error$id, "competition_functional_form")
  expect_identical(error$species, "alga")
  expect_match(conditionMessage(error), "sqrt")

  # With no intrinsic growth or losses, + adds the incoming kelp biomass
  # to the alga's rate. Kelp has no incoming link, so its biomass stays at 2.
  binary <- build_model(base + layer_functional_form("competition", `+`))
  expect_equal(biomass_matrix(run(binary))[2L, ], c(alga = 3, kelp = 2), tolerance = 1e-12)
})

test_that("layer constructors use the exact R names for Julia multiplex arguments", {
  for (layer in c("t", "cpt", "fac", "itf", "ref")) {
    expect_error(layer_intensity(layer, 1), class = "end_input_error")
  }
  for (arg in c("A", "I", "F", "C", "L", "sym")) {
    settings <- setNames(list(1L), arg)
    expect_error(nontrophic_layers(competition = settings), class = "end_input_error")
  }
})
