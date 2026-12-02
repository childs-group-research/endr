layer_default_web <- function() {
  species(c("snail", "kelp", "urchin", "eelgrass")) +
    food_web(list(snail = "kelp", urchin = c("kelp", "eelgrass")))
}

layer_default_cases <- function() {
  list(competition = list(make = competition_layer, edge = list(eelgrass = "kelp")),
       facilitation = list(make = facilitation_layer, edge = list(snail = "kelp")),
       interference = list(make = interference_layer, edge = list(snail = "urchin")),
       refuge = list(make = refuge_layer, edge = list(eelgrass = "kelp")))
}

test_that("each complete layer selects logistic growth and classic feeding, even with zero links", {
  web <- layer_default_web()
  cases <- layer_default_cases()
  catalog <- component_catalog("nontrophic_layer")
  expect_setequal(catalog$id, paste0(names(cases), "_layer"))
  expect_true(all(catalog$family == "nontrophic_layer" & catalog$variant == "composite"))
  empty <- data.frame(from = character(), to = character())
  for (name in names(cases)) {
    case <- cases[[name]]
    id <- paste0(name, "_layer")
    children <- paste(name, c("topology", "intensity", if (name != "interference") "functional_form"),
                      sep = "_")
    expect_setequal(component_catalog(id)$requires[[1]], c(children, "body_mass", "metabolic_class"))
    for (topology in list(case$edge, empty)) {
      layer <- case$make(topology)
      model <- build_model(default_model(web, layer))
      expect_true(has_component(layer, "nontrophic_layer"))
      expect_true(has_component(model, "nontrophic_layer"))
      expect_true(has_component(model, id))
      expect_true(has_component(model, "logistic_growth"))
      expect_true(has_component(model, "classic_response"))
      expect_false(has_component(model, "bioenergetic_response"))
      rows <- components(model)
      expect_identical(rows$origin[match(children, rows$id)], rep("embedded", length(children)))
      expect_identical(rows$variant[match(c("growth_rate", "carrying_capacity", "attack_rate",
                                           "handling_time", "metabolism"), rows$id)],
                       c("miele2019", "scalar", "miele2019", "miele2019", "miele2019"))
      expect_identical(rows$origin[match(c("body_mass", "metabolic_class"), rows$id)], rep("hook", 2L))
    }
  }
})

test_that("manual layers depend on their traits and independently supplied children", {
  web <- layer_default_web()
  masses <- body_mass(2)
  classes <- metabolic_class("all_invertebrates")
  cases <- layer_default_cases()
  for (name in names(cases)) {
    case <- cases[[name]]
    layer <- case$make(case$edge)
    for (trait in c("body_mass", "metabolic_class")) {
      other <- if (trait == "body_mass") classes else masses
      condition <- expect_error(build_model(model_spec(web, layer, other)), class = "end_missing_component")
      expect_true(trait %in% condition$missing)
    }
    base <- model_spec(web, masses, classes)
    child <- layer_topology(name, case$edge)
    detached <- case$make(topology = NULL, intensity = NULL)
    expect_error(build_model(base + detached + child), class = "end_missing_component")
    expect_error(build_model(base + detached + layer_intensity(name, 2)), class = "end_missing_component")
    resolved <- build_model(base + detached + child + layer_intensity(name, 2))
    rows <- components(resolved)
    expect_identical(rows$origin[match(paste0(name, c("_topology", "_intensity")), rows$id)],
                     rep("explicit", 2L))
    expect_true(has_component(resolved, "nontrophic_layer"))
    expect_false(has_component(resolved, "functional_response"))
    expect_false(has_component(resolved, "producer_growth"))
    # The omitted child uses intensity one. Equal declarations coalesce.
    expect_true(has_component(build_model(base + layer + layer_intensity(name, 1)), paste0(name, "_intensity")))
    expect_error(build_model(base + layer + layer_intensity(name, 2)), class = "end_component_conflict")
    if (name != "interference") {
      needs_form <- case$make(case$edge, functional_form = NULL)
      expect_error(build_model(base + needs_form), class = "end_missing_component")
      resolved <- build_model(base + needs_form + layer_functional_form(name, function(x, dx) x + dx))
      rows <- components(resolved)
      expect_identical(rows$variant[match(paste0(name, "_functional_form"), rows$id)], "function")
    }
  }
})

test_that("independent topology, intensity and functional form leave the layer inactive", {
  web <- layer_default_web()
  cases <- layer_default_cases()
  for (name in names(cases)) {
    children <- list(layer_topology(name, cases[[name]]$edge), layer_intensity(name, 0))
    if (name != "interference") children <- c(children, list(layer_functional_form(name)))
    for (child in children) {
      model <- build_model(default_model(web, child))
      expect_true(has_component(model, components(child)$id))
      expect_false(has_component(model, "nontrophic_layer"))
      expect_false(has_component(model, paste0(name, "_layer")))
      expect_true(has_component(model, "bioenergetic_response"))
    }
  }
})

test_that("full layers reject non-classic feeding and nutrient growth under either policy", {
  web <- layer_default_web()
  traits <- body_mass(1) + metabolic_class("all_invertebrates")
  cases <- layer_default_cases()
  empty <- data.frame(from = character(), to = character())
  incompatible <- list(bioenergetic_response = bioenergetic_response(),
                       linear_response = linear_response(), nutrient_intake = nutrient_intake())
  for (name in names(cases)) {
    layer <- cases[[name]]$make(empty)
    for (assemble in list(model_spec, default_model)) {
      for (id in names(incompatible)) {
        condition <- expect_error(build_model(assemble(web, traits, incompatible[[id]], layer)),
                                  class = "end_component_conflict")
        expect_true(id %in% condition$id)
      }
    }
    # Nutrient data also select the incompatible parent when growth is inferred.
    expect_error(build_model(default_model(web, layer, nutrient_nodes("N"))), class = "end_component_conflict")
  }
})

test_that("all layers can coexist with temperature and explicit logistic growth with structural nutrients", {
  web <- layer_default_web()
  cases <- layer_default_cases()
  layers <- Reduce(`+`, lapply(cases, function(case) case$make(case$edge)))
  warm <- build_model(default_model(web, layers, temperature(298.15)))
  ids <- paste0(names(cases), "_layer")
  expect_true(all(vapply(ids, function(id) has_component(warm, id), logical(1))))
  expect_true(has_component(warm, "classic_response"))
  rows <- components(warm)
  thermal_rates <- c("growth_rate", "carrying_capacity", "attack_rate", "handling_time", "metabolism")
  expect_identical(rows$variant[match(thermal_rates, rows$id)], rep("binzer2016", length(thermal_rates)))
  for (assemble in list(model_spec, default_model)) {
    model <- build_model(assemble(web, body_mass(1), metabolic_class("all_invertebrates"),
                                  layers, logistic_growth(), classic_response(), nutrient_nodes("N")))
    expect_true(has_component(model, "logistic_growth"))
    expect_false(has_component(model, "nutrient_intake"))
    expect_identical(model$nutrients$names, "N")
  }
  # Julia's default-model temperature guard takes precedence over layer conflicts.
  for (law in list(bioenergetic_response(), linear_response())) {
    condition <- expect_error(build_model(default_model(web, temperature(), layers, law)),
                              class = "end_component_conflict")
    expect_setequal(condition$id, c("temperature", components(law)$id[1L]))
  }
})
