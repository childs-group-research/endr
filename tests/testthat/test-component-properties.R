expect_property_missing <- function(model, path, provider) {
  error <- expect_error(model_property(model, path), class = "end_missing_component")
  expect_identical(error$property, path)
  expect_identical(error$missing, provider)
}

test_that("species and nutrient indices preserve empty and singleton namespaces", {
  empty <- build_model(model_spec())
  for (size in 0:1) {
    model <- build_model(model_spec(species(size), nutrient_nodes(size)))
    for (group in c("species", "nutrients")) {
      labels <- c(species = "s1", nutrients = "n1")[[group]][seq_len(size)]
      ns <- model_property(model, group)
      expect_setequal(names(ns), c("names", "number", "index"))
      expect_identical(ns$names, labels)
      expect_identical(ns$number, size)
      expect_identical(ns$index, setNames(seq_along(labels), labels))
      expect_identical(ns$names[size + 1L], NA_character_)
      if (size == 1L) expect_identical(ns$names[1L], labels)
    }
  }
  for (group in c("species", "nutrients")) {
    provider <- if (group == "species") "species" else "nutrient_nodes"
    for (path in c(group, paste(group, c("names", "index", "number"), sep = "."))) {
      expect_property_missing(empty, path, provider)
    }
  }
})

test_that("structural role masks support labelled, reordered, range and logical selectors", {
  species_names <- c("fish", "alga", "snail", "kelp")
  model <- build_model(model_spec(species(species_names),
                                  food_web(list(fish = c("alga", "snail"), snail = "alga"))))
  no_web <- build_model(model_spec(species(species_names)))
  positions <- list(producers = c(2L, 4L), consumers = c(1L, 3L),
                    prey = c(2L, 3L), tops = c(1L, 4L))
  keys <- c("mask", "number", "indices", "sparse_index", "dense_index")
  for (group in names(positions)) {
    members <- positions[[group]]
    role <- model_property(model, group)
    expect_setequal(names(role), c(keys, if (group == "producers") "matrix"))
    expected <- setNames(seq_along(species_names) %in% members, species_names)
    expect_true(role$mask[[members[1L]]])
    expect_true(role$mask[[species_names[members[1L]]]])
    for (idx in list(c(4L, 1L), 2:4, c(FALSE, TRUE, TRUE, FALSE))) {
      expect_identical(role$mask[idx], expected[idx])
    }
    for (key in keys) expect_property_missing(no_web, paste(group, key, sep = "."), "food_web")
  }
  for (path in c("producers.matrix", paste0("trophic.", c("matrix", "n_links", "levels",
                                                           "herbivory_matrix", "carnivory_matrix")))) {
    expect_property_missing(no_web, path, "food_web")
  }
  expect_setequal(names(model$trophic), c("matrix", "n_links", "levels", "herbivory_matrix", "carnivory_matrix"))
  loop <- build_model(model_spec(food_web(list(fish = "fish"))))
  expect_identical(loop$trophic$n_links, 1L)
  expect_equal(loop$trophic$levels, c(fish = 0.5), tolerance = 1e-14)
  # The closed two-node cycle has singular I - A. Its minimum-norm solution
  # to the least-squares trophic-level system is zero at both species.
  cycle <- build_model(model_spec(food_web(list(a = "b", b = "a"))))
  expect_equal(cycle$trophic$levels, c(a = 0, b = 0), tolerance = 1e-14)
})

test_that("rate and nutrient properties are exposed under their canonical R names", {
  labels <- c("snail", "alga")
  base <- model_spec(species(labels), food_web(list(snail = "alga")), nutrient_nodes("P"))
  structure_only <- build_model(base)
  spec <- add_components(base, body_mass(c(alga = 1, snail = 4)), metabolic_class("all_ectotherms"),
    temperature(275), hill_exponent(2), growth_rate(3), carrying_capacity(5),
    mortality(0.25), metabolism(0.5), maximum_consumption(6), consumption_rate(0.75),
    intraspecific_interference(1), half_saturation_density(1.5),
    consumers_preferences(1), efficiency(0.5), attack_rate(2), handling_time(3),
    producers_competition(data.frame(producer = "alga", competitor = "alga", value = 0)),
    nutrient_supply(2), nutrient_turnover(0.25), nutrient_concentration(0.5),
    nutrient_half_saturation(0.75))
  model <- build_model(spec)
  # All numeric constants are integers or exact fractions in binary.
  values <- list(body_mass = c(4, 1), metabolic_class = c("ectotherm", "producer"),
    growth_rate = c(0, 3), carrying_capacity = c(0, 5), metabolism = c(0.5, 0.5),
    mortality = c(0.25, 0.25), maximum_consumption = c(6, 0), consumption_rate = c(0.75, 0),
    intraspecific_interference = c(1, 0), half_saturation_density = c(1.5, 0))
  values <- lapply(values, setNames, labels)
  values$temperature <- 275
  values$hill_exponent <- 2
  values$nutrients.supply <- c(P = 2)
  values$nutrients.turnover <- c(P = 0.25)
  values$nutrients.concentration <- matrix(0.5, 1, 1, dimnames = list("alga", "P"))
  values$nutrients.half_saturation <- matrix(0.75, 1, 1, dimnames = list("alga", "P"))
  feeding <- c(consumers.preferences = 1, efficiency = 0.5, attack_rate = 2, handling_time = 3)
  for (path in names(feeding)) {
    weights <- matrix(0, 2, 2, dimnames = list(labels, labels))
    weights["snail", "alga"] <- feeding[[path]]
    values[[path]] <- weights
  }
  values$producers.competition.matrix <- matrix(0, 2, 2, dimnames = list(labels, labels))
  values$producers.competition.mask <- values$producers.competition.matrix != 0
  values$producers.competition.mask["alga", "alga"] <- TRUE
  expect_setequal(setdiff(property_names(model), property_names(structure_only)), names(values))
  for (path in names(values)) {
    observed <- model_property(model, path)
    if (path %in% c(names(feeding), "producers.competition.matrix", "producers.competition.mask")) {
      expect_s4_class(observed, "sparseMatrix")
      observed <- as.matrix(observed)
    }
    expect_identical(observed, values[[path]], label = path)
    id <- sub("^nutrients[.]", "nutrient_", path)
    if (path == "consumers.preferences") id <- "consumers_preferences"
    if (startsWith(path, "producers.competition.")) id <- "producers_competition"
    expect_property_missing(structure_only, path, id)
  }
  expect_setequal(names(model$producers$competition), c("matrix", "mask"))
  expect_setequal(names(model$nutrients), c("names", "number", "index", "turnover", "supply",
                                          "concentration", "half_saturation"))
  for (alias in c("A", "trophic.A", "S", "richness", "species.richness", "species.label",
                  "nutrients.richness", "nutrients.label", "preys", "r", "K", "d", "x", "y",
                  "alpha", "M", "T", "h", "w", "e")) {
    expect_error(model_property(model, alias), class = "end_input_error")
  }
  revised <- build_model(replace_component(replace_component(spec, temperature(295)), hill_exponent(1)))
  expect_identical(c(model$temperature, model$hill_exponent), c(275, 2))
  expect_identical(c(revised$temperature, revised$hill_exponent), c(295, 1))
})

test_that("each layer namespace distinguishes eligible links, realised links and effect data", {
  base <- model_spec(species(c("fish", "alga", "snail", "kelp")),
                     food_web(list(fish = c("alga", "snail"), snail = "alga")))
  structure_only <- build_model(base)
  bare <- build_model(model_spec())
  links <- list(competition = list(kelp = "alga"), facilitation = list(snail = "alga"),
                interference = list(fish = "snail"), refuge = list(kelp = "snail"))
  form <- function(x, dx) x + 3 * dx
  for (layer in names(links)) {
    spec <- base + layer_topology(layer, links[[layer]]) + layer_intensity(layer, 0)
    fields <- c("potential_links", "links", "intensity")
    if (layer != "interference") {
      fields <- c(fields, "functional_form")
      spec <- spec + layer_functional_form(layer, form)
    }
    model <- build_model(spec)
    group <- model_property(model, layer)
    expect_setequal(names(group), fields)
    expect_identical(names(model_property(structure_only, layer)), "potential_links")
    for (field in c("potential_links", "links")) {
      path <- paste(layer, field, sep = ".")
      ns <- model_property(model, path)
      expect_setequal(names(ns), c("matrix", "number"))
      expected <- if (field == "links") layer_links(model, layer) else potential_links(model, layer)
      expect_identical(ns$matrix, expected)
      expect_equal(ns$number, sum(expected), tolerance = 0)
      provider <- if (field == "links") paste0(layer, "_topology") else "food_web"
      unavailable <- if (field == "links") structure_only else bare
      for (key in c(path, paste(path, c("matrix", "number"), sep = "."))) {
        expect_property_missing(unavailable, key, provider)
      }
    }
    expect_identical(group$intensity, 0)
    expect_property_missing(structure_only, paste0(layer, ".intensity"), paste0(layer, "_intensity"))
    if (layer != "interference") {
      expect_identical(group$functional_form(2, 0.5), 3.5)
      expect_property_missing(structure_only, paste0(layer, ".functional_form"),
                              paste0(layer, "_functional_form"))
      expect_error(model_property(model, paste0(layer, ".fn")), class = "end_input_error")
    }
  }
})
