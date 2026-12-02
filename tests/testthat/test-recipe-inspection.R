test_that("replacement branches a flattened recipe in place and preserves earlier runs", {
  nodes <- species(c("alga", "grazer"))
  web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
  shared <- nodes + (mortality(0) + web)
  spec <- default_model(shared)
  original <- build_model(spec)
  provenance <- components(original)
  initial <- c(grazer = 0.1, alga = 0.5)
  times <- c(0, 0.1)
  run <- simulate_model(original, initial, times, extinction = NULL)
  saved <- biomass_matrix(run)

  values <- model_property(original, "mortality")
  values["grazer"] <- 1
  branch <- replace_component(model_recipe(original), mortality(values))
  expect_identical(branch, default_model(nodes, mortality(values), web))
  expect_identical(model_recipe(original, freeze_random = FALSE), spec)
  expect_identical(model_recipe(original, freeze_random = TRUE), spec)
  expect_identical(components(shared)$id, c("species", "mortality", "food_web"))

  changed <- build_model(branch)
  expect_identical(changed$mortality, c(alga = 0, grazer = 1))
  roots <- components(branch)
  expect_identical(roots$variant, c("names", "map", "edges"))
  expect_identical(roots$path, sprintf("roots[%d]", 1:3))
  expect_identical(roots$origin, rep("explicit", 3))
  result <- simulate_model(changed, initial, times, extinction = NULL)
  expect_lt(biomass_matrix(result)[2, "grazer"], saved[2, "grazer"])

  expect_identical(original$mortality, c(alga = 0, grazer = 0))
  expect_identical(components(original), provenance)
  expect_identical(components(build_model(model_recipe(original))), provenance)
  expect_identical(biomass_matrix(run), saved)
  expect_identical(components(spec)$variant, c("names", "scalar", "edges"))
})

test_that("only one matching explicit root can be replaced", {
  h <- hill_exponent(1)
  law <- bioenergetic_response(hill_exponent = h)
  owned <- model_spec(law)
  expect_error(replace_component(owned, hill_exponent(2)), class = "end_input_error")
  replacement <- replace_component(owned, bioenergetic_response(hill_exponent = 2))
  expect_identical(replacement, model_spec(bioenergetic_response(hill_exponent = 2)))
  expect_identical(owned, model_spec(law))

  repeated <- model_spec(h + h)
  duplicate <- tryCatch(replace_component(repeated, hill_exponent(2)), end_error = identity)
  expect_s3_class(duplicate, "end_input_error")
  expect_setequal(duplicate$path, c("roots[1]", "roots[2]"))
  expect_identical(components(repeated)$variant, c("scalar", "scalar"))
  expect_error(replace_component(owned, h + mortality(0)), class = "end_input_error")
  expect_error(replace_component(build_model(model_spec()), h), class = "end_input_error")
  expect_error(model_recipe(model_spec()), class = "end_input_error")
  expect_error(model_recipe(build_model(model_spec()), freeze_random = NA), class = "end_input_error")
})

test_that("model inspection follows the realized providers and their origins", {
  web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
  spec <- default_model(web)
  model <- build_model(spec)
  partial <- build_model(model_spec(web))
  expect_setequal(components(partial)$id, c("species", "food_web"))
  expect_false(has_component(partial, "functional_response"))
  for (id in c("species", "functional_response", "bioenergetic_response", "body_mass")) {
    expect_false(has_component(spec, id), info = id)
    expect_true(has_component(model, id), info = id)
  }
  providers <- components(model)
  expect_identical(providers$origin[providers$id == "food_web"], "explicit")
  expect_identical(providers$origin[providers$id == "species"], "implied")
  expect_identical(providers$origin[providers$id == "body_mass"], "hook")
  law <- providers[providers$family == "functional_response", ]
  expect_identical(law$id, "bioenergetic_response")
  expect_identical(law$origin, "default")
  expect_error(replace_component(model_recipe(model), hill_exponent(1)),
               class = "end_input_error")
  expect_identical(build_model(model_recipe(model) + hill_exponent(1))$hill_exponent, 1)
})

test_that("exact property paths enumerate available values and return independent copies", {
  nodes <- species(c("alga", "grazer"))
  empty <- build_model(model_spec())
  expect_identical(property_names(empty), character())
  partial <- build_model(model_spec(nodes))
  expect_true("species.names" %in% property_names(partial))
  expect_false("trophic.matrix" %in% property_names(partial))
  missing <- tryCatch(model_property(partial, "trophic.matrix"), end_missing_component = identity)
  expect_s3_class(missing, "end_missing_component")
  expect_identical(missing$missing, "food_web")

  web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
  model <- build_model(default_model(nodes, web))
  paths <- property_names(model)
  expect_identical(paths, sort(unique(paths)))
  expect_true(all(c("species.names", "trophic.matrix", "growth_rate", "hill_exponent",
                    "consumers.preferences", "producers.competition.mask") %in% paths))
  expect_false(any(c("recipe", "records", "plan", "A") %in% paths))
  expect_identical(model_property(model, "species.names"), model$species$names)
  expect_identical(model_property(model, "trophic.matrix"), model$trophic$matrix)
  expect_identical(model_property(model, "producers.competition.mask"), model$producers$competition$mask)
  expect_identical(model_property(model, "consumers.preferences"), model$consumers$preferences)
  expect_identical(model_property(model, "hill_exponent"), 2)
  expect_identical(model_property(model, "growth_rate")[["alga"]], 1)
  expect_identical(model_property(model, "growth_rate")[[2]], 0)
  for (invalid in c("speci.names", "species.nam", "trophic.mat", "A", "plan")) {
    expect_error(model_property(model, invalid), class = "end_input_error")
  }
  expect_error(model$producers$comp, class = "end_input_error")
  expect_error(model$growth_rate[1] <- 9, class = "end_input_error")
  mass <- model_property(model, "body_mass")
  mass["grazer"] <- 20
  expect_equal(model$body_mass[["grazer"]], 10, tolerance = 1e-12)
  matrix_copy <- model_property(model, "consumers.preferences")
  matrix_copy["grazer", "alga"] <- 0
  expect_equal(model$consumers$preferences["grazer", "alga"], 1, tolerance = 0)
})

test_that("labelled role indices and diet masks include the right species and links", {
  labels <- c("fish", "moss", "grazer", "alga")
  edges <- data.frame(consumer = c("fish", "grazer", "fish"),
                      resource = c("alga", "alga", "grazer"))
  model <- build_model(model_spec(species(labels), food_web(edges)))
  expect_identical(model$species$number, 4L)
  expect_identical(model$species$index, c(fish = 1L, moss = 2L, grazer = 3L, alga = 4L))
  expect_identical(model$trophic$n_links, 3L)
  expect_equal(model$trophic$levels, c(fish = 2.5, moss = 1, grazer = 2, alga = 1),
               tolerance = 1e-12)

  indices <- list(producers = c(2L, 4L), consumers = c(1L, 3L),
                  prey = c(3L, 4L), tops = c(1L, 2L))
  for (name in names(indices)) {
    role <- model_property(model, name)
    positions <- indices[[name]]
    members <- labels[positions]
    expect_identical(role$mask, setNames(labels %in% members, labels))
    expect_identical(role$number, length(members))
    expect_identical(role$indices, positions)
    expect_identical(role$sparse_index, setNames(positions, members))
    expect_identical(role$dense_index, setNames(seq_along(members), members))
  }

  empty <- matrix(FALSE, 4, 4, dimnames = list(labels, labels))
  herbivory <- carnivory <- producer_pairs <- empty
  herbivory[c("fish", "grazer"), "alga"] <- TRUE
  carnivory["fish", "grazer"] <- TRUE
  producer_pairs[c("moss", "alga"), c("moss", "alga")] <- TRUE
  expect_identical(as.matrix(model$trophic$herbivory_matrix), herbivory)
  expect_identical(as.matrix(model$trophic$carnivory_matrix), carnivory)
  expect_identical(as.matrix(model$trophic$matrix), herbivory | carnivory)
  expect_identical(as.matrix(model$producers$matrix), producer_pairs)
})

test_that("catalogue identifies implemented recipe variants and expansion dependencies", {
  catalogue <- component_catalog()
  expect_named(catalogue, c("id", "family", "variant", "requires", "can_imply",
                            "can_embed", "conflicts"))
  expect_identical(anyDuplicated(catalogue[c("id", "variant")]), 0L)
  for (field in c("requires", "can_imply", "can_embed", "conflicts")) {
    expect_type(catalogue[[field]], "list")
    expect_true(all(vapply(catalogue[[field]], is.character, logical(1))))
  }
  raw_node <- c("scalar", "vector", "map")
  miele_node <- c(raw_node, "miele2019")
  expected <- list(
    species = c("count", "names"), food_web = c("matrix", "edges"),
    logistic_growth = "composite", bioenergetic_response = "composite",
    body_mass = "z", metabolic_class = "all_invertebrates",
    hill_exponent = "scalar", growth_rate = miele_node, metabolism = miele_node,
    mortality = miele_node, maximum_consumption = miele_node, carrying_capacity = raw_node,
    intraspecific_interference = raw_node, half_saturation_density = raw_node,
    efficiency = c("scalar", "matrix", "edges", "miele2019"),
    consumers_preferences = c("scalar", "matrix", "edges", "homogeneous"),
    producers_competition = c("scalar", "diagonal")
  )
  for (id in names(expected)) {
    rows <- component_catalog(id)
    expect_true(all(rows$id == id), info = id)
    expect_true(all(expected[[id]] %in% rows$variant), info = id)
  }
  laws <- component_catalog("functional_response")
  expect_true(all(laws$family == "functional_response"))
  expect_true("bioenergetic_response" %in% laws$id)
  feeding <- component_catalog("bioenergetic_response")
  expect_true(all(c("efficiency", "hill_exponent", "consumers_preferences",
                    "maximum_consumption", "half_saturation_density",
                    "intraspecific_interference") %in% feeding$can_embed[[1]]))
  weights <- component_catalog("efficiency")
  for (variant in c("matrix", "edges")) {
    expect_true("food_web" %in% weights$can_imply[[match(variant, weights$variant)]])
  }
  scalar <- weights[weights$variant == "scalar", ]
  expect_true("food_web" %in% scalar$requires[[1]])
  expect_false("food_web" %in% scalar$can_imply[[1]])
  rates <- component_catalog("metabolism")
  expect_true(all(c("body_mass", "metabolic_class") %in%
                    rates$requires[[match("miele2019", rates$variant)]]))
  for (invalid in c("scalar", "functional_resp", "made_up")) {
    expect_error(component_catalog(invalid), class = "end_input_error")
  }
})

test_that("printing recipes and models shows recognizable variants and declared order", {
  node <- species("alga")
  bundle <- node + mortality(0)
  spec <- model_spec(bundle)
  model <- build_model(spec)
  render <- function(x) paste(capture.output(print(x)), collapse = "\n")
  expect_match(render(model_spec()), "0|[Ee]mpty")
  expect_match(render(node), "species")
  expect_match(render(node), "names")
  for (x in list(bundle, spec, model)) {
    printed <- render(x)
    expect_match(printed, "scalar")
    expect_match(printed, "mortality")
    expect_match(printed, "species")
    expect_lt(as.integer(regexpr("species", printed)), as.integer(regexpr("mortality", printed)))
  }
})
