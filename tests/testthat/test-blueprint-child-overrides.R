test_that("a positional web implies species and replays with a separate declaration", {
  links <- matrix(c(FALSE, TRUE, FALSE, FALSE), 2, 2)
  web <- food_web(links)
  child <- blueprint_children(web)
  expect_identical(child$component, "species")
  expect_identical(child$relation, "implied")
  expect_identical(child$blueprint, list(NULL))
  expect_identical(build_model(model_spec(web))$species$names, c("s1", "s2"))

  labels <- c("alga", "grazer")
  spec <- model_spec(species(labels), web)
  model <- build_model(spec)
  dimnames(links) <- list(labels, labels)
  expect_identical(as.matrix(model$trophic$matrix), links)
  replay <- model_recipe(model)
  expect_identical(replay, spec)
  expect_identical(as.matrix(build_model(replay)$trophic$matrix), links)
  expect_error(build_model(model_spec(web, species(3))), class = "end_input_error")
})

test_that("a labelled raw matrix carries the feeding relationship across reorderings", {
  labels <- c("alga", "grazer", "kelp")
  links <- matrix(FALSE, 3, 3, dimnames = list(labels, labels))
  links["grazer", "alga"] <- TRUE
  rows <- c("grazer", "kelp", "alga")
  columns <- c("kelp", "alga", "grazer")
  web <- food_web(links[rows, columns])
  expect_identical(blueprint_children(web)$relation, "implied")
  inferred <- build_model(model_spec(web))
  expect_identical(inferred$species$names, rows)
  expect_identical(as.matrix(inferred$trophic$matrix), links[rows, rows])
  ordered <- build_model(model_spec(web, species(labels)))
  expect_identical(as.matrix(ordered$trophic$matrix), links)
  expect_identical(as.matrix(build_model(model_recipe(ordered))$trophic$matrix), links)
  expect_error(build_model(model_spec(web, species(c("alga", "snail", "kelp")))),
               class = "end_input_error")
})

test_that("raw constructors use data and separate structural components", {
  web <- food_web(list(grazer = "alga"))
  mass <- body_mass(c(alga = 1, grazer = 2))
  efficiency_data <- matrix(c(0, 0.4, 0, 0), 2, 2,
                            dimnames = list(c("alga", "grazer"), c("alga", "grazer")))
  feeding <- efficiency(efficiency_data)
  supply <- nutrient_supply(c(P = 3, N = 1))
  for (case in list(list(mass, "species"), list(feeding, "food_web"),
                    list(supply, "nutrient_nodes"))) {
    info <- blueprint_children(case[[1L]])
    expect_identical(info$component, case[[2L]])
    expect_identical(info$relation, "implied")
  }
  species_order <- c("grazer", "alga")
  nutrient_order <- c("N", "P")
  model <- build_model(model_spec(species(species_order), web, nutrient_nodes(nutrient_order),
                                  mass, feeding, supply))
  expect_identical(model$body_mass, c(grazer = 2, alga = 1))
  expect_identical(as.matrix(model$efficiency), efficiency_data[species_order, species_order])
  expect_identical(model$nutrients$supply, c(N = 1, P = 3))

  for (declaration in list(species(species_order), NULL)) {
    expect_error(food_web(efficiency_data != 0, species = declaration), class = "end_input_error")
    expect_error(food_web(efficiency_data != 0, declaration), class = "end_input_error")
    expect_error(body_mass(c(1, 2), species = declaration), class = "end_input_error")
  }
  for (declaration in list(web, NULL)) {
    expect_error(efficiency(efficiency_data, food_web = declaration), class = "end_input_error")
  }
  for (declaration in list(nutrient_nodes(nutrient_order), NULL)) {
    expect_error(nutrient_supply(c(1, 3), nodes = declaration), class = "end_input_error")
  }
})
