test_that("property paths enumerate available leaves and namespaces give exact children", {
  base <- model_spec(species(c("alga", "grazer")))
  partial <- build_model(base)
  expect_identical(property_names(partial), c("species.index", "species.names", "species.number"))
  expect_setequal(names(partial$species), c("index", "names", "number"))

  web <- food_web(list(grazer = "alga"))
  with_web <- build_model(base + web)
  group <- model_property(with_web, "trophic")
  expect_setequal(paste0("trophic.", names(group)), grep("^trophic[.]", property_names(with_web), value = TRUE))
  expect_identical(group$matrix, with_web$trophic$matrix)
  miss <- expect_error(model_property(with_web, "producers.competition.mask"), class = "end_missing_component")
  expect_identical(miss$property, "producers.competition.mask")
  expect_identical(miss$missing, "producers_competition")
  for (unknown in c("trophic.", ".trophic", "trophic..matrix", "trophic.mat", "trophic.matrix.extra")) {
    err <- expect_error(model_property(with_web, unknown), class = "end_input_error")
    expect_identical(err$property, unknown)
  }

  complete <- build_model(default_model(web))
  paths <- property_names(complete)
  expect_identical(paths, sort(unique(paths), method = "radix"))
  expect_true(all(property_names(with_web) %in% paths))
  expect_identical(complete$producers$competition$mask, model_property(complete, "producers.competition.mask"))
})

test_that("nutrient matrix snapshots support ordinary subsetting and read-only model paths", {
  labels <- c("kelp", "grazer", "alga")
  nodes <- c("N", "P", "K")
  concentration <- matrix(1:6, 2L, dimnames = list(c("kelp", "alga"), nodes))
  spec <- model_spec(species(labels), food_web(list(grazer = "alga")), nutrient_nodes(nodes),
                     nutrient_concentration(concentration))
  model <- build_model(spec)
  group <- model$nutrients
  saved <- model_property(model, "nutrients.concentration")
  expect_identical(saved["alga", c("K", "N")], c(K = 6, N = 2))
  expect_identical(saved[, 2L, drop = FALSE], matrix(c(3, 4), 2L, dimnames = list(c("kelp", "alga"), "P")))
  group$concentration["alga", "N"] <- 20
  expect_identical(model$nutrients$concentration, saved)
  expect_error(model$nutrients$concentration["alga", "N"] <- 20, class = "end_input_error")
  branch <- build_model(replace_component(model_recipe(model), nutrient_concentration(group$concentration)))
  expect_identical(branch$nutrients$concentration["alga", "N"], 20)
  expect_identical(model$nutrients$concentration["alga", "N"], 2)
  err <- expect_error(model$nutrients$supply, class = "end_missing_component")
  expect_identical(err$property, "nutrients.supply")
  expect_identical(err$missing, "nutrient_supply")
})

test_that("rebuilding from edited masses recalculates rates and preserves earlier observations", {
  spec <- default_model(food_web(list(grazer = "alga")), body_mass(1))
  original <- build_model(spec)
  first <- simulate_model(original, initial = c(alga = 0, grazer = 1), times = 0:1)
  masses <- original$body_mass
  masses["grazer"] <- 16
  branch <- build_model(replace_component(model_recipe(original), body_mass(masses)))
  second <- simulate_model(branch, initial = c(alga = 0, grazer = 1), times = 0:1)

  # With its prey extinct the grazer has only metabolic loss, x = 0.314 M^(-1/4).
  expect_equal(branch$metabolism[["grazer"]], 0.157, tolerance = 1e-14)
  expect_equal(original$metabolism[["grazer"]], 0.314, tolerance = 1e-14)
  expect_identical(get_model(first)$body_mass[["grazer"]], 1)
  expect_identical(get_model(second)$body_mass[["grazer"]], 16)
  expect_equal(unname(biomass_matrix(first, "grazer")[, 1L]), exp(-0.314 * (0:1)), tolerance = 1e-7)
  expect_equal(unname(biomass_matrix(second, "grazer")[, 1L]), exp(-0.157 * (0:1)), tolerance = 1e-7)

  invalid <- spec + body_mass(2)
  err <- expect_error(build_model(invalid), class = "end_component_conflict")
  expect_setequal(err$path, c("roots[2]", "roots[3]"))
  expect_identical(model_recipe(original), spec)
  expect_identical(build_model(spec)$body_mass, original$body_mass)
  expect_identical(components(invalid)$path, c("roots[1]", "roots[2]", "roots[3]"))
})
