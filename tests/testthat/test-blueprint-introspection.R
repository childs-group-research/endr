test_that("concrete and family catalogue queries enumerate registered recipe variants", {
  expect_setequal(component_catalog("food_web")$variant, c("matrix", "edges", "niche", "cascade"))
  expect_setequal(component_catalog("functional_response")$id,
                  c("bioenergetic_response", "classic_response", "linear_response"))
  for (invalid in list("matrix", "Food_web", "imaginary", food_web(matrix(0, 1, 1)))) {
    expect_error(component_catalog(invalid), class = "end_input_error")
  }
})

test_that("composites expose direct child fields in constructor order", {
  mass <- body_mass(2)
  plain <- blueprint_children(classic_response())
  fields <- c("body_mass", "efficiency", "hill_exponent", "consumers_preferences",
              "intraspecific_interference", "handling_time", "attack_rate")
  expect_named(plain, c("field", "component", "relation", "blueprint"))
  expect_identical(plain$field, fields)
  expect_identical(plain$component, fields)
  expect_identical(plain$relation, c("absent", rep("embedded", 6)))
  expect_null(plain$blueprint[[1]])
  expect_identical(plain$blueprint[[6]], handling_time("miele2019"))
  custom <- blueprint_children(classic_response(body_mass = mass, handling_time = 0.5))
  expect_identical(custom$blueprint[[1]], mass)
  expect_identical(custom$blueprint[[6]], handling_time(0.5))
  omitted <- blueprint_children(logistic_growth())
  delegated <- blueprint_children(logistic_growth(carrying_capacity = NULL))
  expect_identical(omitted$blueprint[[2]], carrying_capacity(1))
  expect_identical(delegated$component[2], "carrying_capacity")
  expect_identical(delegated$relation[2], "absent")
  expect_null(delegated$blueprint[[2]])
  layer <- blueprint_children(refuge_layer(topology = NULL))
  expect_identical(layer$field, c("topology", "intensity", "functional_form"))
  expect_identical(layer$component, c("refuge_topology", "refuge_intensity", "refuge_functional_form"))
  expect_identical(layer$relation, c("absent", "embedded", "embedded"))
})

test_that("raw recipes expose actual implied structure separately from dependencies", {
  expected <- function(recipe, component, relation = "implied") {
    result <- blueprint_children(recipe)
    expect_identical(result$field, component)
    expect_identical(result$component, component)
    expect_identical(result$relation, relation)
    expect_identical(result$blueprint, list(NULL))
  }
  pairs <- data.frame(consumer = character(), resource = character())
  empty <- data.frame(producer = character(), nutrient = character(), value = numeric())
  expected(food_web(matrix(0, 2, 2)), "species")
  expected(food_web(list(alga = character())), "species")
  expected(food_web(pairs), "species", "absent")
  expected(food_web("cascade", n_species = 4, connectance = 0.2), "species")
  expected(efficiency(matrix(0, 2, 2)), "food_web")
  expected(efficiency(transform(pairs, value = numeric())), "food_web")
  expected(body_mass(c(1, 2)), "species")
  expected(metabolic_class(c(plant = "producer", grazer = "invertebrate")), "species")
  expected(nutrient_supply(c(N = 1, P = 2)), "nutrient_nodes")
  expected(nutrient_half_saturation(empty), "nutrient_nodes", "absent")

  # A scalar requires an external food web. There is no child field on it.
  scalar <- blueprint_children(efficiency(0.5))
  expect_identical(vapply(scalar, typeof, character(1)),
                   c(field = "character", component = "character", relation = "character", blueprint = "list"))
  expect_identical(nrow(scalar), 0L)
  expect_identical(blueprint_children(hill_exponent(2)), scalar)
  expect_error(blueprint_children(), class = "end_input_error")
  for (x in list(model_spec(), species(1) + mortality(0), build_model(model_spec()), "species", NULL)) {
    expect_error(blueprint_children(x), class = "end_input_error")
  }
})

test_that("nutrient intake distinguishes a conditional fallback from a supplied node recipe", {
  children <- blueprint_children(nutrient_intake())
  expect_identical(children$field, c("nodes", "growth_rate", "turnover", "supply",
                                     "concentration", "half_saturation"))
  expect_identical(children$component, c("nutrient_nodes", "growth_rate", "nutrient_turnover",
                                         "nutrient_supply", "nutrient_concentration", "nutrient_half_saturation"))
  expect_identical(children$relation[1], "implied")
  expect_null(children$blueprint[[1]])
  expect_identical(blueprint_children(nutrient_intake(nodes = NULL))$relation[1], "absent")
  nodes <- blueprint_children(nutrient_intake(c("N", "P")))
  expect_identical(nodes$blueprint[[1]], nutrient_nodes(c("N", "P")))
  expect_identical(nodes$relation[1], "embedded")
  from_supply <- blueprint_children(nutrient_intake(supply = c(N = 1, P = 2)))
  expect_identical(from_supply$relation[1], "absent")
  expect_identical(blueprint_children(from_supply$blueprint[[4]])$component, "nutrient_nodes")
})
