expect_nutrient_provider <- function(spec, labels, variant, origin, path) {
  model <- build_model(spec)
  expect_identical(model$nutrients$names, labels)
  providers <- components(model)
  nodes <- providers[providers$id == "nutrient_nodes", ]
  expect_identical(nodes$variant, rep(variant, length(path)))
  expect_identical(nodes$origin, rep(origin, length(path)))
  expect_identical(nodes$path, path)
}

test_that("nutrient intake can imply nodes or embed a supplied declaration", {
  catalog <- component_catalog("nutrient_intake")
  expect_true("nutrient_nodes" %in% catalog$can_imply[[1L]])
  expect_true("nutrient_nodes" %in% catalog$can_embed[[1L]])

  # The producers are at species indices 2 and 4, giving two fallback nodes.
  web <- food_web(list(grazer = "alga", snail = "kelp"))
  implied <- nutrient_intake()
  children <- blueprint_children(implied)
  expect_identical(children$relation[children$field == "nodes"], "implied")
  expect_false(has_component(implied, "nutrient_nodes"))
  expect_nutrient_provider(default_model(web, implied), c("n1", "n2"),
                           "per_producer", "implied", "roots[2].nodes")

  one <- nutrient_nodes(1)
  embedded <- nutrient_intake(nodes = one)
  children <- blueprint_children(embedded)
  expect_identical(children$relation[children$field == "nodes"], "embedded")
  expect_identical(children$blueprint[children$field == "nodes"], list(one))
  expect_nutrient_provider(default_model(web, embedded), "n1", "count", "embedded", "roots[2].nodes")
})

test_that("supplied nutrient data and delegated nodes retain the path that provided them", {
  web <- food_web(list(grazer = "alga", snail = "kelp"))
  from_supply <- nutrient_intake(supply = c(P = 4, N = 2))
  children <- blueprint_children(from_supply)
  expect_identical(children$relation[children$field == "nodes"], "absent")
  supply <- children$blueprint[[match("supply", children$field)]]
  expect_identical(blueprint_children(supply)$relation, "implied")
  expect_nutrient_provider(default_model(web, from_supply), c("P", "N"),
                           "names", "implied", "roots[2].supply.nutrient_nodes")

  separate <- nutrient_nodes(c("Fe", "N"))
  delegated <- nutrient_intake(nodes = NULL)
  children <- blueprint_children(delegated)
  expect_identical(children$relation[children$field == "nodes"], "absent")
  expect_nutrient_provider(default_model(web, delegated, separate), c("Fe", "N"),
                           "names", "explicit", "roots[3]")
  # A separate declaration also takes precedence over an omitted nodes field.
  expect_nutrient_provider(default_model(web, nutrient_intake(), separate), c("Fe", "N"),
                           "names", "explicit", "roots[3]")
})

test_that("automatically selected and repeated intake parents retain their own origins", {
  web <- food_web(list(grazer = "alga", snail = "kelp"))
  automatic <- default_model(web, nutrient_supply(5))
  expect_nutrient_provider(automatic, c("n1", "n2"), "per_producer", "default",
                           "default.nutrient_intake.nodes")
  repeated <- default_model(web, nutrient_intake(), nutrient_intake())
  expect_nutrient_provider(repeated, c("n1", "n2"), "per_producer", "implied",
                           c("roots[2].nodes", "roots[3].nodes"))
})
