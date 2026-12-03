test_that("nutrient nodes have independent labels, counts and producer links", {
  variants <- list(nutrient_nodes = c("names", "count", "per_producer"),
                   nutrient_supply = c("vector", "map", "scalar"),
                   nutrient_turnover = c("vector", "map", "scalar"),
                   nutrient_concentration = c("matrix", "edges", "scalar"),
                   nutrient_half_saturation = c("matrix", "edges", "scalar"))
  for (id in names(variants)) {
    expect_setequal(component_catalog(id)$variant, variants[[id]])
  }
  labels <- c("fish", "alga", "grazer", "reed")
  web <- model_spec(species(labels), food_web(list(fish = "grazer", grazer = "alga")))
  expect_identical(build_model(web + nutrient_nodes(0))$nutrients$names, character())
  expect_identical(build_model(web + nutrient_nodes(3))$nutrients$names, c("n1", "n2", "n3"))
  expect_identical(build_model(web + nutrient_nodes())$nutrients$names, c("n1", "n2"))
  expect_identical(build_model(web + nutrient_nodes(per_producer = 3))$nutrients$names, paste0("n", 1:6))
  nodes <- c("P", "N")
  model <- build_model(web + nutrient_nodes(nodes))
  expect_identical(model$nutrients$names, nodes)
  expect_identical(as.matrix(adjacency_matrix(model, target = "nutrients")),
                   matrix(c(FALSE, TRUE, FALSE, TRUE), 4L, 2L, dimnames = list(labels, nodes)))
  expect_error(nutrient_nodes(c("P", "P")), class = "end_input_error")
  expect_error(nutrient_nodes(1.5), class = "end_input_error")
  expect_error(nutrient_nodes(-1), class = "end_input_error")
  expect_error(build_model(web + nutrient_nodes("fish")), class = "end_input_error")
  expect_error(build_model(model_spec(nutrient_nodes(per_producer = 3))),
               class = "end_missing_component")
})

test_that("supply and turnover distinguish full input vectors, maps and a uniform scalar", {
  fields <- list(supply = nutrient_supply, turnover = nutrient_turnover)
  nodes <- model_spec(nutrient_nodes(c("P", "N")))
  for (field in names(fields)) {
    make <- fields[[field]]
    read <- function(spec) model_property(build_model(spec), paste0("nutrients.", field))
    expect_identical(read(model_spec(make(c(3, 0)))), c(n1 = 3, n2 = 0))
    expect_identical(read(nodes + make(c(3, 0))), c(P = 3, N = 0))
    expect_identical(read(nodes + make(c(N = 0, P = 3))), c(P = 3, N = 0))
    expect_identical(read(nodes + make(0.25)), c(P = 0.25, N = 0.25))
    expect_error(read(model_spec(make(0.25))), class = "end_missing_component")
    for (bad in list(c(1, 2, 3), c(N = 1), c(N = 1, K = 2), c(0, Inf), c(0, -1))) {
      expect_error(read(nodes + make(bad)), class = "end_input_error")
    }
  }
})

test_that("nutrient coefficient tables index full species while matrices index producer rows", {
  labels <- c("fish", "alga", "grazer", "reed")
  web <- model_spec(species(labels), food_web(list(fish = "grazer", grazer = "alga")))
  nutrients <- c("N", "P")
  base <- web + nutrient_nodes(nutrients)
  target <- matrix(c(0, 3, 2, 1), 2L, dimnames = list(c("alga", "reed"), nutrients))
  # Species 2 and 4 are the only producers. Order the table independently of both axes.
  rows <- data.frame(producer = c(4L, 2L, 4L, 2L), nutrient = c(2L, 2L, 1L, 1L),
                     value = c(1, 2, 3, 0))
  tables <- list(rows, transform(rows, producer = labels[producer]),
                 transform(rows, nutrient = nutrients[nutrient]),
                 transform(rows, producer = labels[producer], nutrient = nutrients[nutrient]))
  fields <- list(concentration = nutrient_concentration, half_saturation = nutrient_half_saturation)
  for (field in names(fields)) {
    make <- fields[[field]]
    read <- function(spec) model_property(build_model(spec), paste0("nutrients.", field))
    for (table in tables) expect_identical(read(base + make(table)), target)
    for (input in list(target[2:1, ], target[, 2:1], unname(target), Matrix::Matrix(target, sparse = TRUE))) {
      expect_identical(read(base + make(input)), target)
    }
    inferred <- read(web + make(target[, 2:1]))
    expect_identical(inferred, target[, 2:1])
    singleton <- model_spec(food_web(list(grazer = "alga")), nutrient_nodes("K"))
    expect_identical(read(singleton + make(0)), matrix(0, 1L, 1L, dimnames = list("alga", "K")))
    for (bad in list(matrix(1, 4L, 2L), rows[-1L, ], rbind(rows, rows[1L, ]),
                     transform(rows, producer = replace(producer, 1L, 1L)),
                     transform(rows, nutrient = replace(nutrient, 1L, 3L)),
                     transform(rows, value = replace(value, 1L, NaN)),
                     matrix(1, 2L, 2L, dimnames = list(c("alga", "reed"), NULL)))) {
      expect_error(read(base + make(bad)), class = "end_input_error")
    }
  }
})
