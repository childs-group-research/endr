nutrient_test_web <- function() {
  species(c("grazer", "alga", "fish", "reed", "moss")) +
    food_web(list(fish = "grazer", grazer = c("reed", "alga")))
}

test_that("three producers and two nutrients retain independent named coordinates", {
  plants <- c("alga", "reed", "moss")
  nutrients <- c("N", "P")
  content <- matrix(c(0, 0.1, 0.2, 0.3, 0.4, 0.5), nrow = 3, byrow = TRUE,
                    dimnames = list(plants, nutrients))
  # Numeric endpoints refer to species positions 2, 4 and 5, including the isolate.
  half <- data.frame(producer = c(5L, 2L, 4L, 5L, 4L, 2L),
                     nutrient = c("P", "N", "P", "N", "N", "P"), value = c(6, 1, 4, 5, 3, 2))
  law <- nutrient_intake(nutrients, growth_rate = 1, turnover = c(P = 2, N = 1),
                         supply = c(P = 8, N = 7),
                         concentration = content[c("moss", "alga", "reed"), c("P", "N")],
                         half_saturation = half)
  model <- build_model(model_spec(nutrient_test_web(), law))
  expect_identical(check_model(model, for_simulation = FALSE), model)
  expect_true(has_component(model, "producer_growth"))
  expect_identical(model$producers$indices, c(2L, 4L, 5L))
  expect_identical(model$nutrients$names, nutrients)
  expect_identical(model$nutrients$number, 2L)
  expect_identical(model$nutrients$index, c(N = 1L, P = 2L))
  expect_identical(model$nutrients$turnover, c(N = 1, P = 2))
  expect_identical(model$nutrients$supply, c(N = 7, P = 8))
  expect_identical(model$nutrients$concentration, content)
  expected_half <- matrix(as.double(1:6), nrow = 3, byrow = TRUE, dimnames = list(plants, nutrients))
  expect_identical(model_property(model, "nutrients.half_saturation"), expected_half)
  links <- matrix(FALSE, nrow = length(model$species$names), ncol = length(nutrients),
                  dimnames = list(model$species$names, nutrients))
  links[plants, ] <- TRUE
  expect_identical(as.matrix(model[["nutrient_links"]]), links)

  # The same table can identify producers by name and nutrients by position.
  half$producer <- model$species$names[half$producer]
  half$nutrient <- match(half$nutrient, nutrients)
  extra <- build_model(model_spec(nutrient_test_web(), nutrient_nodes(nutrients),
                                  nutrient_half_saturation(half)))
  expect_identical(extra$nutrients$half_saturation, expected_half)
})

test_that("nutrient vectors and producer matrices can establish the nutrient index", {
  web <- nutrient_test_web()
  content <- matrix(as.double(1:6), 3L, dimnames = list(c("moss", "reed", "alga"), c("P", "N")))
  # A labelled matrix establishes the nutrient order even when a named vector is declared first.
  model <- build_model(model_spec(web, nutrient_supply(c(N = 3, P = 4)),
                                  nutrient_concentration(content), nutrient_turnover(c(0.5, 0.25))))
  expect_identical(model$nutrients$names, c("P", "N"))
  expect_identical(model$nutrients$concentration, content[c("alga", "reed", "moss"), ])
  expect_identical(model$nutrients$supply, c(P = 4, N = 3))
  expect_identical(model$nutrients$turnover, c(P = 0.5, N = 0.25))
  table <- data.frame(producer = rep(c("reed", "moss", "alga"), 2),
                      nutrient = rep(c("K", "N"), each = 3),
                      value = c(1, 2, 3, 4, 5, 6))
  from_table <- build_model(model_spec(web, nutrient_concentration(table)))
  expect_identical(from_table$nutrients$names, c("K", "N"))
  expect_identical(from_table$nutrients$concentration,
                   matrix(c(3, 1, 2, 6, 4, 5), 3L, dimnames = list(c("alga", "reed", "moss"),
                                                                      c("K", "N"))))
  positional <- build_model(model_spec(web, nutrient_intake(growth_rate = 1,
                                                            supply = c(2, 3))))
  expect_identical(positional$nutrients$names, c("n1", "n2"))
  expect_identical(positional$nutrients$supply, c(n1 = 2, n2 = 3))
  expect_identical(positional$nutrients$turnover, c(n1 = 0.25, n2 = 0.25))
  expect_identical(positional$nutrients$half_saturation,
                   matrix(0.15, 3L, 2L, dimnames = list(c("alga", "reed", "moss"), c("n1", "n2"))))
  standalone <- build_model(model_spec(nutrient_turnover(c(P = 2, N = 1))))
  expect_identical(standalone$nutrients$names, c("P", "N"))
  expect_false(has_component(standalone, "species"))
  expect_error(build_model(model_spec(nutrient_supply(4))), class = "end_missing_component")
})

test_that("omitted intake nodes fall back to producer count while NULL delegates the nodes", {
  web <- nutrient_test_web()
  fallback <- build_model(model_spec(web, nutrient_intake(growth_rate = 1)))
  expect_identical(fallback$nutrients$names, c("n1", "n2", "n3"))
  expect_identical(fallback$nutrients$supply, c(n1 = 4, n2 = 4, n3 = 4))
  doubled <- build_model(model_spec(web, nutrient_nodes(per_producer = 2)))
  expect_identical(doubled$nutrients$names, paste0("n", 1:6))
  delegated <- nutrient_intake(nodes = NULL, growth_rate = 1)
  expect_error(build_model(model_spec(web, delegated)), class = "end_missing_component")
  one <- build_model(model_spec(web, delegated, nutrient_nodes("N")))
  expect_identical(one$nutrients$names, "N")
  expect_identical(one$nutrients$concentration, matrix(0.5, 3L, 1L,
                                  dimnames = list(c("alga", "reed", "moss"), "N")))
  implied <- build_model(model_spec(web, nutrient_intake(nodes = NULL, growth_rate = 1,
                                                         turnover = c(N = 1, P = 2))))
  expect_identical(implied$nutrients$turnover, c(N = 1, P = 2))
})

test_that("default growth selection responds to nutrient data and preserves supplied values", {
  web <- nutrient_test_web()
  for (signal in list(nutrient_nodes(2), nutrient_supply(c(3, 4)), nutrient_turnover(0.1),
                      nutrient_half_saturation(0.2), nutrient_concentration(0))) {
    m <- build_model(default_model(web, signal))
    expect_true(has_component(m, "nutrient_intake"))
    expect_false(has_component(m, "logistic_growth"))
    expect_true(has_component(m, "bioenergetic_response"))
    expect_true(all(c("nutrients.names", "nutrients.concentration", "nutrients.half_saturation",
                      "nutrients.turnover", "nutrients.supply") %in% property_names(m)))
  }
  expected <- matrix(0, 3L, 3L, dimnames = list(c("alga", "reed", "moss"), paste0("n", 1:3)))
  zero <- build_model(default_model(web, nutrient_concentration(0)))
  expect_identical(zero$nutrients$concentration, expected)
  expect_identical(build_model(default_model(web, nutrient_supply(c(P = 3, N = 4))))$nutrients$supply,
                   c(P = 3, N = 4))
})

test_that("nutrient inputs reject incompatible nodes and incomplete producer tables", {
  web <- nutrient_test_web()
  base <- model_spec(web, nutrient_nodes(c("N", "P")))
  expect_error(build_model(base + nutrient_supply(c(N = 4))), class = "end_error")
  expect_error(build_model(base + nutrient_turnover(c(N = 1, K = 1))), class = "end_error")
  expect_error(build_model(base + nutrient_concentration(matrix(0, 5L, 2L))), class = "end_error")
  expect_error(build_model(base + nutrient_half_saturation(matrix(0, 3L, 3L))), class = "end_error")
  expect_error(build_model(model_spec(web, nutrient_nodes(c("N", "fish")))), class = "end_error")
  expect_error(build_model(model_spec(web, nutrient_supply(c(1, 2)), nutrient_turnover(c(1, 2, 3)))),
               class = "end_error")
  tab <- expand.grid(producer = c(2L, 4L, 5L), nutrient = c("N", "P"), stringsAsFactors = FALSE)
  tab$value <- 0
  for (bad in list(tab[-1L, ], rbind(tab, tab[1L, ]),
                   transform(tab, producer = replace(producer, 1L, 1L)))) {
    expect_error(build_model(base + nutrient_concentration(bad)), class = "end_error")
  }
})
