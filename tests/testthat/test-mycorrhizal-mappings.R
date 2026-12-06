test_that("fungal membership uses one producer host per fungus", {
  web <- food_web(list(grazer = "clover", rye = character()))
  m <- function(x) build_model(model_spec(web, fungal_hosts(x)))$mycorrhiza$hosts
  hosts <- c(f2 = "clover", f1 = "clover")
  expect_identical(m(hosts), hosts)
  expect_identical(m(data.frame(host = factor(unname(hosts)), fungus = names(hosts))), hosts)
  expect_length(m(character()), 0L)
  for (bad in list(c(f = "grazer"), c(f = "unknown"), c(rye = "clover"),
                   c(f = "clover", f = "clover"), c(f = NA_character_),
                   "clover", c(f = ""), data.frame(fungus = "f"))) {
    expect_error(m(bad), class = "end_input_error")
  }
})

test_that("stock membership retains state order and groups classes in first appearance order", {
  stocks <- c(labile = "P", nitrate = "N", bound = "P", reserve = "C")
  m <- function(x) build_model(model_spec(nutrient_stocks(x)))$mycorrhiza
  expect_identical(m(stocks)$stocks, stocks)
  expect_identical(m(data.frame(stock = factor(names(stocks)), nutrient = unname(stocks)))$stocks, stocks)
  expect_identical(m(stocks)$classes, c("P", "N", "C"))
  expect_identical(m(c("N", "P"))$stocks, c(N = "N", P = "P"))
  for (bad in list(character(), c(s = "N", s = "N"), c("N", NA_character_), stats::setNames("P", ""))) {
    expect_error(m(bad), class = "end_input_error")
  }
  web <- food_web(list(clover = character()))
  for (name in c("clover", "f")) {
    expect_error(build_model(model_spec(web, fungal_hosts(c(f = "clover")),
                                        nutrient_stocks(name))), class = "end_input_error")
  }
})
