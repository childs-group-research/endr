parameter_web <- function() {
  labels <- c("grazer", "moss", "fish", "alga")
  web <- food_web(data.frame(consumer = c("grazer", "fish", "fish"),
                             resource = c("alga", "grazer", "alga")))
  model_spec(species(labels), web)
}

test_that("role-restricted node data broadcast, align and fill only eligible species", {
  spec <- parameter_web()
  producers <- c(grazer = 0, moss = 2, fish = 0, alga = 3)
  consumers <- c(grazer = 2, moss = 0, fish = 3, alga = 0)
  cases <- list(growth_rate = producers, carrying_capacity = producers,
                maximum_consumption = consumers, consumption_rate = consumers,
                half_saturation_density = consumers,
                intraspecific_interference = consumers)
  for (id in names(cases)) {
    make <- get(id, mode = "function")
    expected <- cases[[id]]
    read <- function(x) model_property(build_model(spec + make(x)), id)
    expect_identical(read(4), (expected > 0) * 4)
    expect_identical(read(unname(expected)), expected)
    expect_identical(read(rev(expected)), expected)
    sparse <- expected[expected == 3]
    expect_identical(components(make(sparse))$variant, "map")
    expect_identical(read(sparse), expected * (expected == 3))
    expect_error(read(c(2, 3)), class = "end_input_error")
    off_role <- expected
    off_role[which(expected == 0)[1]] <- 9
    expect_error(read(unname(off_role)), class = "end_input_error")
    expect_error(read(rev(off_role)), class = "end_input_error")
    expect_error(read(expected[which(expected == 0)[1]]), class = "end_input_error")
    expect_error(read(c(absent = 4)), class = "end_input_error")
  }
})

test_that("all-species rates accept only scalar or complete data in the declared index", {
  labels <- c("ash", "fir", "oak")
  spec <- model_spec(species(labels))
  expected <- c(ash = 4, fir = 2, oak = 1)
  for (make in list(body_mass, mortality, metabolism)) {
    id <- components(make(0))$id
    read <- function(x) model_property(build_model(spec + make(x)), id)
    expect_identical(read(2L), c(ash = 2, fir = 2, oak = 2))
    expect_identical(read(unname(expected)), expected)
    expect_identical(read(rev(expected)), expected)
    expect_error(read(expected[-1]), class = "end_input_error")
    expect_error(read(c(1, 2)), class = "end_input_error")
    expect_error(read(c(ash = 0, fir = 0, pine = 0)), class = "end_input_error")
    expect_error(read(c(ash = 0, fir = 1, 2)), class = "end_input_error")
    expect_error(read(c(ash = 0, ash = 1, oak = 2)), class = "end_input_error")
    expect_error(read(c(0, NA_real_, 2)), class = "end_input_error")
    expect_error(read(c(0, Inf, 2)), class = "end_input_error")
  }
})

test_that("numeric trophic weights align independently labelled axes and indexed tables", {
  spec <- parameter_web()
  labels <- c("grazer", "moss", "fish", "alga")
  expected <- matrix(0, 4, 4, dimnames = list(labels, labels))
  expected["grazer", "alga"] <- 0.25
  expected["fish", "grazer"] <- 0.5
  named <- expected[c(3, 2, 4, 1), c(2, 1, 3, 4)]
  table <- data.frame(consumer = factor(c("grazer", "fish", "fish")),
                      resource = factor(c("alga", "grazer", "alga")),
                      value = c(0.25, 0.5, 0), site = "pond")
  numbered <- data.frame(consumer = c(1, 3, 3), resource = c(4, 1, 4), value = table$value)
  constructors <- list(efficiency = efficiency, consumers.preferences = consumers_preferences,
                       attack_rate = attack_rate, handling_time = handling_time)
  for (property in names(constructors)) {
    make <- constructors[[property]]
    read <- function(x) model_property(build_model(spec + make(x)), property)
    for (x in list(unname(expected), named, Matrix::Matrix(named, sparse = TRUE),
                   table, numbered)) {
      result <- read(x)
      expect_true(inherits(result, "sparseMatrix") && inherits(result, "dMatrix"))
      expect_identical(as.matrix(result), expected)
    }
    web <- as.matrix(build_model(spec)$trophic$matrix)
    expect_identical(as.matrix(read(0.75)), 0.75 * web)
    expect_error(make(-0.25), class = "end_input_error")
    for (bad in list(
      transform(numbered, resource = c(4, 5, 4)),
      transform(numbered, resource = c(4, 1.5, 4)),
      transform(numbered, consumer = c(0, 3, 3)),
      transform(table, resource = c("alga", "absent", "alga")),
      transform(numbered, consumer = as.character(consumer)),
      transform(numbered, resource = c(4, 1, 2)),
      rbind(table, table[1, ]), transform(table, value = c(0.25, Inf, 0)),
      table[c("consumer", "resource")], unname(expected)[1:3, 1:3]
    )) {
      expect_error(read(bad), class = "end_input_error")
    }
    wrong <- expected
    wrong["moss", "alga"] <- 0.2
    expect_error(read(wrong), class = "end_input_error")
    dimnames(wrong) <- list(labels, NULL)
    expect_error(read(wrong), class = "end_input_error")
  }
  expect_error(efficiency(1.5), class = "end_input_error")
  expect_error(efficiency(transform(table, value = c(-1, 0, 0))), class = "end_input_error")
})

test_that("a zero observation declares a trophic link and a zero matrix entry does not", {
  nodes <- species(c("grazer", "alga", "fish"))
  observed <- data.frame(consumer = c("grazer", "fish"), resource = c("alga", "grazer"),
                         value = c(0.5, 0))
  table_model <- build_model(model_spec(nodes, efficiency(observed)))
  labels <- table_model$species$names
  stored <- Matrix::sparseMatrix(i = c(1, 3), j = c(2, 1), x = c(0.5, 0),
                                 dims = c(3, 3), dimnames = list(labels, labels))
  for (matrix in list(stored, as.matrix(stored))) {
    model <- build_model(model_spec(nodes, efficiency(matrix)))
    expect_identical(as.matrix(model$efficiency), as.matrix(table_model$efficiency))
    expect_true(table_model$trophic$matrix["fish", "grazer"])
    expect_false(model$trophic$matrix["fish", "grazer"])
    expect_false(table_model$trophic$matrix["fish", "alga"])
  }
})

test_that("producer competition separates coefficient values and structural support", {
  spec <- parameter_web()
  labels <- c("grazer", "moss", "fish", "alga")
  blank <- matrix(0, 4, 4, dimnames = list(labels, labels))
  expected <- blank
  expected["moss", "alga"] <- 0.4
  table <- data.frame(producer = c("moss", "alga"), competitor = c("alga", "moss"),
                      value = c(0.4, 0), site = "pond")
  indexed <- data.frame(producer = c(2L, 4L), competitor = c(4L, 2L), value = c(0.4, 0))
  named <- expected[c(4, 1, 2, 3), c(3, 2, 4, 1)]
  stored <- Matrix::sparseMatrix(i = c(2, 4), j = c(4, 2), x = c(0.4, 0),
                                 dims = c(4, 4), dimnames = list(labels, labels))
  read <- function(x) build_model(spec + producers_competition(x))$producers$competition
  for (x in list(named, unname(expected), stored)) {
    value <- read(x)
    expect_true(inherits(value$matrix, "sparseMatrix") && inherits(value$matrix, "dMatrix"))
    expect_true(inherits(value$mask, "sparseMatrix") && inherits(value$mask, "lMatrix"))
    expect_identical(as.matrix(value$matrix), expected)
    expect_identical(as.matrix(value$mask), expected != 0)
  }
  support <- expected != 0
  support["alga", "moss"] <- TRUE
  for (x in list(table, indexed)) {
    value <- read(x)
    expect_identical(as.matrix(value$matrix), expected)
    expect_identical(as.matrix(value$mask), support)
  }
  repeats <- spec + producers_competition(table) + producers_competition(table[2:1, ])
  model <- build_model(repeats)
  expect_identical(as.matrix(model$producers$competition$mask), support)
  rows <- components(model)
  expect_setequal(rows$path[rows$id == "producers_competition"], c("roots[3]", "roots[4]"))
  nested <- build_model(default_model(species(labels), food_web(list(grazer = "alga",
    fish = c("grazer", "alga"))), logistic_growth(producers_competition = table)))
  expect_identical(as.matrix(nested$producers$competition$matrix), expected)
  expect_identical(as.matrix(nested$producers$competition$mask), support)

  producers <- c("moss", "alga")
  broadcast <- blank
  broadcast[producers, producers] <- 2
  expect_identical(as.matrix(read(2)$matrix), broadcast)
  expect_identical(as.matrix(read(2)$mask), broadcast != 0)
  expect_identical(as.matrix(read(0)$mask), blank != 0)
  pattern <- build_model(spec + producers_competition(diagonal = 0, off_diagonal = 2))
  diag(broadcast) <- 0
  expect_identical(as.matrix(pattern$producers$competition$matrix), broadcast)
  expect_identical(as.matrix(pattern$producers$competition$mask), broadcast != 0)
})

test_that("producer competition rejects coefficients or observations outside the producer pairs", {
  spec <- parameter_web()
  table <- data.frame(producer = "alga", competitor = "moss", value = 0.5)
  outside <- matrix(0, 4, 4)
  outside[1, 2] <- 1
  for (bad in list(outside, matrix(1, 2, 2), transform(table, producer = "grazer", value = 0),
                   transform(table, competitor = "fish"), transform(table, competitor = "fern"),
                   transform(table, value = NaN), rbind(table, table),
                   data.frame(consumer = "alga", resource = "moss", value = 1))) {
    expect_error(build_model(spec + producers_competition(bad)), class = "end_input_error")
  }
  expect_error(producers_competition(0.5, diagonal = 2), class = "end_input_error")
  expect_error(producers_competition(diagonal = -1), class = "end_input_error")
})
