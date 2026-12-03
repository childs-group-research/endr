test_that("a positional all-species vector implies species while a scalar requires them", {
  for (make in list(body_mass, mortality, metabolism)) {
    request <- make(c(4, 0, 2))
    id <- components(request)$id
    model <- build_model(model_spec(request))
    expect_identical(model$species$names, c("s1", "s2", "s3"))
    expect_identical(model_property(model, id), c(s1 = 4, s2 = 0, s3 = 2))
    expect_false(has_component(model, "food_web"))
    err <- expect_error(build_model(model_spec(make(4))), class = "end_missing_component")
    expect_identical(err$missing, "species")
  }
})

test_that("each raw feeding coefficient can imply the web including observed zero edges", {
  labels <- c("fish", "grazer", "alga")
  data <- data.frame(consumer = c("fish", "grazer"), resource = c("grazer", "alga"),
                     value = c(0, 0.5))
  weights <- matrix(0, 3, 3, dimnames = list(labels, labels))
  weights["grazer", "alga"] <- 0.5
  table_links <- weights != 0
  table_links["fish", "grazer"] <- TRUE
  for (make in list(consumers_preferences, efficiency, attack_rate, handling_time)) {
    measured_table <- build_model(model_spec(make(data)))
    measured_matrix <- build_model(model_spec(make(weights)))
    expect_identical(measured_table$species$names, labels)
    expect_identical(measured_matrix$species$names, labels)
    expect_identical(as.matrix(measured_table$trophic$matrix), table_links)
    expect_identical(as.matrix(measured_matrix$trophic$matrix), weights != 0)
  }
})

test_that("Hill exponents are finite nonnegative graph-level scalars", {
  expect_identical(component_catalog("hill_exponent")$variant, "scalar")
  for (h in c(0, 1, 2)) {
    expect_identical(build_model(model_spec(hill_exponent(h)))$hill_exponent, h)
  }
  for (invalid in list(-1, NA_real_, Inf, numeric(), c(1, 2), matrix(1))) {
    expect_error(hill_exponent(invalid), class = "end_input_error")
  }
})

test_that("metabolic class maps follow the species order inferred from a labelled feeding matrix", {
  classes <- c(fish = "ectotherm", alga = "producer", grazer = "invertebrate", kelp = "producer")
  labels <- names(classes)
  feeding <- matrix(0, 4, 4, dimnames = list(labels, labels))
  feeding["fish", "grazer"] <- 0.5
  feeding["grazer", "alga"] <- 0.25
  spec <- model_spec(efficiency(feeding[, rev(labels)]))
  for (input in list(unname(classes), classes[c("kelp", "fish", "alga", "grazer")])) {
    model <- build_model(spec + metabolic_class(input))
    expect_identical(model$species$names, labels)
    expect_identical(model$metabolic_class, classes)
  }
})

test_that("a single competition pattern argument supplies the other coefficient's default", {
  labels <- c("alga", "grazer", "kelp")
  spec <- model_spec(species(labels), food_web(list(grazer = "alga")))
  read <- function(recipe) as.matrix(build_model(spec + recipe)$producers$competition$matrix)
  expected <- matrix(0, 3, 3, dimnames = list(labels, labels))
  expected[cbind(c(1, 3), c(1, 3))] <- 2
  expect_identical(read(producers_competition(diagonal = 2)), expected)

  expected[cbind(c(1, 3), c(1, 3))] <- 1
  expected[cbind(c(1, 3), c(3, 1))] <- 0.25
  expect_identical(read(producers_competition(off_diagonal = 0.25)), expected)
})
