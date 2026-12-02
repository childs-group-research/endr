test_that("a named food web places the grazer on the row and the alga on the column", {
  labels <- c("alga", "grazer")
  feeding <- data.frame(consumer = "grazer", resource = "alga")
  model <- build_model(model_spec() + species(labels) + food_web(feeding))

  expected <- matrix(FALSE, 2, 2, dimnames = list(labels, labels))
  expected["grazer", "alga"] <- TRUE
  expect_identical(model$species$names, labels)
  adjacency <- model$trophic$matrix
  expect_true(methods::is(adjacency, "sparseMatrix"))
  expect_identical(rownames(adjacency), labels)
  expect_identical(colnames(adjacency), labels)
  expect_identical(unname(as.matrix(adjacency)), unname(expected))

  inferred <- build_model(model_spec() + food_web(feeding))
  expect_identical(inferred$species$names, c("grazer", "alga"))
  expect_true(inferred$trophic$matrix["grazer", "alga"])
})

test_that("labels are inferred row by row and explicit order retains isolates", {
  links <- data.frame(consumer = factor(c("grazer", "fish", "fish")),
                      resource = factor(c("alga", "grazer", "fish")),
                      observation = 1:3)
  web <- food_web(x = links)
  inferred <- build_model(model_spec(web))
  expect_identical(inferred$species$names, c("grazer", "alga", "fish"))

  labels <- c("isolated alga", "fish", "alga", "grazer")
  explicit <- build_model(model_spec(web, species(x = labels)))
  expected <- matrix(FALSE, 4L, 4L, dimnames = list(labels, labels))
  expected["grazer", "alga"] <- TRUE
  expected["fish", c("grazer", "fish")] <- TRUE
  expect_identical(as.matrix(explicit$trophic$matrix), expected)
})

test_that("an empty edge table uses the explicitly declared species", {
  web <- food_web(data.frame(consumer = character(), resource = character()))
  missing_species <- tryCatch(build_model(model_spec(web)), end_missing_component = identity)
  expect_s3_class(missing_species, "end_missing_component")
  expect_identical(missing_species$missing, "species")

  labels <- c("alga", "diatom")
  model <- build_model(model_spec(species(labels), web))
  expect_identical(as.matrix(model$trophic$matrix),
                   matrix(FALSE, 2L, 2L, dimnames = list(labels, labels)))
})

test_that("ambiguous labels and repeated feeding links are rejected", {
  expect_error(species(c("alga", "alga")), "alga", class = "end_input_error")
  expect_error(species(c(NA_character_, "alga")), class = "end_input_error")
  expect_error(food_web(data.frame(consumer = "grazer")), class = "end_input_error")
  expect_error(food_web(data.frame(consumer = NA_character_, resource = "alga")),
               class = "end_input_error")
  expect_error(food_web(data.frame(consumer = "grazer", resource = "")),
               class = "end_input_error")
  repeated <- data.frame(consumer = c("grazer", "grazer"), resource = "alga")
  expect_error(food_web(repeated), "grazer.*alga", class = "end_input_error")

  unknown <- food_web(data.frame(consumer = "grazer", resource = "diatom"))
  expect_error(build_model(model_spec(unknown, species(c("alga", "grazer")))),
               "diatom", class = "end_input_error")
})
