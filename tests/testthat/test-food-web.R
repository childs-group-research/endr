test_that("a named food web places the grazer on the row and the alga on the column", {
  skip("Planned until food_web() supports labelled consumer-resource links")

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
