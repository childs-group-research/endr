test_that("dense and sparse feeding matrices align both axes independently", {
  labels <- c("alga", "grazer", "fish", "isolate")
  expected <- matrix(FALSE, 4L, 4L, dimnames = list(labels, labels))
  expected["grazer", c("alga", "fish")] <- TRUE
  expected["fish", c("grazer", "fish")] <- TRUE
  row_order <- c("fish", "alga", "isolate", "grazer")
  col_order <- c("grazer", "isolate", "fish", "alga")
  permuted <- expected[row_order, col_order]
  sparse <- Matrix::Matrix(permuted * 1, sparse = TRUE)
  for (input in list(permuted, sparse)) {
    explicit <- build_model(model_spec(food_web(input), species(labels)))
    expect_true(methods::is(explicit$trophic$matrix, "sparseMatrix"))
    expect_identical(as.matrix(explicit$trophic$matrix), expected)

    inferred <- build_model(model_spec(food_web(input)))
    expect_identical(inferred$species$names, row_order)
    expect_identical(as.matrix(inferred$trophic$matrix), expected[row_order, row_order])
  }
})

test_that("matrix dimensions and integer edge indices establish positional species", {
  labels <- paste0("s", 1:4)
  expected <- matrix(FALSE, 4L, 4L, dimnames = list(labels, labels))
  expected["s3", c("s1", "s3")] <- TRUE
  expected["s4", "s1"] <- TRUE
  edges <- data.frame(consumer = c(3L, 3L, 4L), resource = c(1, 3, 1))
  for (input in list(unname(expected), edges)) {
    model <- build_model(model_spec(food_web(input)))
    expect_identical(model$species$names, labels)
    expect_identical(as.matrix(model$trophic$matrix), expected)
  }

  declared <- c("kelp", "isolate", "grazer", "fish", "moss")
  named <- build_model(model_spec(food_web(edges), species(declared)))
  expanded <- matrix(FALSE, 5L, 5L, dimnames = list(declared, declared))
  expanded["grazer", c("kelp", "grazer")] <- TRUE
  expanded["fish", "kelp"] <- TRUE
  expect_identical(as.matrix(named$trophic$matrix), expanded)

  numeric_labels <- build_model(model_spec(food_web(data.frame(consumer = "4", resource = "1"))))
  expect_identical(numeric_labels$species$names, c("4", "1"))
})

test_that("species counts and zero-link matrices preserve isolated nodes", {
  counted <- build_model(model_spec(species(4)))
  expect_identical(counted$species$names, paste0("s", 1:4))
  zero <- build_model(model_spec(species(0)))
  expect_identical(zero$species$names, character())

  for (n in c(0L, 1L, 4L)) {
    web <- build_model(model_spec(food_web(matrix(FALSE, n, n))))
    expect_identical(dim(web$trophic$matrix), c(n, n))
    expect_identical(web$species$names, if (n) paste0("s", seq_len(n)) else character())
    expect_equal(sum(web$trophic$matrix), 0)
  }
  expect_error(species(1.5), class = "end_input_error")
  expect_error(species(-2L), class = "end_input_error")
})

test_that("adjacency lists preserve the encounter order of keys and their resources", {
  neighbours <- list(fox = c("vole", "fox"), moss = character(), vole = "grass")
  inferred <- build_model(model_spec(food_web(neighbours)))
  expect_identical(inferred$species$names, c("fox", "vole", "moss", "grass"))

  declared <- c("moss", "vole", "grass", "fox")
  edges <- data.frame(consumer = c("fox", "fox", "vole"), resource = c("vole", "fox", "grass"))
  expected <- matrix(FALSE, 4L, 4L, dimnames = list(declared, declared))
  expected["fox", c("vole", "fox")] <- TRUE
  expected["vole", "grass"] <- TRUE
  for (input in list(neighbours, edges)) {
    m <- build_model(model_spec() |> species(declared) |> food_web(input))
    expect_identical(as.matrix(m$trophic$matrix), expected)
  }
})

test_that("raw food web inputs reject ambiguity, out-of-range indices and nonbinary values", {
  labels <- c("a", "b")
  invalid <- list(
    matrix(1, 2, 1), matrix(c(0, 1, NA, 0), 2), matrix(c(0, 2, 1, 0), 2),
    matrix(FALSE, 2, 2, dimnames = list(labels, NULL)),
    matrix(FALSE, 2, 2, dimnames = list(c("a", "a"), labels)),
    matrix(FALSE, 2, 2, dimnames = list(labels, c("a", ""))),
    matrix(FALSE, 2, 2, dimnames = list(labels, c("a", "c"))),
    data.frame(consumer = "a", resource = 1L),
    data.frame(consumer = 1.5, resource = 2L),
    data.frame(consumer = 0, resource = 1L),
    data.frame(consumer = 1L, resource = 3L),
    data.frame(consumer = c(1, 1), resource = c(2, 2)),
    list(a = c("b", "b")), list(a = "b", a = character()),
    list("b", "a"), list(a = "c")
  )
  for (input in invalid) {
    expect_error(build_model(model_spec(species(labels), food_web(input))), class = "end_input_error")
  }
  expect_error(build_model(model_spec(species(3), food_web(matrix(FALSE, 2, 2)))),
               class = "end_input_error")
})
