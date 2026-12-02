test_that("the native pipe and addition build the same two-species model", {
  skip("Planned until model specification and composition are implemented")

  feeding <- data.frame(consumer = "grazer", resource = "alga")
  original <- model_spec() |> species(c("alga", "grazer"))
  piped <- original |> food_web(feeding) |> build_model()
  added <- build_model(original + food_web(feeding))

  expect_false(has_component(original, "food_web"))
  expect_true(has_component(added, "food_web"))
  expect_identical(piped$species$names, added$species$names)
  expect_identical(piped$trophic$matrix, added$trophic$matrix)
  expect_identical(check_model(piped, for_simulation = FALSE), piped)
  incomplete <- tryCatch(check_model(piped), end_incomplete_model = identity)
  expect_s3_class(incomplete, "end_incomplete_model")
  expect_setequal(incomplete$missing, c("producer_growth", "functional_response",
                                       "metabolism", "mortality"))
})
