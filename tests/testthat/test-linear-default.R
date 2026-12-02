test_that("a linear response builds with its own defaults and leaves efficiency absent", {
  web <- food_web(list(grazer = "alga"))
  for (assemble in list(model_spec, default_model)) {
    spec <- assemble(web, linear_response(), logistic_growth(growth_rate = 0),
                     metabolism(0), mortality(0))
    model <- build_model(spec)
    expect_identical(check_model(model, for_simulation = FALSE), model)
    expect_true(has_component(model, "linear_response"))
    expect_identical(model$consumption_rate, c(grazer = 1, alga = 0))
    expect_equal(model$consumers$preferences["grazer", "alga"], 1, tolerance = 0)
    expect_false(has_component(model, "efficiency"))
    expect_false("efficiency" %in% components(model)$id)
    expect_false("efficiency" %in% property_names(model))
    expect_error(model$efficiency, class = "end_missing_component")
    missing <- tryCatch(check_model(model), end_incomplete_model = identity)
    expect_s3_class(missing, "end_incomplete_model")
    expect_identical(missing$missing, "efficiency")
    expect_error(simulate_model(model, initial = 1, times = 0:1),
                 "efficiency", class = "end_incomplete_model")
  }
  linear <- component_catalog("linear_response")
  expect_setequal(linear$requires[[1L]], c("consumption_rate", "consumers_preferences"))
  expect_true("efficiency" %in% linear$can_embed[[1L]])
})

test_that("supplying zero efficiency makes a linear model runnable with zero consumer gain", {
  spec <- model_spec(species(c("alga", "grazer")), food_web(list(grazer = "alga")),
                     linear_response(), logistic_growth(growth_rate = 0),
                     metabolism(0), mortality(0))
  original <- build_model(spec)
  model <- build_model(model_recipe(original) + efficiency(0))
  expect_false(has_component(original, "efficiency"))
  expect_identical(check_model(model), model)
  providers <- components(model)
  expect_identical(providers$origin[providers$id == "efficiency"], "explicit")
  times <- c(0, 0.3, 1)
  observed <- biomass_matrix(simulate_model(model, c(alga = 2, grazer = 1), times,
                                             extinction = NULL))
  # With one grazer of constant biomass 1 and unit rate and preference, A' = -A.
  expect_equal(unname(observed[, "alga"]), 2 * exp(-times), tolerance = 1e-7)
  expect_equal(unname(observed[, "grazer"]), rep(1, length(times)), tolerance = 1e-12)
})

test_that("linear feeding still needs efficiency for simulation on an edgeless web", {
  # The Julia v0.3.2 generic derivative accesses efficiency for every species,
  # including a producer whose prey index is empty.
  web <- food_web(matrix(FALSE, 1, 1, dimnames = list("alga", "alga")))
  for (assemble in list(model_spec, default_model)) {
    spec <- assemble(web, linear_response(), logistic_growth(growth_rate = 0),
                     metabolism(0), mortality(0))
    model <- build_model(spec)
    expect_identical(check_model(model, for_simulation = FALSE), model)
    expect_false(has_component(model, "efficiency"))
    expect_error(simulate_model(model, initial = 1, times = 0:1),
                 "efficiency", class = "end_incomplete_model")
    with_efficiency <- build_model(spec + efficiency(0))
    observed <- biomass_matrix(simulate_model(with_efficiency, initial = 1, times = 0:1))
    expect_equal(as.numeric(observed), c(1, 1), tolerance = 0)
  }
})
