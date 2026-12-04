test_that("package authors can compose built-in recipes and compute their own measures", {
  producer_traits <- function(r, K) growth_rate(r) + carrying_capacity(K)
  web <- food_web(list(grazer = "alga"))
  model <- build_model(default_model(web) + producer_traits(0.5, 2))
  expect_identical(model$growth_rate, c(grazer = 0, alga = 0.5))
  expect_identical(model$carrying_capacity, c(grazer = 0, alga = 2))
  paths <- components(model)
  expect_true(all(c("body_mass", "metabolic_class") %in% paths$id[paths$origin == "hook"]))
  max_growth <- function(x) max(model_property(x, "growth_rate"))
  expect_identical(max_growth(model), 0.5)
  expect_false("max_growth" %in% property_names(model))
  expect_error(model_property(model, "max_growth"), class = "end_input_error")
})

test_that("the v1 construction interface uses a package-owned catalogue and resolver", {
  catalogue <- component_catalog()
  catalogue$id[1L] <- "external_rate"
  expect_error(component_catalog("external_rate"), class = "end_input_error")
  expect_false("external_rate" %in% component_catalog()$id)
  spec <- default_model(food_web(list(grazer = "alga")))
  for (key in c("defaults_status", "defaults", "hooks")) {
    supplied <- setNames(list(function(...) stop("unexpected hook evaluation")), key)
    expect_error(do.call(add_components, c(list(spec), supplied)), class = "end_input_error")
    expect_error(do.call(default_model, supplied), class = "end_input_error")
  }
  exports <- getNamespaceExports("endr")
  expect_false(any(c("new_blueprint", "resolve_ecology", "property_providers") %in% exports))
})
