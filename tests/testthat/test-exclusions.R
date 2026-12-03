test_that("an excluded default stays absent until explicitly supplied", {
  web <- food_web(list(grazer = "alga"))
  spec <- default_model(web, without = "mortality")
  partial <- build_model(spec)
  expect_false(has_component(partial, "mortality"))
  expect_identical(check_model(partial, for_simulation = FALSE), partial)
  err <- tryCatch(check_model(partial), end_incomplete_model = identity)
  expect_s3_class(err, "end_incomplete_model")
  expect_identical(err$missing, "mortality")

  recipe <- model_recipe(partial)
  expect_identical(recipe, spec)
  expect_false(has_component(build_model(recipe + growth_rate(2)), "mortality"))
  together <- build_model(default_model(web, mortality(0.1), without = "mortality"))
  later <- recipe |> mortality(0.1) |> build_model()
  expect_identical(components(later), components(together))
  expect_identical(later$mortality, c(grazer = 0.1, alga = 0.1))
  expect_identical(check_model(later), later)
  expect_false(has_component(partial, "mortality"))
  expect_error(build_model(recipe + mortality(0.1) + mortality(0.2)),
               class = "end_component_conflict")
})

test_that("family and concrete exclusions apply to the selected default law", {
  web <- food_web(list(grazer = "alga"))
  for (id in c("producer_growth", "logistic_growth")) {
    spec <- default_model(web, without = id)
    partial <- build_model(spec)
    expect_false(has_component(partial, "producer_growth"))
    expect_false(has_component(partial, "growth_rate"))
    expect_true(has_component(partial, "functional_response"))
    expect_true(has_component(build_model(spec + logistic_growth()), "logistic_growth"))
  }
  # Nutrient nodes change the default choice to nutrient intake.
  nutrient_spec <- default_model(web, nutrient_nodes("N"), without = "logistic_growth")
  expect_true(has_component(build_model(nutrient_spec), "nutrient_intake"))
  suppressed <- default_model(web, nutrient_nodes("N"), without = "nutrient_intake")
  expect_false(has_component(build_model(suppressed), "producer_growth"))

  both <- default_model(web, without = c("producer_growth", "functional_response"))
  partial <- build_model(both)
  err <- tryCatch(check_model(partial), end_incomplete_model = identity)
  expect_setequal(err$missing, c("producer_growth", "functional_response"))
  complete <- build_model(both + logistic_growth() + classic_response())
  expect_identical(check_model(complete), complete)
})

test_that("excluded required children and on-demand traits accept explicit providers", {
  web <- food_web(list(grazer = "alga"))
  spec <- default_model(web, without = "growth_rate")
  err <- tryCatch(build_model(spec), end_missing_component = identity)
  expect_s3_class(err, "end_missing_component")
  expect_identical(err$missing, "growth_rate")
  expect_identical(err$id, "logistic_growth")
  expect_match(err$path, "logistic_growth")

  expect_identical(build_model(spec + growth_rate(2))$growth_rate, c(grazer = 0, alga = 2))
  embedded <- build_model(spec + logistic_growth(growth_rate = 3))
  records <- components(embedded)
  expect_identical(records$origin[records$id == "growth_rate"], "embedded")
  expect_identical(embedded$growth_rate, c(grazer = 0, alga = 3))
  hooks <- default_model(web, without = "body_mass")
  err <- tryCatch(build_model(hooks), end_missing_component = identity)
  expect_s3_class(err, "end_missing_component")
  expect_identical(err$missing, "body_mass")
  expect_identical(build_model(hooks + body_mass(2))$body_mass, c(grazer = 2, alga = 2))
})

test_that("excluding structure blocks implication and permits an explicit replacement", {
  labels <- c("alga", "grazer")
  links <- matrix(c(0, 1, 0, 0), 2L, dimnames = list(labels, labels))
  web <- food_web(links)
  for (id in c("species", "food_web")) {
    spec <- default_model(efficiency(links), without = id)
    err <- tryCatch(build_model(spec), end_missing_component = identity)
    expect_s3_class(err, "end_missing_component")
    expect_identical(err$missing, id)
    explicit <- if (id == "species") species(labels) else web
    ready <- build_model(spec + explicit)
    expect_identical(ready$species$names, labels)
    expect_identical(unname(as.matrix(ready$trophic$matrix)), unname(links > 0))
  }

  # Check both routes to an automatic nutrient index: data and fallback.
  for (term in list(nutrient_supply(c(N = 1, P = 2)), nutrient_intake())) {
    spec <- default_model(web, term, without = "nutrient_nodes")
    err <- tryCatch(build_model(spec), end_missing_component = identity)
    expect_s3_class(err, "end_missing_component")
    expect_true("nutrient_nodes" %in% err$missing)
    ready <- build_model(spec + nutrient_nodes(c("N", "P")))
    expect_identical(ready$nutrients$names, c("N", "P"))
  }
})

test_that("without accepts exact component and family identifiers", {
  for (invalid in list("", "mortal", "ProducerGrowth", NA_character_, 1L,
                       matrix("mortality"), list("mortality"))) {
    expect_error(default_model(without = invalid), class = "end_input_error")
  }
  expect_identical(default_model(without = character()), default_model())
})
