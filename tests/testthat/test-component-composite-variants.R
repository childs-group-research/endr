test_that("each ecological law resolves embedded, delegated and shorthand children", {
  web <- food_web(list(grazer = "alga"))
  cases <- list(
    logistic = list(make = logistic_growth, field = "carrying_capacity",
                    child = carrying_capacity, path = "carrying_capacity",
                    expected = c(grazer = 0, alga = 3)),
    nutrient = list(make = nutrient_intake, field = "supply", child = nutrient_supply,
                    path = "nutrients.supply", expected = c(n1 = 3)),
    classic = list(make = classic_response, field = "hill_exponent", child = hill_exponent,
                   path = "hill_exponent", expected = 3),
    bioenergetic = list(make = bioenergetic_response, field = "maximum_consumption",
                        child = maximum_consumption, path = "maximum_consumption",
                        expected = c(grazer = 3, alga = 0)),
    linear = list(make = linear_response, field = "consumption_rate", child = consumption_rate,
                  path = "consumption_rate", expected = c(grazer = 3, alga = 0))
  )
  for (case in cases) {
    make_parent <- function(value) do.call(case$make, setNames(list(value), case$field))
    parent_id <- components(make_parent(NULL))$id[1L]
    family <- if (parent_id %in% c("logistic_growth", "nutrient_intake")) {
      "producer_growth"
    } else {
      "functional_response"
    }
    child <- case$child(3)
    child_id <- components(child)$id
    delegated <- default_model(web, make_parent(NULL))
    for (spec in list(default_model(web, make_parent(3)), default_model(web, make_parent(child)),
                      delegated + child)) {
      model <- build_model(spec)
      expect_true(has_component(model, parent_id))
      expect_true(has_component(model, family))
      expect_identical(model_property(model, case$path), case$expected)
    }
    missing <- expect_error(build_model(delegated), class = "end_missing_component")
    expect_identical(missing$id, parent_id)
    expect_identical(missing$missing, child_id)
    conflict <- expect_error(build_model(default_model(web, make_parent(child), case$child(1))),
                             class = "end_component_conflict")
    expect_setequal(conflict$path, c(paste0("roots[2].", case$field), "roots[3]"))
  }
})

test_that("law families list their alternatives and reject competing explicit parents", {
  web <- food_web(list(grazer = "alga"))
  expect_setequal(component_catalog("producer_growth")$id,
                  c("logistic_growth", "nutrient_intake", "mycorrhizal_intake"))
  expect_setequal(component_catalog("functional_response")$id,
                  c("bioenergetic_response", "classic_response", "linear_response"))
  pairs <- list(list(logistic_growth(), nutrient_intake()),
                list(bioenergetic_response(), classic_response()),
                list(bioenergetic_response(), linear_response()),
                list(classic_response(), linear_response()))
  for (pair in pairs) {
    error <- expect_error(build_model(model_spec(web, pair[[1L]], pair[[2L]])),
                          class = "end_component_conflict")
    expect_identical(error$path, c("roots[2]", "roots[3]"))
  }
})
