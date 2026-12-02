test_that("equivalent species maps coalesce after alignment and retain both paths", {
  first <- mortality(c(vole = 0.2, grass = 0.1))
  second <- mortality(c(grass = 0.1, vole = 0.2))
  inferred <- build_model(model_spec(first, second))
  expect_identical(inferred$species$names, c("vole", "grass"))
  expect_identical(inferred$mortality, c(vole = 0.2, grass = 0.1))
  records <- components(inferred)
  expect_true(all(c("id", "family", "variant", "origin", "path") %in% names(records)))
  providers <- records[records$id == "mortality", ]
  expect_setequal(providers$path, c("roots[1]", "roots[2]"))
  expect_true(all(providers$origin == "explicit" & providers$variant == "map"))

  explicit <- build_model(model_spec(first, second, species(c("grass", "vole"))))
  expect_identical(explicit$mortality, c(grass = 0.1, vole = 0.2))
  positional <- build_model(model_spec(mortality(c(0.1, 0.2))))
  expect_identical(positional$species$names, c("s1", "s2"))

  conflict <- tryCatch(build_model(model_spec(first, mortality(c(grass = 0.2, vole = 0.1)))),
                       end_component_conflict = identity)
  expect_s3_class(conflict, "end_component_conflict")
  expect_setequal(conflict$path, c("roots[1]", "roots[2]"))
})

test_that("trophic coefficient tables retain zero-valued links as structural implications", {
  edges <- data.frame(consumer = c("fish", "fish"), resource = c("alga", "grazer"),
                      value = c(0.5, 0))
  spec <- model_spec(efficiency(edges))
  expect_false(has_component(spec, "food_web"))
  inferred <- build_model(spec)
  expect_true(has_component(inferred, "food_web"))
  expect_identical(inferred$species$names, c("fish", "alga", "grazer"))
  expect_true(inferred$trophic$matrix["fish", "grazer"])
  expect_equal(inferred$efficiency["fish", "grazer"], 0)
  expect_equal(inferred$efficiency["fish", "alga"], 0.5)

  expanded <- data.frame(consumer = c("grazer", "fish", "fish"),
                         resource = c("alga", "grazer", "alga"))
  labels <- c("alga", "grazer", "fish", "moss")
  explicit <- build_model(add_components(spec, food_web(expanded), species(labels)))
  expect_identical(explicit$species$names, labels)
  expect_true(explicit$trophic$matrix["grazer", "alga"])
  expect_equal(explicit$efficiency["grazer", "alga"], 0)
  expect_error(build_model(spec + food_web(expanded[expanded$resource == "alga", ])),
               class = "end_error")
})

test_that("aligned coefficient matrices imply one food web in the default model", {
  labels <- c("fox", "vole", "grass")
  weights <- matrix(0, 3, 3, dimnames = list(labels, labels))
  weights["fox", "vole"] <- 0.8
  weights["vole", "grass"] <- 0.4
  reordered <- weights[c(3, 1, 2), c(2, 3, 1)]
  preferences <- 1 * (reordered > 0)
  spec <- default_model(efficiency(weights), efficiency(reordered),
                        consumers_preferences(preferences))
  model <- build_model(spec)
  expect_identical(model$species$names, labels)
  expect_identical(as.matrix(model$trophic$matrix), weights != 0)
  expect_identical(as.matrix(model$efficiency), weights)
  expect_identical(check_model(model), model)
  data <- components(model)
  expect_true(all(data$origin[data$id == "food_web"] == "implied"))
  expect_setequal(data$path[data$id == "efficiency"], c("roots[1]", "roots[2]"))

  preferences["fox", "vole"] <- 0
  expect_error(build_model(default_model(efficiency(weights), consumers_preferences(preferences))),
               class = "end_error")
})

test_that("scalars and named role subsets need an independently supplied structure", {
  expect_error(build_model(model_spec(efficiency(0.4))), class = "end_missing_component")
  expect_error(build_model(default_model(efficiency(0.4))), class = "end_missing_component")
  expect_error(build_model(model_spec(growth_rate(c(grass = 1)))), class = "end_missing_component")

  web <- food_web(data.frame(consumer = "vole", resource = "grass"))
  model <- build_model(model_spec(growth_rate(c(grass = 0.4)), web))
  expect_identical(model$growth_rate, c(vole = 0, grass = 0.4))
})

test_that("omitted, delegated and explicitly embedded feeding children are distinct", {
  web <- food_web(data.frame(consumer = "vole", resource = "grass"))
  supplied <- hill_exponent(1)
  inferred <- build_model(default_model(web, supplied))
  delegated <- build_model(default_model(web, bioenergetic_response(hill_exponent = NULL),
                                         supplied))
  expect_equal(inferred$hill_exponent, 1)
  expect_equal(delegated$hill_exponent, 1)
  implicit_records <- components(inferred)
  response <- implicit_records[implicit_records$id == "bioenergetic_response", ]
  expect_identical(response$family, "functional_response")
  expect_identical(response$origin, "default")

  repeated <- build_model(default_model(web, bioenergetic_response(hill_exponent = supplied),
                                        hill_exponent(1L)))
  data <- components(repeated)
  h <- data[data$id == "hill_exponent", ]
  expect_setequal(h$origin, c("embedded", "explicit"))
  expect_setequal(h$path, c("roots[2].hill_exponent", "roots[3]"))
  conflict <- tryCatch(build_model(default_model(web, bioenergetic_response(), supplied)),
                       end_component_conflict = identity)
  expect_s3_class(conflict, "end_component_conflict")
  expect_setequal(conflict$path, c("roots[2].hill_exponent", "roots[3]"))
  missing <- tryCatch(build_model(default_model(web, bioenergetic_response(hill_exponent = NULL))),
                      end_missing_component = identity)
  expect_s3_class(missing, "end_missing_component")
  expect_true("hill_exponent" %in% missing$missing)
})
