test_that("the native pipe and addition build the same two-species model", {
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

test_that("bundles flatten in declaration order and remain reusable", {
  labels <- c("alga", "grazer")
  edges <- data.frame(consumer = "grazer", resource = "alga")
  nodes <- species(x = labels)
  links <- food_web(x = edges)
  bundle <- nodes + links
  empty <- model_spec()

  expect_s3_class(nodes, "end_blueprint")
  expect_s3_class(bundle, "end_bundle")
  expect_identical(add_components(empty), empty)
  expect_identical(model_spec(bundle), model_spec(nodes, links))
  expect_identical(add_components(empty, bundle + nodes), model_spec(nodes, links, nodes))
  expect_identical(empty + (links + bundle), model_spec(links, nodes, links))
  expect_identical(model_spec(bundle + bundle), model_spec(nodes, links, nodes, links))

  piped <- empty |> species(x = labels) |> food_web(x = edges)
  expect_identical(piped, empty + bundle)
  expect_false(has_component(empty, "species"))
  expect_identical(build_model(model_spec(links, nodes))$species$names, labels)
})

test_that("composing invalid terms reports an input error and preserves the spec", {
  nodes <- species("alga")
  spec <- model_spec(nodes)
  expect_error(spec + spec, class = "end_input_error")
  expect_error(nodes + spec, class = "end_input_error")
  expect_error(spec + NULL, class = "end_input_error")
  expect_error(1 + nodes, class = "end_input_error")
  expect_error(+nodes, class = "end_input_error")
  expect_error(model_spec(named = nodes), class = "end_input_error")
  expect_error(add_components(nodes), class = "end_input_error")
  expect_error(spec |> species(), class = "end_input_error")
  expect_error(spec |> species(labels = "alga"), class = "end_input_error")
  expect_error(species(spec = spec, x = "alga"), class = "end_input_error")
  expect_error(species(x = "alga", x = "grazer"), class = "end_input_error")
  expect_identical(spec, model_spec(nodes))
})

test_that("a partial build distinguishes declared and inferred species", {
  empty <- build_model(model_spec())
  expect_false(withVisible(check_model(empty, for_simulation = FALSE))$visible)
  expect_error(empty$trophic, class = "end_missing_component")
  expect_error(check_model(empty), "food_web", class = "end_incomplete_model")

  feeding <- data.frame(consumer = "grazer", resource = "alga")
  spec <- model_spec(food_web(feeding))
  model <- build_model(spec)
  expect_false(has_component(spec, "species"))
  expect_true(has_component(model, "species"))
  expect_error(model$troph, class = "end_input_error")
  expect_error(model$species$nam, class = "end_input_error")
  expect_error(model$species$names[1] <- "fish", class = "end_input_error")
  snapshot <- model$trophic$matrix
  snapshot["grazer", "alga"] <- FALSE
  expect_true(model$trophic$matrix["grazer", "alga"])
})

test_that("repeated declarations coalesce and conflicts identify both roots", {
  feeding <- data.frame(consumer = c("grazer", "fish"), resource = c("alga", "grazer"))
  spec <- model_spec(food_web(feeding))
  repeated <- build_model(spec + food_web(feeding[2:1, ]))
  expect_identical(repeated$species$names, c("grazer", "alga", "fish"))
  expect_identical(repeated$trophic$matrix, build_model(spec)$trophic$matrix)

  labels <- c("grazer", "alga", "fish")
  branch <- spec + species(labels)
  expect_identical(build_model(branch + species(labels))$species$names, labels)
  conflict <- tryCatch(build_model(branch + species(rev(labels))),
                       end_component_conflict = identity)
  expect_s3_class(conflict, "end_error")
  expect_identical(conflict$path, c("roots[2]", "roots[3]"))
  expect_identical(build_model(branch)$species$names, labels)
})
