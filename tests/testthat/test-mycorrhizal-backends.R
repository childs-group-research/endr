test_that("access decisions and inherited feeding requests describe the actual solve", {
  spec <- default_model(myco_web(), myco_law())
  model <- build_model(spec, backend = "sparse")
  info <- backend_info(model)
  expect_identical(info$access_layout, "routes")
  expect_equal(info$access_occupancy, 7/12)
  expect_identical(info$feeding_stage, "empty")
  expect_false(info$access_fallback)
  args <- list(model, 1, c(0, .1), nutrients = 1, fungi = .5, show_degenerated = FALSE)
  inherited <- do.call(simulate_model, args)
  expect_identical(backend_info(inherited)$requested, "sparse")
  for (request in c("auto", "grouped", "sparse")) {
    run <- do.call(simulate_model, c(args, list(backend = request)))
    expect_identical(backend_info(run)$requested, request)
    expect_identical(backend_info(run)$effective, if (request == "auto") "grouped" else request)
    expect_identical(backend_info(run)$access_layout, "routes")
    expect_myco_states(run$biomass, inherited$biomass)
  }
  expect_error(build_model(spec, backend = "dense"), class = "end_input_error")
  for (feed in list(classic_response(), linear_response(efficiency = 1))) {
    s <- spec + feed
    expect_error(build_model(s, backend = "grouped"), class = "end_input_error")
    expect_error(build_model(s, backend = "dense"), class = "end_input_error")
    expect_identical(backend_info(build_model(s))$effective, "sparse")
  }
  expect_false("access_layout" %in% names(backend_info(build_model(default_model(myco_web())))))
})

test_that("automatic feeding responds to degree and heterogeneity independently of access", {
  plants <- paste0("p", 1:24)
  web <- food_web(list(a = plants, b = plants))
  s <- default_model(web, mycorrhizal_intake(character(), "P", c(P = 1), list()))
  expect_identical(backend_info(build_model(s))$effective, "grouped")
  edges <- expand.grid(consumer = c("a", "b"), resource = plants, stringsAsFactors = FALSE)
  edges$value <- rep(c(.2, .5), 24)
  model <- build_model(s + efficiency(edges))
  expect_identical(backend_info(model)$effective, "sparse")
  expect_identical(backend_info(model)$feeding_stage, "sparse")
  run <- simulate_model(model, .5, c(0, .1), nutrients = 1, backend = "grouped", show_degenerated = FALSE)
  expect_identical(backend_info(run)$feeding_stage, "grouped")
  expect_identical(dim(fungal_matrix(run)), c(2L, 0L))
  expect_identical(backend_info(model)$requested, "auto")
})
