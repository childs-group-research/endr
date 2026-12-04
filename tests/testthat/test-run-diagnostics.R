diagnostic_model <- function(web, growth = logistic_growth(growth_rate = 0)) {
  build_model(model_spec(species(c("alga", "grazer", "reed", "snail")), food_web(web),
                         growth, linear_response(efficiency = 1, consumption_rate = 0),
                         metabolism(0), mortality(0)))
}

capture_run_messages <- function(...) {
  messages <- character()
  solution <- withCallingHandlers(simulate_model(...), message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(solution = solution, messages = messages)
}

test_that("reporting reflects the final live graph and preserves the whole solution", {
  model <- diagnostic_model(list(grazer = c("alga", "reed"), snail = "reed"))
  healthy <- capture_run_messages(model, 1, 0:2)
  expect_length(healthy$messages, 0L)
  expect_length(disconnected_components(healthy$solution), 1L)

  event <- state_event(2, function(time, state, model) {
    state$species["reed"] <- 0
    state
  })
  reported <- capture_run_messages(model, 1, 0:2, events = list(event))
  quiet <- capture_run_messages(model, 1, 0:2, events = list(event), show_degenerated = FALSE)
  expect_length(reported$messages, 1L)
  expect_length(quiet$messages, 0L)
  expect_identical(quiet$solution, reported$solution)
  run <- reported$solution
  expect_length(disconnected_components(get_topology(run, date = 1)), 1L)
  groups <- lapply(disconnected_components(run), function(g) live_nodes(g)$name)
  expect_identical(groups, list(c("alga", "grazer"), "snail"))
  expect_identical(starving_consumers(run)$name, "snail")
  expect_identical(isolated_producers(run)$name, character())
  expect_match(reported$messages, "2 disconnected components", fixed = TRUE)
  for (i in seq_along(groups)) {
    expect_match(reported$messages, sprintf("Component %d contains %s.", i, paste(groups[[i]], collapse = ", ")),
                 fixed = TRUE)
  }
  expect_match(reported$messages, "Starving consumers include snail", fixed = TRUE)
  expect_false(grepl("Isolated producers", reported$messages, fixed = TRUE))
})

test_that("disconnection, isolation, starvation and an empty final graph each trigger a message", {
  model <- diagnostic_model(list(grazer = "alga", snail = "reed"))
  split <- capture_run_messages(model, 1, 0:1)
  expect_length(split$messages, 1L)
  expect_match(split$messages, "2 disconnected components", fixed = TRUE)
  expect_identical(isolated_producers(split$solution)$name, character())
  expect_identical(starving_consumers(split$solution)$name, character())

  single <- capture_run_messages(model, c(1, 0, 0, 0), 0:1)
  expect_length(single$messages, 1L)
  expect_identical(isolated_producers(single$solution)$name, "alga")
  expect_match(single$messages, "Isolated producers include alga", fixed = TRUE)
  hungry <- capture_run_messages(model, c(0, 1, 0, 0), 0:1)
  expect_length(hungry$messages, 1L)
  expect_identical(starving_consumers(hungry$solution)$name, "grazer")
  expect_match(hungry$messages, "Starving consumers include grazer", fixed = TRUE)

  empty <- capture_run_messages(model, 0, 0:1)
  empty_quiet <- capture_run_messages(model, 0, 0:1, show_degenerated = FALSE)
  expect_length(empty$messages, 1L)
  expect_match(empty$messages, "final topology is empty", fixed = TRUE)
  expect_length(empty_quiet$messages, 0L)
  expect_identical(empty$solution, empty_quiet$solution)
  expect_identical(empty$solution$status, "completed")
  expect_equal(biomass_matrix(empty$solution), matrix(0, 2, 4, dimnames = list(NULL, c("alga", "grazer", "reed", "snail"))))
  expect_identical(disconnected_components(empty$solution), list())
})

test_that("nutrient nodes belong to the final graph even at zero abundance", {
  model <- diagnostic_model(list(grazer = "alga", snail = "reed"),
                            nutrient_intake(c("N", "P"), growth_rate = 0, turnover = 0))
  # Shared nutrients connect the producers across both feeding pairs.
  healthy <- capture_run_messages(model, 1, 0:1, nutrients = 0)
  expect_length(healthy$messages, 0L)
  only_nutrients <- capture_run_messages(model, 0, 0:1, nutrients = 0)
  expect_length(only_nutrients$messages, 1L)
  groups <- disconnected_components(only_nutrients$solution)
  expect_identical(lapply(groups, function(g) live_nodes(g, "nutrients")$name), list("N", "P"))
  expect_match(only_nutrients$messages, "Component 1 contains N (nutrient).", fixed = TRUE)
  expect_match(only_nutrients$messages, "Component 2 contains P (nutrient).", fixed = TRUE)
})

test_that("show_degenerated requires one logical flag", {
  model <- diagnostic_model(list(grazer = "alga", snail = "reed"))
  for (bad in list(NA, NULL, logical(), 1L, "yes", c(TRUE, FALSE), matrix(TRUE))) {
    expect_error(simulate_model(model, 1, 0:1, show_degenerated = bad), class = "end_input_error")
  }
})
