dated_topology_model <- function() {
  labels <- c("grazer", "alga", "moss", "seed")
  build_model(default_model(species(labels), food_web(list(grazer = "alga")),
                            logistic_growth(growth_rate = 0), nutrient_nodes(c("N", "P")),
                            classic_response(body_mass = 1, attack_rate = 0, handling_time = 0),
                            layer_topology("refuge", list(moss = "alga")),
                            metabolism(0), mortality(c(0, 1, 0, 0))))
}

test_that("dated snapshots use actual recorded initial, off-grid threshold and intervention times inclusively", {
  model <- dated_topology_model()
  harvest <- state_event(3.5, function(time, state, model) {
    state$species["moss"] <- 0
    state
  })
  for (method in c("lsodar", "radau")) {
    run <- simulate_model(model, initial = c(1, 1, 1, 0), times = c(2, 4, 5), events = list(harvest),
                          extinction = extinction_control(0.5), solver = solver_control(method = method))
    records <- extinctions(run)
    expect_identical(records$species, c("seed", "alga", "moss"))
    expect_identical(records$cause, c("initial", "threshold", "intervention"))
    crossing <- records$time[2L]
    expect_lt(abs(crossing - (2 + log(2))), 1e-7)
    expect_false(any(c(crossing, 3.5) %in% run$time))

    start <- get_topology(run, date = 2)
    before <- get_topology(run, date = crossing - 1e-8)
    at <- get_topology(run, date = crossing)
    after <- get_topology(run, date = crossing + 1e-8)
    expect_identical(live_nodes(start)$name, c("grazer", "alga", "moss"))
    expect_identical(live_nodes(before), live_nodes(start))
    expect_true(food_web_matrix(before)["grazer", "alga"])
    expect_true(adjacency_matrix(before, edge = "refuge")["moss", "alga"])
    expect_identical(live_nodes(at), data.frame(index = c(1L, 3L), name = c("grazer", "moss")))
    expect_identical(live_nodes(after), live_nodes(at))
    expect_equal(sum(food_web_matrix(at, prune = FALSE)), 0)
    expect_equal(sum(adjacency_matrix(at, edge = "refuge", prune = FALSE)), 0)
    expect_identical(starving_consumers(at), data.frame(index = 1L, name = "grazer"))
    expect_identical(extinctions(run, date = crossing)$species, c("seed", "alga"))
    expect_identical(live_nodes(get_topology(run, date = 3.5 - 1e-8)), live_nodes(at))
    final <- get_topology(run, date = 3.5)
    expect_identical(live_nodes(final), data.frame(index = 1L, name = "grazer"))
    expect_identical(get_topology(run, date = NULL), get_topology(run, date = 5))
    expect_identical(live_nodes(get_topology(run)), live_nodes(final))
    hypothetical <- remove_species(before, "grazer")
    expect_identical(live_nodes(hypothetical)$name, c("alga", "moss"))
    expect_true(food_web_matrix(before)["grazer", "alga"])
    expect_identical(get_model(run), model)
    expect_identical(live_nodes(model)$name, c("grazer", "alga", "moss", "seed"))

    # Logistic growth has no dynamic nutrients, but structural nutrient nodes
    # and all their original labels survive each dated species removal.
    expect_identical(dim(nutrient_matrix(run)), c(3L, 0L))
    for (topology in list(before, at, final)) {
      expect_identical(live_nodes(topology, "nutrients"), data.frame(index = 1:2, name = c("N", "P")))
    }
    expect_identical(as.matrix(adjacency_matrix(at, target = "nutrients")),
                     matrix(c(FALSE, TRUE, FALSE, TRUE), 2L, dimnames = list(c("grazer", "moss"), c("N", "P"))))
    for (group in c("species", "nutrients", "consumers", "producers", "prey", "tops")) {
      expect_identical(live_nodes(run, group), live_nodes(final, group))
      expect_identical(n_live(run, group), n_live(final, group))
    }
    expect_identical(trophic_adjacency(run), list(grazer = character()))
    expect_identical(food_web_matrix(run), food_web_matrix(final))
    expect_identical(adjacency_matrix(run, edge = "refuge"), adjacency_matrix(final, edge = "refuge"))
    expect_identical(isolated_producers(run), isolated_producers(final))
    expect_identical(starving_consumers(run), starving_consumers(final))
    expect_identical(disconnected_components(run), disconnected_components(final))
    expect_length(disconnected_components(run), 3L)
  }
})

test_that("an empty final community has typed diagnostics and an intact original food web", {
  spec <- default_model(food_web(list(grazer = "alga")), growth_rate(0), metabolism(0), mortality(0))
  run <- simulate_model(spec, 1, 0:2, events = list(state_event(0.5, function(time, state, model) {
    state$species[] <- 0
    state
  })))
  empty <- data.frame(index = integer(), name = character())
  for (group in c("species", "producers", "consumers", "prey", "tops")) {
    expect_identical(live_nodes(run, group), empty)
    expect_identical(n_live(run, group), 0L)
  }
  expect_identical(starving_consumers(run), empty)
  expect_identical(isolated_producers(run), empty)
  expect_identical(disconnected_components(run), list())
  expect_length(trophic_adjacency(run), 0L)
  expect_identical(dim(food_web_matrix(run)), c(0L, 0L))
  expect_equal(sum(food_web_matrix(run, prune = FALSE)), 0)
  expect_equal(sum(food_web_matrix(get_model(run))), 1)
  expect_identical(n_live(get_topology(run, date = 0.5 - 1e-8)), 2L)
  expect_identical(n_live(get_topology(run, date = 0.5)), 0L)
})

test_that("topology dates use the saved interval and a solution cannot also request hypothetical removals", {
  model <- dated_topology_model()
  run <- simulate_model(model, 1, c(1, 2, 3, 4), extinction = NULL,
                        steady_state = steady_state_control(atol = 2, rtol = 0, consecutive = 1))
  expect_identical(run$time, c(1, 2))
  expect_identical(live_nodes(get_topology(run, date = 2)), live_nodes(model))
  for (date in list(0, 2.0001, 4, NA_real_, NaN, Inf, c(1, 2), matrix(1), "1")) {
    expect_error(get_topology(run, date = date), class = "end_input_error")
  }
  expect_error(get_topology(run, without_species = "grazer"), class = "end_input_error")
  expect_error(get_topology(run, date = 1.5, without_nutrients = "N"), class = "end_input_error")
  expect_error(get_topology(run, without_species = NULL), class = "end_input_error")
  expect_error(get_topology(run, without_nutrients = NULL), class = "end_input_error")
  expect_error(get_topology(model, date = NULL), class = "end_input_error")
  expect_error(get_topology(model, date = 1, without_species = "alga"), class = "end_input_error")
  expect_error(get_topology(run, other = 1), class = "end_input_error")
})

test_that("small positive biomass absent from the event log remains a live structural node", {
  model <- dated_topology_model()
  run <- simulate_model(model, c(1, 1e-14, 1, 1), c(0, 0.5), extinction = NULL)
  expect_true(all(biomass_matrix(run)[, "alga"] > 0 & biomass_matrix(run)[, "alga"] < 1e-12))
  expect_identical(nrow(extinctions(run)), 0L)
  # Species-only solutions saved before the event log was added have no
  # evidence of a removal. Small stored observations do not supply one.
  legacy <- run
  legacy[["extinctions"]] <- NULL
  for (solution in list(run, legacy)) {
    expect_identical(n_live(solution), 4L)
    expect_identical(live_nodes(get_topology(solution, date = 0.25)), live_nodes(model))
    expect_true(food_web_matrix(solution)["grazer", "alga"])
  }
})
