example_topology_model <- function() {
  # Julia v0.3.2 test/user/07-model_topology.jl. Put nutrients first and
  # reverse a's prey declaration to expose accidental dependence on either order.
  build_model(model_spec(
    nutrient_nodes(c("N", "P")), species(letters[1:7]),
    food_web(list(a = c("c", "b"), b = "d", c = "d", e = "c", f = "g")),
    layer_topology("refuge", list(g = "c", d = "g")),
    layer_topology("competition", matrix(FALSE, 7, 7))
  ))
}

topo_nodes <- function(labels, index = seq_along(labels)) {
  data.frame(index = as.integer(index), name = labels[index], stringsAsFactors = FALSE)
}

expect_topology_mask <- function(actual, expected) {
  expect_true(inherits(actual, "sparseMatrix"))
  expect_type(as.matrix(actual), "logical")
  expect_identical(as.matrix(actual), expected)
}

test_that("live queries preserve original food-web roles and compartment-relative indices", {
  model <- example_topology_model()
  full <- get_topology(model)
  expect_s3_class(full, "end_topology")
  labels <- letters[1:7]
  roles <- list(species = 1:7, producers = c(4, 7), consumers = c(1, 2, 3, 5, 6),
                prey = c(2, 3, 4, 7), tops = c(1, 5, 6))
  for (x in list(model, full)) {
    for (group in names(roles)) {
      expect_identical(live_nodes(x, group), topo_nodes(labels, roles[[group]]))
      expect_identical(n_live(x, group), length(roles[[group]]))
    }
    expect_identical(live_nodes(x, "nutrients"), topo_nodes(c("N", "P")))
    expect_identical(n_live(x, "nutrients"), 2L)
    expect_identical(trophic_adjacency(x), list(a = c("b", "c"), b = "d", c = "d",
                                                d = character(), e = "c", f = "g", g = character()))
  }
  pruned <- get_topology(model, without_species = c("f", "c"), without_nutrients = "N")
  for (group in names(roles)) {
    expected <- setdiff(roles[[group]], c(3, 6))
    expect_identical(live_nodes(pruned, group), topo_nodes(labels, expected))
    expect_identical(n_live(pruned, group), length(expected))
  }
  expect_identical(live_nodes(pruned, "nutrients"), topo_nodes(c("N", "P"), 2L))
  expect_identical(trophic_adjacency(pruned), list(a = "b", b = "d", d = character(),
                                                  e = character(), g = character()))
  expect_identical(starving_consumers(pruned), topo_nodes(labels, 5L))
  expect_identical(isolated_producers(pruned), topo_nodes(labels, integer()))
  expect_identical(live_nodes(full), topo_nodes(labels))
})

test_that("pruned and unpruned adjacency keep link orientation and independent labelled axes", {
  labels <- letters[1:7]
  nutrients <- c("N", "P")
  blank <- matrix(FALSE, 7L, 7L, dimnames = list(labels, labels))
  feeding <- blank
  feeding[cbind(c(1, 1, 2, 3, 5, 6), c(2, 3, 4, 4, 3, 7))] <- TRUE
  refuge <- blank
  refuge[cbind(c(7, 4), c(3, 7))] <- TRUE
  uptake <- matrix(FALSE, 7L, 2L, dimnames = list(labels, nutrients))
  uptake[c("d", "g"), ] <- TRUE
  model <- example_topology_model()
  expect_false(has_component(model, "refuge_layer"))
  expect_topology_mask(food_web_matrix(model), feeding)
  expect_topology_mask(adjacency_matrix(model, "species", "refuge", "species"), refuge)
  expect_topology_mask(adjacency_matrix(model, "species", "trophic", "nutrients"), uptake)

  top <- get_topology(model, without_species = c(6, 3), without_nutrients = c(TRUE, FALSE))
  kept <- c("a", "b", "d", "e", "g")
  feeding[c("c", "f"), ] <- feeding[, c("c", "f")] <- FALSE
  refuge[c("c", "f"), ] <- refuge[, c("c", "f")] <- FALSE
  uptake[, "N"] <- FALSE
  for (prune in c(TRUE, FALSE)) {
    sp <- if (prune) kept else labels
    nt <- if (prune) "P" else nutrients
    for (transpose in c(FALSE, TRUE)) {
      orient <- if (transpose) t else identity
      expected <- orient(feeding[sp, sp, drop = FALSE])
      expect_topology_mask(food_web_matrix(top, transpose, prune), expected)
      expect_topology_mask(adjacency_matrix(top, transpose = transpose, prune = prune), expected)
      for (edge in c("refuge", "competition")) {
        mask <- if (edge == "refuge") refuge else blank
        expect_topology_mask(adjacency_matrix(top, "species", edge, "species", transpose, prune),
                             orient(mask[sp, sp, drop = FALSE]))
      }
      expect_topology_mask(adjacency_matrix(top, "species", "trophic", "nutrients", transpose, prune),
                           orient(uptake[sp, nt, drop = FALSE]))
    }
  }
  # Transposition is the operation that reverses returned axes. No nutrient
  # actually has an outgoing trophic link into the species compartment.
  backward <- adjacency_matrix(model, "nutrients", "trophic", "species")
  expect_topology_mask(backward, matrix(FALSE, 2L, 7L, dimnames = list(nutrients, labels)))
})

test_that("removals are atomic, reusable, and always refer to the original index", {
  model <- example_topology_model()
  labels <- letters[1:7]
  start <- get_topology(model)
  one <- remove_species(start, "c")
  two <- remove_species(one, 6L)
  expected <- topo_nodes(labels, c(1, 2, 4, 5, 7))
  for (sel in list(c("c", "f"), c(3, 6), labels %in% c("c", "f"))) {
    expect_identical(live_nodes(get_topology(model, without_species = sel)), expected)
    expect_identical(live_nodes(remove_species(start, sel)), expected)
  }
  expect_identical(live_nodes(two), expected)
  expect_identical(live_nodes(one), topo_nodes(labels, c(1, 2, 4, 5, 6, 7)))
  for (empty in list(NULL, integer(), character(), logical())) {
    expect_identical(live_nodes(remove_species(two, empty)), expected)
  }
  for (bad in list(c("a", "f"), "x", c("a", "a"), c(1, 1), 0, -1, 1.2, Inf, 8, NA_character_,
                   c(TRUE, FALSE), matrix(1L))) {
    expect_error(remove_species(two, bad), class = "end_input_error")
    expect_identical(live_nodes(two), expected)
  }
  for (sel in list("N", 1L, c(TRUE, FALSE))) {
    expect_identical(live_nodes(get_topology(model, without_nutrients = sel), "nutrients"),
                     topo_nodes(c("N", "P"), 2L))
  }
  for (bad in list(c("P", "P"), "a", 3, NA_integer_, c(TRUE, FALSE, TRUE))) {
    expect_error(get_topology(model, without_species = "b", without_nutrients = bad), class = "end_input_error")
  }
  expect_identical(live_nodes(model), topo_nodes(labels))
  expect_identical(n_live(model, "nutrients"), 2L)
  expect_error(get_topology(model, date = 0), class = "end_input_error")
  expect_error(get_topology(model, other = TRUE), class = "end_input_error")
})

test_that("components span live compartments and installed layer topologies in deterministic order", {
  labels <- c("g", "a", "f", "b", "d", "moss")
  base <- model_spec(species(labels), food_web(list(a = "b", f = "g")))
  bare <- build_model(base)
  pieces <- disconnected_components(bare)
  expect_true(all(vapply(pieces, inherits, logical(1), "end_topology")))
  expect_identical(lapply(pieces, live_nodes),
                   lapply(list(c(1, 3), c(2, 4), 5L, 6L), function(i) topo_nodes(labels, i)))
  expect_identical(isolated_producers(bare), topo_nodes(labels, 5:6))
  # A bare facilitation topology connects moss to d without activating a law.
  linked <- build_model(base + layer_topology("facilitation", list(moss = "d")))
  expect_false(has_component(linked, "facilitation_layer"))
  expect_identical(lapply(disconnected_components(linked), live_nodes),
                   lapply(list(c(1, 3), c(2, 4), 5:6), function(i) topo_nodes(labels, i)))
  expect_identical(isolated_producers(linked), topo_nodes(labels, integer()))
  mixed <- build_model(base + nutrient_nodes(c("N", "P")))
  expect_length(disconnected_components(mixed), 1L)
  expect_identical(isolated_producers(mixed), topo_nodes(labels, integer()))
  # Removing every producer leaves two isolated consumers, then the two
  # isolated nutrients, even though the original producer links are retained.
  top <- get_topology(mixed, without_species = c("b", "g", "d", "moss"))
  pieces <- disconnected_components(top)
  expect_identical(lapply(pieces, live_nodes),
                   lapply(list(2L, 3L, integer(), integer()), function(i) topo_nodes(labels, i)))
  expect_identical(lapply(pieces, live_nodes, group = "nutrients"),
                   lapply(list(integer(), integer(), 1L, 2L), function(i) topo_nodes(c("N", "P"), i)))
  expect_identical(starving_consumers(top), topo_nodes(labels, c(2, 3)))
})

test_that("starvation follows directed feeding paths through cycles and excludes non-trophic support", {
  labels <- c("a", "b", "c", "plant", "d", "moss")
  model <- build_model(model_spec(species(labels), food_web(list(a = "b", b = c("a", "plant"),
                                                                 c = "c", d = "a")),
                                  layer_topology("refuge", list(moss = "a"))))
  expect_identical(starving_consumers(model), topo_nodes(labels, 3L))
  top <- get_topology(model, without_species = "plant")
  # Moss still neighbours a, but none of the consumers can reach an
  # original producer via feeding. The self-feeding c is also starving.
  expect_identical(starving_consumers(top), topo_nodes(labels, c(1, 2, 3, 5)))
  expect_identical(isolated_producers(top), topo_nodes(labels, integer()))
  expect_identical(isolated_producers(remove_species(top, "a")), topo_nodes(labels, 6L))
})

test_that("absent compartments and edges differ from present empty and fully removed compartments", {
  bare <- build_model(model_spec(species("s")))
  expect_identical(live_nodes(bare), topo_nodes("s"))
  expect_error(live_nodes(bare, "nutrients"), class = "end_input_error")
  for (group in c("producers", "consumers", "tops", "prey", "unknown")) {
    expect_error(live_nodes(bare, group), class = "end_input_error")
  }
  for (query in list(food_web_matrix, trophic_adjacency, isolated_producers, starving_consumers)) {
    expect_error(query(bare), class = "end_input_error")
  }
  only_nutrients <- build_model(model_spec(nutrient_nodes("N")))
  expect_identical(live_nodes(only_nutrients, "nutrients"), topo_nodes("N"))
  expect_error(live_nodes(only_nutrients), class = "end_input_error")
  empty <- build_model(model_spec(species(0), food_web(matrix(FALSE, 0L, 0L)), nutrient_nodes(0)))
  zero <- data.frame(index = integer(), name = character())
  for (group in c("species", "nutrients", "producers", "consumers", "prey", "tops")) {
    expect_identical(live_nodes(empty, group), zero)
    expect_identical(n_live(empty, group), 0L)
  }
  expect_identical(disconnected_components(empty), list())
  expect_identical(dim(food_web_matrix(empty)), c(0L, 0L))
  expect_error(adjacency_matrix(empty, "species", "refuge", "species"), class = "end_input_error")

  model <- example_topology_model()
  removed <- get_topology(model, without_species = 1:7, without_nutrients = 1:2)
  expect_identical(live_nodes(removed), zero)
  expect_identical(live_nodes(removed, "nutrients"), zero)
  expect_identical(disconnected_components(removed), list())
  expect_identical(dim(adjacency_matrix(removed, "species", "trophic", "nutrients")), c(0L, 0L))
  preserved <- adjacency_matrix(removed, "species", "trophic", "nutrients", prune = FALSE)
  expect_topology_mask(preserved, matrix(FALSE, 7L, 2L, dimnames = list(letters[1:7], c("N", "P"))))
  single <- get_topology(model, without_species = 1:6, without_nutrients = 1:2)
  expect_identical(dim(food_web_matrix(single)), c(1L, 1L))
  expect_identical(dim(adjacency_matrix(single, "species", "trophic", "nutrients", transpose = TRUE)), c(0L, 1L))
})
