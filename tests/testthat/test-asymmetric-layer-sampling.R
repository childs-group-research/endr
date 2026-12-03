test_that("symmetric facilitation and refuge use only pairs eligible in both directions", {
  labels <- c("grazer", "kelp", "fish", "alga", "moss")
  web <- food_web(list(grazer = c("alga", "kelp"), fish = "grazer"))
  plants <- c("kelp", "alga", "moss")
  grazed_plants <- c("kelp", "alga")
  blank <- matrix(FALSE, 5L, 5L, dimnames = list(labels, labels))

  # Every species can facilitate a different producer. Only producers can
  # return the favour. Moss is an ungrazed producer and can still facilitate.
  facilitation <- blank
  facilitation[, plants] <- TRUE
  diag(facilitation) <- FALSE
  mutual_facilitation <- blank
  mutual_facilitation[plants, plants] <- TRUE
  diag(mutual_facilitation) <- FALSE
  # Producers can shelter a prey species. Grazer is prey of fish but cannot
  # provide refuge. Moss can shelter others but cannot receive refuge.
  refuge <- blank
  refuge[plants, c("grazer", grazed_plants)] <- TRUE
  diag(refuge) <- FALSE
  mutual_refuge <- blank
  mutual_refuge["alga", "kelp"] <- mutual_refuge["kelp", "alga"] <- TRUE

  full <- list(facilitation = facilitation, refuge = refuge)
  mutual <- list(facilitation = mutual_facilitation, refuge = mutual_refuge)
  for (order in list(labels, c("moss", "alga", "fish", "kelp", "grazer"))) {
    spec <- model_spec(species(order), web)
    for (layer in names(full)) {
      draw <- function(...) {
        model <- build_model(spec + layer_topology(layer, ...), seed = 19)
        as.matrix(layer_links(model, layer))
      }
      possible <- full[[layer]][order, order]
      reciprocal <- mutual[[layer]][order, order]
      expect_identical(as.matrix(potential_links(build_model(spec), layer)), possible)
      expect_identical(draw(connectance = 1, symmetric = FALSE), possible)
      expect_identical(draw(n_links = sum(possible), symmetric = FALSE), possible)
      expect_identical(draw(connectance = 1, symmetric = TRUE), reciprocal)
      expect_identical(draw(n_links = sum(reciprocal), symmetric = TRUE), reciprocal)
      # Three unordered facilitation pairs permit six arrows; the single
      # unordered refuge pair permits two. Excess directed capacity is one-way.
      expect_error(draw(n_links = sum(reciprocal) + 2L, symmetric = TRUE), class = "end_input_error")
      single_pair <- draw(n_links = 2L, symmetric = TRUE)
      expect_equal(sum(single_pair), 2)
      expect_identical(single_pair, t(single_pair))
      expect_false(any(single_pair & !reciprocal))
      # Ties-to-even rounding counts pairs: round(1.5) = 2 and round(0.5) = 0.
      half <- draw(connectance = 0.5, symmetric = TRUE)
      expect_equal(sum(half), if (layer == "facilitation") 4L else 0L)
      expect_identical(half, t(half))
      expect_false(any(half & !reciprocal))
    }
  }
})

test_that("a one-way eligibility mask permits directed draws and an empty symmetric draw", {
  labels <- c("grazer", "kelp", "fish")
  spec <- model_spec(species(labels), food_web(list(grazer = "kelp", fish = "grazer")))
  empty <- matrix(FALSE, 3L, 3L, dimnames = list(labels, labels))
  for (layer in c("facilitation", "refuge")) {
    draw <- function(...) {
      model <- build_model(spec + layer_topology(layer, ...), seed = 31)
      as.matrix(layer_links(model, layer))
    }
    one_way <- empty
    if (layer == "facilitation") one_way[c("grazer", "fish"), "kelp"] <- TRUE
    if (layer == "refuge") one_way["kelp", "grazer"] <- TRUE
    expect_identical(draw(connectance = 1, symmetric = FALSE), one_way)
    for (value in c(0, 0.5, 1)) {
      expect_identical(draw(connectance = value, symmetric = TRUE), empty)
    }
    expect_identical(draw(n_links = 0, symmetric = TRUE), empty)
    expect_error(draw(n_links = 2, symmetric = TRUE), class = "end_input_error")
  }
})
