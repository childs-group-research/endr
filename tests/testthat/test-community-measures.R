test_that("community measures use strict biomass cutoffs and count all original species for persistence", {
  equal <- c(alga = 3L, reed = 3L)
  expect_identical(unname(richness(equal)), 2L)
  expect_identical(unname(persistence(equal)), 1)
  expect_identical(unname(total_biomass(equal)), 6)
  expect_equal(unname(shannon_diversity(equal)), 2, tolerance = 1e-14)

  biomass <- c(dead = 0, equal = 1, surviving = 2)
  expect_identical(unname(richness(biomass, threshold = 1)), 1L)
  expect_identical(unname(persistence(biomass, threshold = 1)), 1/3)
  expect_identical(unname(shannon_diversity(biomass, threshold = 1)), 1)
  expect_identical(unname(total_biomass(biomass)), 3)

  # e^H for retained weights 2 and 4 is 3/2^(2/3), distinct from
  # Shannon entropy itself and from richness. Subthreshold species are excluded.
  expected <- 3 / 2^(2/3)
  expect_equal(unname(shannon_diversity(c(0.25, 1, 2, 4), 1)), expected, tolerance = 1e-14)
  expect_identical(unname(richness(c(0, 0))), 0L)
  expect_identical(unname(persistence(c(0, 0))), 0)
  expect_identical(unname(total_biomass(c(0, 0))), 0)
})

test_that("matrix metrics return one typed value for each row and retain input row order", {
  biomass <- rbind(early = c(0, 1, 2), late = c(3, 3, 0), middle = c(4, 2, 1))
  checks <- list(richness = function(x) richness(x, 1),
                 persistence = function(x) persistence(x, 1),
                 total_biomass = total_biomass,
                 shannon_diversity = function(x) shannon_diversity(x, 1))
  expected <- list(richness = c(1L, 2L, 2L), persistence = c(1/3, 2/3, 2/3),
                   total_biomass = c(3, 6, 7), shannon_diversity = c(1, 2, 3 / 2^(2/3)))
  for (id in names(checks)) {
    calculate <- checks[[id]]
    observed <- calculate(biomass)
    expect_null(dim(observed))
    expect_type(observed, typeof(expected[[id]]))
    expect_equal(unname(observed), expected[[id]], tolerance = 1e-14)
    for (i in seq_len(nrow(biomass))) {
      expect_equal(unname(calculate(biomass[i, , drop = FALSE])), unname(calculate(biomass[i, ])), tolerance = 1e-14)
    }
    # No observation exists for a zero-row matrix, even though it has species.
    none <- calculate(biomass[integer(), , drop = FALSE])
    expect_length(none, 0L)
    expect_type(none, typeof(expected[[id]]))
  }
  empty_columns <- matrix(numeric(), nrow = 3L, ncol = 0L)
  expect_identical(richness(numeric()), 0L)
  expect_identical(persistence(numeric()), NA_real_)
  expect_identical(total_biomass(numeric()), 0)
  expect_identical(unname(richness(empty_columns)), rep(0L, 3L))
  expect_identical(unname(persistence(empty_columns)), rep(NA_real_, 3L))
  expect_identical(unname(total_biomass(empty_columns)), rep(0, 3L))
})

test_that("species-only solution metrics agree with saved biomass and do not modify the extinction log", {
  labels <- c("alga", "reed", "fish")
  spec <- default_model(species(labels), food_web(matrix(FALSE, 3L, 3L)), growth_rate(0), mortality(0), metabolism(0))
  change <- state_event(1:2, function(time, state, model) {
    state$species[] <- if (time == 1) c(2, 2, 1) else c(0, 4, 2)
    state
  })
  solution <- simulate_model(spec, c(0.5, 1, 2), 0:2, events = list(change))
  matrix <- biomass_matrix(solution)
  expect_identical(unname(richness(solution, 1)), c(1L, 2L, 2L))
  expect_identical(unname(persistence(solution, 1)), c(1/3, 2/3, 2/3))
  expect_identical(unname(total_biomass(solution)), c(3.5, 5, 6))
  expect_equal(unname(shannon_diversity(solution, 1)), c(1, 2, 3 / 2^(2/3)), tolerance = 1e-14)
  for (measure in list(richness, persistence, shannon_diversity)) {
    expect_identical(measure(solution, 1), measure(matrix, 1))
  }
  expect_identical(total_biomass(solution), total_biomass(matrix))
  expect_identical(extinctions(solution), data.frame(index = 1L, species = "alga", time = 2, cause = "intervention"))
  # An explicit biomass projection is an ordinary time-by-species matrix
  # even when the underlying solution also has a large nutrient pool.
  mixed <- default_model(species("alga"), food_web(matrix(FALSE, 1L, 1L)),
                         nutrient_intake("N", growth_rate = 0, turnover = 0), mortality(0), metabolism(0))
  chosen <- biomass_matrix(simulate_model(mixed, 2, 0:1, nutrients = 1e6))
  expect_identical(unname(total_biomass(chosen)), c(2, 2))
  expect_identical(unname(richness(chosen)), c(1L, 1L))
})

test_that("Shannon diversity of nonempty communities is invariant to extreme biomass scaling", {
  for (scale in c(1e-310, 1, 1e308)) {
    # For huge biomasses the unscaled sum overflows; their proportions are
    # still exactly those of three equal species.
    expect_equal(shannon_diversity(rep(scale, 3L)), 3, tolerance = 1e-13)
    expect_equal(shannon_diversity(c(scale/2, scale)), 3 / 2^(2/3), tolerance = 1e-12)
  }
  # The rare species has positive biomass, but its relative abundance underflows.
  expect_equal(shannon_diversity(c(1e-300, 1e300)), 1, tolerance = 1e-14)
})

test_that("community measures require finite nonnegative biomass vectors or matrices and scalar cutoffs", {
  for (measure in list(richness, persistence, total_biomass, shannon_diversity)) {
    expect_error(measure(), class = "end_input_error")
    for (invalid in list(c(2, -1), c(1, NA_real_), c(1, Inf), matrix(c(2, NaN, 1, 2), 2L),
                         matrix(c(-0.5, 1), 1L), c("1", "2"), c(TRUE, FALSE), list(1, 2),
                         data.frame(a = 1, b = 2), array(1:8, c(2, 2, 2)))) {
      expect_error(measure(invalid), class = "end_input_error")
    }
  }
  for (measure in list(richness, persistence, shannon_diversity)) {
    for (invalid in list(-1, numeric(), c(0, 1), NA_real_, NaN, Inf, matrix(1), TRUE, "1")) {
      expect_error(measure(c(2, 3), threshold = invalid), class = "end_input_error")
    }
  }
})
