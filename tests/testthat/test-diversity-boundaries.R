test_that("community measures on mixed solutions use species at every observation", {
  model <- default_model(
    species(c("alga", "reed")), food_web(matrix(FALSE, 2, 2)),
    nutrient_intake(c("N", "P"), growth_rate = 0, turnover = 0),
    mortality(0), metabolism(0)
  )
  drain <- state_event(1, function(time, state, model) {
    state$nutrients["N"] <- 0
    state
  })
  remove_alga <- state_event(2, function(time, state, model) {
    state$species["alga"] <- 0
    state
  })
  run <- simulate_model(model, initial = 0.5, times = 0:2,
                        nutrients = c(N = 1, P = 3), events = list(drain, remove_alga))
  biomass <- biomass_matrix(run)
  full_state <- cbind(biomass, nutrient_matrix(run))

  # Draining nitrogen leaves both species alive. Removing the alga halves
  # persistence because both original species still count in its denominator.
  expect_identical(richness(run), c(2L, 2L, 1L))
  expect_identical(persistence(run), c(1, 1, 0.5))
  expect_identical(total_biomass(run), c(1, 1, 0.5))
  expect_equal(shannon_diversity(run), c(2, 2, 1), tolerance = 1e-14)
  for (measure in list(richness, persistence, total_biomass, shannon_diversity)) {
    expect_identical(measure(run), measure(biomass))
  }

  # Applying the measures explicitly to all four columns reproduces the
  # full-state convention used by Julia v0.3.2 on this initial community.
  expect_identical(richness(full_state), c(4L, 3L, 2L))
  expect_identical(persistence(full_state), c(1, 0.75, 0.5))
  expect_identical(total_biomass(full_state), c(5, 4, 3.5))
  expect_equal(shannon_diversity(full_state)[1], 2.9710040966100055, tolerance = 1e-14)
  expect_identical(persistence(run, threshold = 0.5), c(0, 0, 0))
  expect_identical(shannon_diversity(run, threshold = 0.5), c(0, 0, 0))
  expect_identical(persistence(full_state, threshold = 0.5), c(0.5, 0.25, 0.25))
})

test_that("effective Shannon diversity is zero for each empty retained community", {
  expect_identical(shannon_diversity(numeric(0)), 0)
  expect_identical(shannon_diversity(c(0, 0)), 0)
  expect_identical(shannon_diversity(matrix(numeric(0), nrow = 2L, ncol = 0L)), c(0, 0))

  biomass <- rbind(c(2, 0), c(0.25, 0.5), c(1, 1))
  expect_equal(shannon_diversity(biomass, threshold = 0.5), c(1, 0, 2), tolerance = 1e-14)
  expect_identical(richness(biomass, threshold = 0.5), c(1L, 0L, 2L))
  expect_identical(persistence(biomass, threshold = 0.5), c(0.5, 0, 1))
  expect_identical(total_biomass(biomass), c(2, 0.75, 2))
})
