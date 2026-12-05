refuge_attack_model <- function(rates, form) {
  labels <- c("alga", "kelp", "snail", "urchin")
  build_model(model_spec(
    species(labels), food_web(list(snail = c("alga", "kelp"), urchin = c("alga", "kelp"))),
    logistic_growth(growth_rate = 0), metabolism(0), mortality(0),
    classic_response(body_mass = 1, efficiency = 1, hill_exponent = 1,
                     consumers_preferences = 1, attack_rate = rates, handling_time = 0),
    metabolic_class("all_invertebrates"),
    refuge_layer(list(kelp = "alga"), intensity = 0.5, functional_form = form)
  ))
}

test_that("refuge keeps zero attacks at zero independently of the input representation", {
  state <- c(alga = 1, kelp = 1, snail = 1, urchin = 1)
  axes <- list(names(state), names(state))
  links <- data.frame(consumer = c("snail", "urchin", "snail", "urchin"),
                      resource = c("alga", "alga", "kelp", "kelp"), value = c(0, 2, 3, 0))
  stored <- Matrix::sparseMatrix(i = c(3L, 4L, 3L, 4L), j = c(1L, 1L, 2L, 2L),
                                x = links$value, dims = c(4L, 4L), dimnames = axes)
  expect_equal(sum(Matrix::summary(stored)$x == 0), 2)
  inputs <- list(dense = as.matrix(stored), sparse_stored_zeros = stored,
                 sparse_omitted_zeros = Matrix::drop0(stored), table_with_zeros = links,
                 table_without_zeros = links[links$value != 0, ])
  for (input in names(inputs)) {
    calls <- list()
    add_one <- function(x, dx) {
      calls[[length(calls) + 1L]] <<- c(attack = x, exposure = dx)
      x + 1
    }
    model <- refuge_attack_model(inputs[[input]], add_one)
    expect_identical(model$trophic$n_links, 4L, info = input)
    # Both guilds have unit biomass, mass and preference. The two positive
    # attacks become 3 on alga (protected) and 4 on kelp (unprotected).
    observed <- biomass_rates(0, state, model[["plan"]])
    expect_equal(observed, c(alga = -3, kelp = -4, snail = 4, urchin = 3),
                 tolerance = 1e-14, info = input)
    seen <- do.call(rbind, calls)
    expect_equal(seen[order(seen[, "attack"]), , drop = FALSE],
                 cbind(attack = c(2, 3), exposure = c(0.5, 0)), tolerance = 0, info = input)

    control <- refuge_attack_model(inputs[[input]], "default")
    expect_equal(native_rates(control[["plan"]], state),
                 c(alga = -2 / 1.5, kelp = -3, snail = 3, urchin = 2 / 1.5), tolerance = 1e-14)
    expect_equal(biomass_rates(0, state, control[["plan"]]),
                 c(alga = -2 / 1.5, kelp = -3, snail = 3, urchin = 2 / 1.5),
                 tolerance = 1e-14, info = input)
  }
})

test_that("an all-zero scalar attack skips the refuge callback on every feeding link", {
  model <- refuge_attack_model(0, function(x, dx) stop("A zero attack was passed to refuge."))
  labels <- model$species$names
  expect_identical(model$trophic$n_links, 4L)
  expect_equal(biomass_rates(0, rep(1, 4), model[["plan"]]), stats::setNames(numeric(4), labels),
               tolerance = 0)
})
