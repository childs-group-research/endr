test_that("default_model resolves the bare web's laws, traits and rates", {
  labels <- c("alga", "grazer")
  web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
  spec <- default_model(species(labels), web)
  model <- build_model(spec)

  expect_false(has_component(spec, "logistic_growth"))
  for (id in c("logistic_growth", "bioenergetic_response", "producer_growth",
               "functional_response", "metabolism", "mortality",
               "body_mass", "metabolic_class")) {
    expect_true(has_component(model, id), info = id)
  }
  expect_identical(check_model(model), model)
  expect_equal(model$trophic$levels, c(alga = 1, grazer = 2), tolerance = 1e-12)
  expect_equal(model$body_mass, c(alga = 1, grazer = 10), tolerance = 1e-12)
  expect_identical(model$metabolic_class, c(alga = "producer", grazer = "invertebrate"))
  expect_equal(model$growth_rate, c(alga = 1, grazer = 0), tolerance = 1e-12)
  expect_equal(model$carrying_capacity, c(alga = 1, grazer = 0), tolerance = 0)
  expect_equal(model$hill_exponent, 2, tolerance = 0)
  expect_equal(model$maximum_consumption, c(alga = 0, grazer = 8), tolerance = 1e-12)
  expect_equal(model$half_saturation_density, c(alga = 0, grazer = 0.5), tolerance = 0)
  expect_equal(model$intraspecific_interference, c(alga = 0, grazer = 0), tolerance = 0)
  expect_equal(model$mortality, c(alga = 0, grazer = 0), tolerance = 0)
  expect_identical(names(model$metabolism), labels)
  expect_true(all(abs(model$metabolism - c(0, 0.314 * 10^(-0.25))) <= 1e-12))

  matrix_zero <- matrix(0, 2, 2, dimnames = list(labels, labels))
  competition <- preference <- efficiency <- matrix_zero
  competition["alga", "alga"] <- 1
  preference["grazer", "alga"] <- 1
  efficiency["grazer", "alga"] <- 0.45
  expect_equal(as.matrix(model$producers$competition$matrix), competition, tolerance = 0)
  expect_equal(as.matrix(model$consumers$preferences), preference, tolerance = 0)
  expect_equal(as.matrix(model$efficiency), efficiency, tolerance = 0)
})

test_that("an omnivore splits preferences and assimilates each resource by its role", {
  links <- data.frame(consumer = c("fish", "grazer", "fish"),
                      resource = c("alga", "alga", "grazer"))
  model <- default_model() |> food_web(links) |> build_model()

  expect_identical(model$species$names, c("fish", "alga", "grazer"))
  expect_equal(model$trophic$levels, c(fish = 2.5, alga = 1, grazer = 2),
               tolerance = 1e-12)
  expect_equal(model$body_mass, c(fish = 10^1.5, alga = 1, grazer = 10),
               tolerance = 1e-12)
  expect_equal(as.numeric(model$consumers$preferences["fish", ]),
               c(0, 0.5, 0.5), tolerance = 0)
  expect_equal(as.numeric(model$efficiency["fish", ]),
               c(0, 0.45, 0.85), tolerance = 0)
  expect_identical(check_model(model), model)
})

test_that("a default specification needs a food web when built", {
  expect_error(build_model(default_model()), class = "end_missing_component")
  expect_error(build_model(default_model(species("alga"))), class = "end_missing_component")
})
