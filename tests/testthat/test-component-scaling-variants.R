test_that("Miele node presets equal their class-specific custom allometries", {
  labels <- c("alga", "snail", "fish")
  base <- model_spec(species(labels), food_web(list(snail = "alga", fish = "snail")),
                     body_mass(z = 10), metabolic_class(c("producer", "invertebrate", "ectotherm")))
  traits <- build_model(base)
  expect_equal(traits$body_mass, c(alga = 1, snail = 10, fish = 100), tolerance = 1e-14)
  web <- model_spec(species(labels), food_web(list(snail = "alga", fish = "snail")))
  for (class in c("invertebrate", "ectotherm")) {
    chosen <- build_model(web + metabolic_class(paste0("all_", class, "s")))
    expect_identical(chosen$metabolic_class, c(alga = "producer", snail = class, fish = class))
  }

  mortality_consumer <- c(a = 0.0314, b = -0.25)
  custom <- list(
    growth_rate = allometry(producer = c(a = 1, b = -0.25)),
    mortality = allometry(c(a = 0.0138, b = -0.25), mortality_consumer, mortality_consumer),
    metabolism = allometry(c(a = 0, b = 0), c(a = 0.314, b = -0.25), c(a = 0.88, b = -0.25)),
    maximum_consumption = allometry(invertebrate = c(a = 8, b = 0), ectotherm = c(a = 4, b = 0))
  )
  constructors <- list(growth_rate = growth_rate, mortality = mortality, metabolism = metabolism,
                       maximum_consumption = maximum_consumption)
  for (id in names(custom)) {
    preset <- build_model(base + constructors[[id]]("miele2019"))
    explicit <- build_model(base + constructors[[id]](custom[[id]]))
    expect_equal(model_property(preset, id), model_property(explicit, id),
                 tolerance = 1e-14, info = id)
  }
})

test_that("Binzer presets equal the published class coefficients at both temperatures", {
  labels <- c("alga", "snail", "fish")
  base <- model_spec(species(labels), food_web(list(snail = "alga", fish = c("alga", "snail"))),
                     body_mass(c(2, 5, 17)), metabolic_class(c("producer", "invertebrate", "ectotherm")))
  # Coefficients from the five Julia v0.3.2 Binzer2016 constructors.
  consumer_metabolism <- c(a = exp(-16.54), b = -0.31)
  consumer_attack <- c(a = exp(-13.1), b = 0.25, c = -0.8)
  consumer_handling <- c(a = exp(9.66), b = -0.45, c = 0.47)
  custom <- list(
    growth_rate = allometry(c(a = exp(-15.68), b = -0.25), activation_energy = -0.84),
    carrying_capacity = allometry(c(a = 3, b = 0.28), activation_energy = 0.71),
    metabolism = allometry(c(a = 0, b = -0.31), consumer_metabolism, consumer_metabolism, -0.69),
    attack_rate = allometry(c(a = 0, b = 0.25, c = -0.8), consumer_attack, consumer_attack, -0.38),
    handling_time = allometry(c(a = 0, b = -0.45, c = 0.47), consumer_handling, consumer_handling, 0.26)
  )
  constructors <- list(growth_rate = growth_rate, carrying_capacity = carrying_capacity,
                       metabolism = metabolism, attack_rate = attack_rate, handling_time = handling_time)
  for (kelvin in c(293.15, 298.15)) {
    warmed <- base + temperature(kelvin)
    for (id in names(custom)) {
      preset <- build_model(warmed + constructors[[id]]("binzer2016"))
      explicit <- build_model(warmed + constructors[[id]](custom[[id]]))
      expect_equal(model_property(preset, id), model_property(explicit, id),
                   tolerance = 1e-14, info = id)
    }
  }
})

test_that("Miele efficiency overrides distinguish herbivory from carnivory", {
  labels <- c("snail", "fish", "alga")
  base <- model_spec(species(labels), food_web(list(snail = "alga", fish = c("snail", "alga"))))
  pairs <- cbind(c("snail", "fish", "fish"), c("alga", "snail", "alga"))
  for (case in list(
    list(recipe = efficiency("miele2019"), h = 0.45, c = 0.85),
    list(recipe = efficiency("miele2019", herbivorous = 0), h = 0, c = 0.85),
    list(recipe = efficiency("miele2019", carnivorous = 1), h = 0.45, c = 1),
    list(recipe = efficiency("miele2019", herbivorous = 0.2, carnivorous = 0.4), h = 0.2, c = 0.4)
  )) {
    model <- build_model(base + case$recipe + consumers_preferences("homogeneous"))
    expected <- matrix(0, 3L, 3L, dimnames = list(labels, labels))
    expected[pairs] <- c(case$h, case$c, case$h)
    expect_identical(as.matrix(model$efficiency), expected)
  }
  expected[pairs] <- c(1, 0.5, 0.5)
  expect_identical(as.matrix(model$consumers$preferences), expected)
  expect_error(efficiency(0.5, herbivorous = 0.45), class = "end_input_error")
  expect_error(efficiency(0.5, carnivorous = 0.85), class = "end_input_error")
  expect_error(efficiency("miele2019", herbivorous = -0.1), class = "end_input_error")
  expect_error(efficiency("miele2019", carnivorous = 1.1), class = "end_input_error")
})

test_that("R allometry requires canonical class and coefficient spellings", {
  for (abbreviation in c("p", "prod", "i", "inv", "e", "ect")) {
    args <- setNames(list(c(a = 1, b = 0)), abbreviation)
    expect_error(do.call(allometry, args), class = "end_input_error")
  }
  alternate <- allometry(producer = c(prefactor = 1, source_exponent = 0))
  expect_error(growth_rate(alternate), class = "end_input_error")
  expect_error(body_mass(Z = 10), class = "end_input_error")
})
