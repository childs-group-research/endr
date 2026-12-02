allometry_web <- function() {
  species(c("trout", "alga", "grazer", "reed")) +
    food_web(data.frame(consumer = c("trout", "grazer"),
                        resource = c("grazer", "alga")))
}

test_that("raw and trophic-ratio masses preserve species coordinates", {
  masses <- c(trout = 81, alga = 16, grazer = 4, reed = 9)
  nodes <- species(names(masses))
  for (input in list(unname(masses), rev(masses))) {
    model <- build_model(model_spec(nodes, body_mass(input)))
    expect_identical(model$body_mass, masses)
    expect_false(has_component(model, "food_web"))
  }
  implied <- build_model(model_spec(body_mass(masses)))
  expect_identical(implied$species$names, names(masses))
  expect_identical(implied$body_mass, masses)
  expect_identical(build_model(model_spec(nodes, body_mass(2)))$body_mass,
                   c(trout = 2, alga = 2, grazer = 2, reed = 2))
  chain <- build_model(model_spec(allometry_web(), body_mass(z = 10)))
  expect_equal(chain$trophic$levels, c(trout = 3, alga = 1, grazer = 2, reed = 1),
               tolerance = 1e-12)
  expect_equal(chain$body_mass, c(trout = 100, alga = 1, grazer = 10, reed = 1),
               tolerance = 1e-12)
  expect_error(build_model(model_spec(nodes, body_mass(z = 2))), class = "end_missing_component")
  expect_error(build_model(model_spec(nodes, body_mass(masses[-1]))), class = "end_input_error")
  expect_error(body_mass(1, z = 2), class = "end_input_error")
  expect_error(body_mass(), class = "end_input_error")
  expect_error(body_mass(z = -1), class = "end_input_error")
  expect_error(body_mass(c(1, Inf)), class = "end_input_error")
  expect_error(body_mass(c(1, -1)), class = "end_input_error")
})

test_that("metabolic class must cover the web and agree with producer and consumer roles", {
  base <- model_spec(allometry_web())
  classes <- c(trout = "ectotherm", alga = "producer", grazer = "invertebrate", reed = "producer")
  for (input in list(unname(classes), rev(classes))) {
    expect_identical(build_model(base + metabolic_class(input))$metabolic_class, classes)
  }
  for (consumer in c("invertebrate", "ectotherm")) {
    expected <- classes
    expected[c("trout", "grazer")] <- consumer
    preset <- metabolic_class(paste0("all_", consumer, "s"))
    expect_identical(build_model(base + preset)$metabolic_class, expected)
  }
  producer_as_consumer <- consumer_as_producer <- classes
  producer_as_consumer["reed"] <- "invertebrate"
  consumer_as_producer["grazer"] <- "producer"
  for (invalid in list(producer_as_consumer, consumer_as_producer, classes[-1],
                       unname(classes[-1]), c(trout = "ectotherm", alga = "producer",
                                              grazer = "invertebrate", fern = "producer"))) {
    expect_error(build_model(base + metabolic_class(invalid)), class = "end_input_error")
  }
  expect_error(metabolic_class(c("bird", "producer")), class = "end_input_error")
  expect_error(build_model(model_spec(species(names(classes)), metabolic_class(rev(classes)))),
               class = "end_missing_component")
})

test_that("all four Miele presets use the supplied masses, class and eligible species", {
  masses <- c(trout = 81, alga = 16, grazer = 4, reed = 9)
  classes <- c(trout = "ectotherm", alga = "producer", grazer = "invertebrate", reed = "producer")
  rates <- growth_rate("miele2019") + mortality("miele2019") +
    metabolism("miele2019") + maximum_consumption("miele2019")
  spec <- model_spec(rates, metabolic_class(rev(classes)), allometry_web(), body_mass(rev(masses)))
  manual <- build_model(spec)
  defaults <- build_model(default_model(allometry_web(), body_mass(rev(masses)),
                                        metabolic_class(rev(classes)), mortality("miele2019")))
  for (model in list(manual, defaults)) {
    expect_identical(model$metabolic_class, classes)
    expect_identical(model$body_mass, masses)
    expect_equal(model$growth_rate, c(0, 1, 0, 1) * masses^(-0.25), tolerance = 1e-12)
    expect_equal(model$mortality, c(0.0314, 0.0138, 0.0314, 0.0138) * masses^(-0.25),
                 tolerance = 1e-12)
    expect_equal(model$metabolism, c(0.88, 0, 0.314, 0) * masses^(-0.25), tolerance = 1e-12)
    expect_identical(model$maximum_consumption, c(trout = 4, alga = 0, grazer = 8, reed = 0))
    providers <- components(model)
    expect_identical(providers$origin[providers$id == "body_mass"], "explicit")
    expect_identical(providers$origin[providers$id == "metabolic_class"], "explicit")
    expect_true(all(providers$variant[providers$id %in% components(rates)$id] == "miele2019"))
  }
})

test_that("custom coefficients are indexed by class before evaluating a times mass to b", {
  base <- model_spec(allometry_web(),
                     body_mass(c(reed = 9, grazer = 4, alga = 16, trout = 81)),
                     metabolic_class(c("ectotherm", "producer", "invertebrate", "producer")))
  plants <- c(b = -0.5, a = 2)
  inverts <- c(a = 0.5, b = 2)
  fish <- c(a = 3, b = 0.25)
  all_classes <- allometry(invertebrate = inverts, ectotherm = fish, producer = plants)
  herbivores_and_predators <- allometry(ectotherm = fish, invertebrate = inverts)
  rates <- growth_rate(allometry(producer = plants)) + metabolism(all_classes) +
    mortality(all_classes) + maximum_consumption(herbivores_and_predators)
  model <- build_model(base + rates)
  expected <- c(trout = 3 * 81^0.25, alga = 2 * 16^(-0.5),
                grazer = 0.5 * 4^2, reed = 2 * 9^(-0.5))
  expect_equal(model$metabolism, expected, tolerance = 1e-12)
  expect_equal(model$mortality, expected, tolerance = 1e-12)
  expect_equal(model$growth_rate, expected * c(0, 1, 0, 1), tolerance = 1e-12)
  expect_equal(model$maximum_consumption, expected * c(1, 0, 1, 0), tolerance = 1e-12)
  expect_identical(components(rates)$variant, rep("allometry", 4))
  expect_error(base + all_classes, class = "end_input_error")
})

test_that("manual allometry requires both traits and defaults fill each missing trait separately", {
  web <- allometry_web()
  base <- model_spec(web)
  masses <- body_mass(16)
  classes <- metabolic_class("all_ectotherms")
  preset <- metabolism("miele2019")
  coefficients <- c(a = 2, b = -0.5)
  custom <- metabolism(allometry(producer = coefficients, invertebrate = coefficients,
                                 ectotherm = coefficients))
  for (rate in list(preset, custom)) {
    for (id in c("body_mass", "metabolic_class")) {
      other <- if (id == "body_mass") classes else masses
      error <- tryCatch(build_model(base + rate + other), end_missing_component = identity)
      expect_s3_class(error, "end_missing_component")
      expect_true(id %in% error$missing)
      supplied <- build_model(default_model(rate, web, other))
      rows <- components(supplied)
      expect_identical(rows$origin[rows$id == id], "hook")
      expect_identical(rows$origin[rows$id == components(other)$id], "explicit")
    }
  }
  with_ratio <- build_model(default_model(web, classes))
  expect_equal(with_ratio$metabolism, c(trout = 0.88 * 100^(-0.25), alga = 0,
                                       grazer = 0.88 * 10^(-0.25), reed = 0),
               tolerance = 1e-12)
  independent <- build_model(base + mortality(0.5))
  expect_false(has_component(independent, "body_mass"))
  expect_false(has_component(independent, "metabolic_class"))
})

test_that("class templates, coefficient names and resulting rates are checked", {
  pair <- c(a = 1, b = 0)
  expect_error(growth_rate(allometry(producer = c(a = 1))), class = "end_input_error")
  expect_error(growth_rate(allometry(producer = c(a = 1, b = 0, c = 1))), class = "end_input_error")
  expect_error(growth_rate(allometry(producer = c(a = 1, a = 0))), class = "end_input_error")
  expect_error(growth_rate(allometry(producer = c(1, 0))), class = "end_input_error")
  expect_error(growth_rate(allometry(producer = c(a = Inf, b = 0))), class = "end_input_error")
  expect_error(growth_rate(allometry(producer = pair, invertebrate = pair)), class = "end_input_error")
  expect_error(metabolism(allometry(producer = pair, invertebrate = pair)), class = "end_input_error")
  expect_error(maximum_consumption(allometry(invertebrate = pair)), class = "end_input_error")

  spec <- model_spec(allometry_web(), metabolic_class("all_ectotherms"))
  zero_mass <- spec + body_mass(0)
  expect_identical(build_model(zero_mass + maximum_consumption("miele2019"))$maximum_consumption,
                   c(trout = 4, alga = 0, grazer = 4, reed = 0))
  expect_error(build_model(zero_mass + growth_rate("miele2019")), class = "end_input_error")
  expect_error(build_model(spec + body_mass(1e200) +
                 growth_rate(allometry(producer = c(a = 1, b = 2)))), class = "end_input_error")
  expect_error(build_model(spec + body_mass(1) +
                 growth_rate(allometry(producer = c(a = -1, b = 0)))), class = "end_input_error")
  expect_error(build_model(model_spec(allometry_web(), body_mass(z = 1e200))),
               class = "end_input_error")
})
