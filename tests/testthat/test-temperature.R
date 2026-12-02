temperature_web <- function() {
  species(c("alga", "grazer", "fish")) + food_web(list(grazer = "alga", fish = c("alga", "grazer")))
}

temperature_traits <- function() {
  body_mass(c(alga = 2, grazer = 5, fish = 17)) +
    metabolic_class(c(alga = "producer", grazer = "invertebrate", fish = "ectotherm"))
}

expect_thermal_values <- function(model, expected) {
  labels <- c("alga", "grazer", "fish")
  links <- cbind(c(2L, 3L, 3L), c(1L, 1L, 2L))
  for (id in names(expected)) {
    value <- model_property(model, id)
    target <- expected[[id]]
    if (id %in% c("attack_rate", "handling_time")) {
      expect_identical(dimnames(value), list(labels, labels))
      expect_true(all(as.matrix(value)[!as.matrix(model$trophic$matrix)] == 0))
      value <- as.numeric(value[links])
    } else {
      expect_identical(names(value), labels)
    }
    # The reference values span more than eleven orders of magnitude.
    # Compare to 5e-13 relative error and require exact zeros off eligible roles.
    expect_length(value, length(target))
    expect_true(all(abs(value - target) <= 5e-13 * abs(target)), info = id)
  }
}

test_that("five Binzer presets reproduce Julia rates at reference and elevated temperatures", {
  base <- model_spec(temperature_web(), temperature_traits(),
                     growth_rate("binzer2016"), carrying_capacity("binzer2016"),
                     metabolism("binzer2016"), attack_rate("binzer2016"), handling_time("binzer2016"))
  # Direct evaluations of the v0.3.2 components with masses 2, 5, 17.
  # Links are grazer -> alga, fish -> alga and fish -> grazer.
  reference <- list(growth_rate = c(1.3031818563407693e-7, 0, 0),
                    carrying_capacity = c(3.642584653185141, 0, 0),
                    metabolism = c(0, 3.9818836693842395e-8, 2.7247715978373316e-8),
                    attack_rate = c(1.7565511129634417e-6, 2.385231416304735e-6, 1.145983893929501e-6),
                    handling_time = c(10525.24687431932, 6068.296305061613, 9334.661687461128))
  warmer <- list(growth_rate = c(2.2761093501744402e-7, 0, 0),
                 carrying_capacity = c(2.273542342114573, 0, 0),
                 metabolism = c(0, 6.295479170494712e-8, 4.307946756564382e-8),
                 attack_rate = c(2.2605914155065226e-6, 3.0696708020059595e-6, 1.4748226418274937e-6),
                 handling_time = c(8856.646452667861, 5106.270245792896, 7854.808472267194))
  expect_thermal_values(build_model(base + temperature(293.15)), reference)
  expect_thermal_values(build_model(base + temperature(298.15)), warmer)
})

test_that("custom thermal allometry uses the source class for a and b and the resource class for c", {
  edges <- function(energy) {
    allometry(producer = c(a = 0, b = 0, c = 2), invertebrate = c(a = 3, b = 1, c = -1),
              ectotherm = c(a = 2, b = 0, c = 0), activation_energy = energy)
  }
  loss <- allometry(producer = c(a = 1, b = 2), invertebrate = c(a = 2, b = 1),
                    ectotherm = c(a = 0.5, b = 0), activation_energy = 0.15)
  rates <- growth_rate(allometry(producer = c(a = 4, b = 2), activation_energy = 0)) +
    carrying_capacity(allometry(producer = c(a = 1.5, b = 1), activation_energy = 0.15)) +
    metabolism(loss) + attack_rate(edges(-0.15)) + handling_time(edges(0.15))
  base <- model_spec(temperature_web(), temperature_traits(), rates)
  expect_identical(components(rates)$variant, rep("temperature_allometry", 5L))
  # Julia v0.3.2. At 293.15 K the three edge coefficients simplify to
  # 3 * 5 * 2^2, 2 * 2^2 and 2 * 5^-1.
  reference <- list(growth_rate = c(16, 0, 0), carrying_capacity = c(3, 0, 0),
                    metabolism = c(4, 10, 0.5), attack_rate = c(60, 8, 0.4),
                    handling_time = c(60, 8, 0.4))
  warmer <- list(growth_rate = c(16, 0, 0), carrying_capacity = c(2.7156473978480173, 0, 0),
                 metabolism = c(3.6208631971306895, 9.052157992826723, 0.4526078996413362),
                 attack_rate = c(66.28253732153846, 8.837671642871795, 0.4418835821435898),
                 handling_time = c(54.31294795696034, 7.241726394261379, 0.362086319713069))
  expect_thermal_values(build_model(base + temperature(293.15)), reference)
  expect_thermal_values(build_model(base + temperature(298.15)), warmer)
})

test_that("temperature is one nonnegative Kelvin scalar and thermal rates require positive Kelvin", {
  graph <- build_model(model_spec() |> temperature())
  expect_identical(graph$temperature, 293.15)
  expect_identical(components(graph)$variant, "scalar")
  expect_identical(build_model(model_spec(temperature(kelvin = 200L)))$temperature, 200)
  expect_identical(build_model(model_spec(temperature(0)))$temperature, 0)
  for (invalid in list(-1, NA_real_, NaN, Inf, numeric(), c(293, 298), matrix(293), "293", TRUE)) {
    expect_error(build_model(model_spec(temperature(invalid))), class = "end_input_error")
  }
  base <- model_spec(temperature_web(), temperature_traits())
  thermal <- growth_rate(allometry(producer = c(a = 2, b = 0), activation_energy = 0))
  expect_error(build_model(base + temperature(0) + thermal), class = "end_input_error")
  missing <- expect_error(build_model(base + thermal), class = "end_missing_component")
  expect_identical(missing$missing, "temperature")
  nonthermal <- growth_rate(allometry(producer = c(a = 2, b = 0), activation_energy = NULL))
  expect_identical(components(nonthermal)$variant, "allometry")
  expect_identical(build_model(base + nonthermal)$growth_rate, c(alga = 2, grazer = 0, fish = 0))
  expect_error(build_model(base + temperature(0.01) + carrying_capacity("binzer2016")),
               class = "end_input_error")
})

test_that("thermal variants declare their dependencies and check their class templates", {
  expect_identical(component_catalog("temperature")$variant, "scalar")
  base <- model_spec(temperature_web(), temperature_traits())
  rates <- list(growth_rate = growth_rate, carrying_capacity = carrying_capacity,
                metabolism = metabolism, attack_rate = attack_rate, handling_time = handling_time)
  for (id in names(rates)) {
    rows <- component_catalog(id)
    for (variant in c("binzer2016", "temperature_allometry")) {
      expect_true(variant %in% rows$variant)
      required <- rows$requires[[match(variant, rows$variant)]]
      expect_true(all(c("body_mass", "metabolic_class", "temperature") %in% required))
    }
    condition <- expect_error(build_model(base + rates[[id]]("binzer2016")), class = "end_missing_component")
    expect_identical(condition$missing, "temperature")
  }
  for (trait in c("body_mass", "metabolic_class")) {
    other <- if (trait == "body_mass") metabolic_class("all_invertebrates") else body_mass(1)
    condition <- expect_error(build_model(model_spec(temperature_web(), temperature(), other,
                                                     attack_rate("binzer2016"))), class = "end_missing_component")
    expect_true(trait %in% condition$missing)
  }
  pair <- c(a = 1, b = 0)
  triple <- c(pair, c = 0)
  expect_error(handling_time(allometry(triple, triple, activation_energy = 0)), class = "end_input_error")
  expect_error(attack_rate(allometry(pair, triple, triple, 0)), class = "end_input_error")
  expect_error(carrying_capacity(allometry(triple, activation_energy = 0)), class = "end_input_error")
  expect_error(growth_rate(allometry(pair, activation_energy = Inf)), class = "end_input_error")
  expect_error(mortality(allometry(pair, pair, pair, 0)), class = "end_input_error")
  expect_error(maximum_consumption(allometry(invertebrate = pair, ectotherm = pair, activation_energy = 0)),
               class = "end_input_error")
})
