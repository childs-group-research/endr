reference_rates <- function(model, state, live = rep(TRUE, length(model$species$names))) {
  biomass_rates(0, state, model[["plan"]], live)
}

linear_density_spec <- function(size, nonzero) {
  crowding <- matrix(0, size, size)
  crowding[seq_len(nonzero)] <- 1
  model_spec(species(size), food_web(matrix(FALSE, size, size)),
             logistic_growth(growth_rate = 1, carrying_capacity = 1,
                             producers_competition = crowding),
             linear_response(efficiency = 1), metabolism(0), mortality(0))
}

backend_law_cases <- function() {
  web <- species(c("fish", "plant")) + food_web(list(fish = "plant"))
  specs <- list()
  for (growth in c("logistic", "nutrient")) {
    for (feeding in c("bioenergetic", "classic", "linear")) {
      law <- switch(growth, logistic = logistic_growth(), nutrient = nutrient_intake(2))
      response <- switch(feeding, bioenergetic = bioenergetic_response(),
                         classic = classic_response(), linear = linear_response(efficiency = 1))
      key <- paste(growth, feeding)
      specs[[key]] <- default_model(web, law, response)
    }
  }
  specs[["full layer"]] <- default_model(web, facilitation_layer(list(fish = "plant")))
  specs[["custom layer"]] <- default_model(web, facilitation_layer(list(fish = "plant"),
                                                                   functional_form = `+`))
  specs[["orphan form"]] <- default_model(web, layer_functional_form("facilitation", `+`))
  specs[["partial"]] <- model_spec(web)
  data.frame(
    case = names(specs), spec = I(unname(specs)),
    growth = c(rep("logistic_growth", 3), rep("nutrient_intake", 3), rep("logistic_growth", 3), NA),
    feeding = c(rep(c("bioenergetic_response", "classic_response", "linear_response"), 2),
                "classic_response", "classic_response", "bioenergetic_response", NA),
    effective = c("grouped", "sparse", "sparse", "grouped", "sparse", "sparse",
                  "sparse", "r", "grouped", NA),
    eligible = I(list(c("grouped", "sparse"), "sparse", c("sparse", "dense"), c("grouped", "sparse"),
                      "sparse", "sparse", "sparse", character(), c("grouped", "sparse"), character()))
  )
}

cannibal_spec <- function(efficiency = 0.6) {
  model_spec(species(c("plant", "fish")), food_web(list(fish = c("plant", "fish"))),
             logistic_growth(growth_rate = 0), mortality(0), metabolism(0),
             linear_response(consumption_rate = 1, consumers_preferences = 0.5,
                             efficiency = efficiency))
}

masked_diet_spec <- function(h = 0) {
  web <- species(c("dead", "live", "grazer")) + food_web(list(grazer = c("dead", "live")))
  weights <- data.frame(consumer = "grazer", resource = c("dead", "live"), value = c(0.75, 0.25))
  model_spec(web, logistic_growth(growth_rate = 0), mortality(0), metabolism(c(0, 0, 0.5)),
             bioenergetic_response(maximum_consumption = 10, half_saturation_density = 2,
                                   efficiency = 0.5, hill_exponent = h, consumers_preferences = weights))
}
