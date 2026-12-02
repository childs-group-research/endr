# Compile link coordinates once. Each incidence matrix has one nonzero per
# feeding link, so aggregation scales with the number of links in the web.
make_biomass_plan <- function(adjacency, parameters, response) {
  links <- Matrix::summary(Matrix::drop0(adjacency))
  consumer <- links$i
  resource <- links$j
  coordinates <- cbind(consumer, resource)
  n <- nrow(adjacency)
  incidence <- function(indices) {
    Matrix::sparseMatrix(i = indices, j = seq_along(indices),
                         x = rep(1, length(indices)), dims = c(n, length(indices)))
  }

  plan <- list(labels = rownames(adjacency), response = response, parameters = parameters,
               producer = which(Matrix::rowSums(adjacency) == 0),
               consumer = consumer, resource = resource,
               by_consumer = incidence(consumer), by_resource = incidence(resource),
               preference = as.numeric(parameters$consumers_preferences[coordinates]),
               efficiency = as.numeric(parameters$efficiency[coordinates]))
  if (response == "classic_response") {
    plan$attack_rate <- as.numeric(parameters$attack_rate[coordinates])
    plan$handling_time <- as.numeric(parameters$handling_time[coordinates])
    plan$consumer_mass <- as.numeric(parameters$body_mass[consumer])
  } else if (response == "linear_response") {
    plan$weighted_consumption_rate <- plan$preference * parameters$consumption_rate[consumer]
  }
  plan
}

check_biomass_plan <- function(plan) {
  p <- plan$parameters
  growing <- plan$producer[p$growth_rate[plan$producer] > 0]
  if (any(p$carrying_capacity[growing] <= 0)) {
    end_abort("Logistic growth requires positive carrying capacity for each growing producer.",
              id = "carrying_capacity")
  }
  if (plan$response == "classic_response") {
    invalid <- unique(plan$consumer[plan$consumer_mass <= 0])
    if (length(invalid)) {
      labels <- plan$labels[invalid]
      end_abort(sprintf("Classic feeding requires positive body mass for consumers: %s.",
                        paste(labels, collapse = ", ")), id = "body_mass", species = labels)
    }
  } else if (plan$response == "bioenergetic_response") {
    if (any(plan$efficiency <= 0)) {
      end_abort("Bioenergetic feeding requires positive efficiency on every feeding link.",
                id = "efficiency")
    }
    if (p$hill_exponent > 0 && any(p$half_saturation_density[plan$consumer] <= 0)) {
      end_abort("With a positive Hill exponent, each consumer needs positive half-saturation density.",
                id = "half_saturation_density")
    }
  }
  invisible(plan)
}

biomass_fluxes <- function(state, plan) {
  p <- plan$parameters
  biomass <- as.numeric(state)
  names(biomass) <- plan$labels

  # Consumers and zero-rate producers have zero production even at K = 0.
  growing <- plan$producer[p$growth_rate[plan$producer] > 0]
  crowding <- as.numeric(p$producers_competition %*% biomass)
  production <- numeric(length(biomass))
  names(production) <- plan$labels
  production[growing] <- p$growth_rate[growing] * biomass[growing] *
    (1 - crowding[growing] / p$carrying_capacity[growing])

  i <- plan$consumer
  prey <- biomass[plan$resource]
  if (plan$response == "linear_response") {
    response <- plan$weighted_consumption_rate * prey
  } else {
    weighted_prey <- plan$preference * abs(prey)^p$hill_exponent
    interference <- 1 + p$intraspecific_interference * biomass
    if (plan$response == "classic_response") {
      attacks <- plan$attack_rate * weighted_prey
      handling <- as.numeric(plan$by_consumer %*% (plan$handling_time * attacks))
      response <- attacks / (plan$consumer_mass * (interference[i] + handling[i]))
    } else {
      total_prey <- as.numeric(plan$by_consumer %*% weighted_prey)
      denominator <- p$half_saturation_density^p$hill_exponent * interference + total_prey
      response <- weighted_prey / denominator[i]
    }
  }
  if (plan$response == "bioenergetic_response") {
    link_gain <- biomass[i] * p$metabolism[i] * p$maximum_consumption[i] * response
    link_loss <- link_gain / plan$efficiency
  } else {
    link_loss <- biomass[i] * response
    link_gain <- plan$efficiency * link_loss
  }

  gain <- as.numeric(plan$by_consumer %*% link_gain)
  loss <- as.numeric(plan$by_resource %*% link_loss)
  names(gain) <- names(loss) <- plan$labels
  metabolism <- biomass * p$metabolism
  mortality <- biomass * p$mortality
  derivative <- production + gain - metabolism - loss - mortality
  list(production = production, gain = gain, loss = loss, metabolism = metabolism,
       mortality = mortality, derivative = derivative)
}

# The first argument follows the ODE solver interface for autonomous equations.
biomass_rates <- function(time, state, plan) {
  biomass_fluxes(state, plan)$derivative
}
