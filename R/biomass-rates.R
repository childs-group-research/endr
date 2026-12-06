# Compile link coordinates once. Each incidence matrix has one nonzero per
# feeding link, so aggregation scales with the number of links in the web.
make_biomass_plan <- function(adjacency, parameters, response, growth = "logistic_growth",
                              nutrient_labels = character()) {
  links <- Matrix::summary(Matrix::drop0(adjacency))
  consumer <- links$i
  resource <- links$j
  coordinates <- cbind(consumer, resource)
  n <- nrow(adjacency)
  incidence <- function(indices) {
    Matrix::sparseMatrix(i = indices, j = seq_along(indices),
                         x = rep(1, length(indices)), dims = c(n, length(indices)))
  }

  plan <- list(labels = rownames(adjacency), growth = growth, response = response,
               nutrient_labels = if (growth != "logistic_growth") nutrient_labels else character(),
               parameters = parameters,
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
  if (plan$growth != "logistic_growth") {
    if (!length(plan$nutrient_labels)) {
      end_abort("Nutrient intake requires at least one nutrient for simulation.", id = "nutrient_nodes")
    }
  } else {
    growing <- plan$producer[p$growth_rate[plan$producer] > 0]
    if (any(p$carrying_capacity[growing] <= 0)) {
      end_abort("Logistic growth requires positive carrying capacity for each growing producer.",
                id = "carrying_capacity")
    }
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

biomass_fluxes <- function(state, plan, live = rep(TRUE, length(plan$labels))) {
  p <- plan$parameters
  biomass <- stats::setNames(as.numeric(state[seq_along(plan$labels)]), plan$labels)
  biomass[!live] <- 0
  production <- stats::setNames(numeric(length(biomass)), plan$labels)
  producers <- plan$producer[live[plan$producer]]
  if (plan$growth != "logistic_growth") {
    labels <- plan$nutrient_labels
    nutrient <- stats::setNames(as.numeric(state[length(biomass) + seq_along(labels)]), labels)
  }
  if (plan$growth == "mycorrhizal_intake") {
    fungi <- state[length(biomass) + length(nutrient) + seq_along(plan$fungal_labels)]
    fungi <- stats::setNames(as.numeric(fungi), plan$fungal_labels)
    exchange <- mycorrhizal_fluxes(plan, biomass[plan$producer], nutrient, fungi)
    production[plan$producer] <- exchange$gross
  } else if (plan$growth == "nutrient_intake") {
    limitation <- rep(Inf, length(producers))
    for (j in seq_along(nutrient)) {
      # When the pool is empty its saturation is zero, including at K = 0.
      n <- nutrient[[j]]
      half_saturation <- p$nutrient_half_saturation[live[plan$producer], j]
      fraction <- if (n == 0) 0 else n / (n + half_saturation)
      limitation <- pmin(limitation, fraction)
    }
    production[producers] <- p$growth_rate[producers] * biomass[producers] * limitation
  } else {
    rates <- p$growth_rate
    if (!is.null(plan$layers$facilitation)) {
      rates[producers] <- layer_effect(plan$layers$facilitation, "facilitation",
                                       rates[producers], producers, biomass)
    }
    # A custom facilitation function may change a zero intrinsic rate.
    # A producer whose effective rate remains zero needs no capacity divisor.
    growing <- producers[rates[producers] != 0]
    if (!is.null(plan$layers$facilitation) && any(p$carrying_capacity[growing] <= 0)) {
      end_abort("A nonzero facilitated growth rate requires positive carrying capacity.",
                id = "carrying_capacity")
    }
    crowding <- as.numeric(p$producers_competition %*% biomass)
    production[growing] <- rates[growing] * biomass[growing] *
      (1 - crowding[growing] / p$carrying_capacity[growing])
  }

  i <- plan$consumer
  prey <- biomass[plan$resource]
  if (plan$response == "linear_response") {
    response <- plan$weighted_consumption_rate * prey
  } else {
    weighted_prey <- plan$preference * abs(prey)^p$hill_exponent
    # An extinct resource contributes nothing even at Hill power zero (0^0 = 1).
    # Keep the original diet weights of the surviving resources.
    active_link <- live[i] & live[plan$resource]
    weighted_prey[!active_link] <- 0
    interference <- 1 + p$intraspecific_interference * biomass
    if (plan$response == "classic_response") {
      attack_rates <- plan$attack_rate
      attack_rates[!active_link] <- 0
      attack_rates <- refuge_attack_rates(plan$layers$refuge, attack_rates, plan$resource, biomass)
      attacks <- attack_rates * weighted_prey
      handling <- as.numeric(plan$by_consumer %*% (plan$handling_time * attacks))
      if (!is.null(plan$layers$interference)) {
        interference <- interference + layer_exposure(plan$layers$interference, biomass)
      }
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
  net_production <- production + gain - metabolism
  if (!is.null(plan$layers$competition)) {
    net_production[producers] <- layer_effect(plan$layers$competition, "competition",
                                              net_production[producers], producers, biomass)
  }
  derivative <- net_production - loss - mortality
  flux <- list(production = production, gain = gain, loss = loss, metabolism = metabolism,
               mortality = mortality, derivative = derivative)
  if (plan$growth != "logistic_growth") {
    # Content is per unit of produced biomass. Production already includes
    # the biomass of each producer, including when it later feeds a consumer.
    if (plan$growth == "mycorrhizal_intake") {
      flux$exchange <- exchange
      derivative[plan$producer] <- derivative[plan$producer] - exchange$cost
      uptake <- exchange$nutrient_uptake
    } else {
      uptake <- as.numeric(crossprod(p$nutrient_concentration, production[plan$producer]))
    }
    flux$nutrient_uptake <- stats::setNames(uptake, labels)
    flux$nutrient_supply_flux <- p$nutrient_turnover * (p$nutrient_supply - nutrient)
    flux$nutrient_derivative <- flux$nutrient_supply_flux - flux$nutrient_uptake
    flux$derivative <- c(derivative, flux$nutrient_derivative)
    if (plan$growth == "mycorrhizal_intake") flux$derivative <- c(flux$derivative, exchange$fungal_derivative)
  }
  flux
}

# The first argument follows the ODE solver interface for autonomous equations.
biomass_rates <- function(time, state, plan, live = rep(TRUE, length(plan$labels))) {
  biomass_fluxes(state, plan, live)$derivative
}
