#' Specify body-mass scaling for a biological rate
#'
#' For a species of mass `M`, the node rate is `a * M^b` using the
#' coefficients for that species' metabolic class. Supply `producer` for
#' [growth_rate()] or [carrying_capacity()], both consumer classes for
#' [maximum_consumption()], and all three classes for [metabolism()] or
#' [mortality()]. For [attack_rate()] and [handling_time()], also supply
#' `c` for each class. The consumer supplies `a` and `b`, and its resource
#' supplies `c` in `a * M_consumer^b * M_resource^c`. Supply the complete
#' template even when a class is absent from the food web. Species outside
#' the target roles receive a rate of zero.
#'
#' @param ... In order, `producer`, `invertebrate`, `ectotherm`, and
#'   `activation_energy`, all defaulting to `NULL`. Each populated class is
#'   a named, finite numeric vector. Node formulas require `a` (prefactor)
#'   and `b` (mass exponent). The helper can also record `c` (resource mass
#'   exponent for edge formulas) and a finite activation energy in eV.
#'   Supplying an energy (including zero) selects temperature dependence
#'   for growth, capacity, metabolism, attack or handling. The multiplier
#'   is `exp((activation_energy / 8.617e-5) * (1/T - 1/293.15))` for a
#'   positive temperature `T` in kelvins. Growth, metabolism, mortality and
#'   maximum consumption support temperature-independent coefficients.
#' @return A reusable coefficient specification to pass to a rate constructor.
#'   Each rate validates its class and coefficient names.
#' @examples
#' growth_rate(allometry(producer = c(a = 1, b = -0.25)))
#' maximum_consumption(allometry(invertebrate = c(a = 8, b = 0),
#'                               ectotherm = c(a = 4, b = 0)))
#' @export
allometry <- function(...) {
  component_call(allometry_recipe, list(...))
}

allometry_recipe <- function(producer = NULL, invertebrate = NULL, ectotherm = NULL,
                             activation_energy = NULL) {
  if (!is.null(activation_energy)) {
    if (!is.numeric(activation_energy) || !is.null(attributes(activation_energy)) ||
        length(activation_energy) != 1L || !is.finite(activation_energy)) {
      end_abort("Activation energy must be one finite numeric value in eV.")
    }
    activation_energy <- as.double(activation_energy)
  }
  coefficients <- Filter(Negate(is.null),
                         list(producer = producer, invertebrate = invertebrate, ectotherm = ectotherm))
  for (class in names(coefficients)) {
    values <- coefficients[[class]]
    keys <- names(values)
    if (!is.numeric(values) || is.object(values) || !is.null(dim(values)) ||
        !length(values) || any(!is.finite(values)) || is.null(keys) ||
        anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)) {
      end_abort(sprintf("Supply a finite numeric vector with unique coefficient names for %s.", class))
    }
    # Canonical ordering keeps equivalent recipes comparable across branches.
    sorted <- order(keys, method = "radix")
    coefficients[[class]] <- stats::setNames(as.double(values[sorted]), keys[sorted])
  }
  structure(list(coefficients = coefficients, activation_energy = activation_energy),
            class = "end_allometry")
}

# Each named preset also specifies the complete template for custom rates.
miele_node_coefficients <- list(
  growth_rate = list(producer = c(a = 1, b = -0.25)),
  mortality = list(producer = c(a = 0.0138, b = -0.25),
                   invertebrate = c(a = 0.0314, b = -0.25), ectotherm = c(a = 0.0314, b = -0.25)),
  metabolism = list(producer = c(a = 0, b = 0),
                    invertebrate = c(a = 0.314, b = -0.25), ectotherm = c(a = 0.88, b = -0.25)),
  maximum_consumption = list(invertebrate = c(a = 8, b = 0), ectotherm = c(a = 4, b = 0))
)

binzer_allometry <- list(
  growth_rate = allometry_recipe(producer = c(a = exp(-15.68), b = -0.25),
                                 activation_energy = -0.84),
  carrying_capacity = allometry_recipe(producer = c(a = 3, b = 0.28), activation_energy = 0.71),
  metabolism = allometry_recipe(producer = c(a = 0, b = -0.31),
                                invertebrate = c(a = exp(-16.54), b = -0.31),
                                ectotherm = c(a = exp(-16.54), b = -0.31),
                                activation_energy = -0.69),
  attack_rate = allometry_recipe(producer = c(a = 0, b = 0.25, c = -0.8),
                                 invertebrate = c(a = exp(-13.1), b = 0.25, c = -0.8),
                                 ectotherm = c(a = exp(-13.1), b = 0.25, c = -0.8),
                                 activation_energy = -0.38),
  handling_time = allometry_recipe(producer = c(a = 0, b = -0.45, c = 0.47),
                                   invertebrate = c(a = exp(9.66), b = -0.45, c = 0.47),
                                   ectotherm = c(a = exp(9.66), b = -0.45, c = 0.47),
                                   activation_energy = 0.26)
)

rate_allometry_recipe <- function(id, x) {
  if (is.null(x$activation_energy)) {
    variant <- "allometry"
    template <- miele_node_coefficients[[id]]
  } else {
    variant <- "temperature_allometry"
    template <- binzer_allometry[[id]]$coefficients
  }
  if (is.null(template)) end_abort(sprintf("%s does not accept %s.", id, variant), id = id)
  required <- names(template)
  if (!setequal(names(x$coefficients), required)) {
    end_abort(sprintf("%s requires coefficients for exactly these classes: %s.",
                      id, paste(required, collapse = ", ")), id = id)
  }
  for (class in required) {
    keys <- names(template[[class]])
    if (!identical(names(x$coefficients[[class]]), keys)) {
      end_abort(sprintf("%s requires exactly these coefficients for %s: %s.",
                        id, class, paste(keys, collapse = ", ")), id = id)
    }
  }
  new_blueprint(id, variant, x)
}

allometry_parameters <- function(bp, temperature, path) {
  if (bp$variant == "miele2019") {
    return(list(coefficients = miele_node_coefficients[[bp$id]], multiplier = 1))
  }
  recipe <- if (bp$variant == "binzer2016") binzer_allometry[[bp$id]] else bp$value
  multiplier <- 1
  if (!is.null(recipe$activation_energy)) {
    if (is.null(temperature)) {
      end_abort(sprintf("%s requires temperature.", bp$id), "end_missing_component",
                id = bp$id, missing = "temperature", path = path)
    }
    if (!is.finite(temperature) || temperature <= 0) {
      end_abort(sprintf("%s requires a positive temperature in kelvins.", bp$id), id = bp$id, path = path)
    }
    if (recipe$activation_energy != 0) {
      reference <- 293.15
      multiplier <- exp(recipe$activation_energy * ((reference - temperature) /
                                                     (8.617e-5 * reference * temperature)))
    }
    if (!is.finite(multiplier)) {
      end_abort(sprintf("Temperature scaling for %s produced a nonfinite multiplier.", bp$id),
                id = bp$id, path = path)
    }
  }
  list(coefficients = recipe$coefficients, multiplier = multiplier)
}

realise_node_allometry <- function(bp, mass, classes, path, temperature = NULL) {
  scaling <- allometry_parameters(bp, temperature, path)
  result <- stats::setNames(numeric(length(mass)), names(mass))
  for (class in names(scaling$coefficients)) {
    at <- classes == class
    values <- scaling$coefficients[[class]]
    result[at] <- scaling$multiplier * values[["a"]] * mass[at]^values[["b"]]
  }
  bad <- which(!is.finite(result) | result < 0)
  if (length(bad)) {
    end_abort(sprintf("Allometry for %s produced an invalid rate for %s.",
                      bp$id, names(mass)[bad[1L]]), id = bp$id, path = path)
  }
  result
}
