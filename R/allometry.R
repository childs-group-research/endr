#' Specify body-mass scaling for a biological rate
#'
#' For a species of mass `M`, the node rate is `a * M^b` using the
#' coefficients for that species' metabolic class. Supply `producer` for
#' [growth_rate()], both consumer classes for [maximum_consumption()], and
#' all three classes for [metabolism()] or [mortality()]. Supply the complete
#' template even when a class is absent from the food web. Species outside
#' the target roles receive a rate of zero.
#'
#' @param ... In order, `producer`, `invertebrate`, `ectotherm`, and
#'   `activation_energy`, all defaulting to `NULL`. Each populated class is
#'   a named, finite numeric vector. Node formulas require `a` (prefactor)
#'   and `b` (mass exponent). The helper can also record `c` (resource mass
#'   exponent for edge formulas) and a finite activation energy in eV.
#'   The four available node formulas accept temperature-independent
#'   coefficients, with activation energy omitted or `NULL`.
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
  if (!is.null(activation_energy) &&
      (!is.numeric(activation_energy) || !is.null(attributes(activation_energy)) ||
       length(activation_energy) != 1L || !is.finite(activation_energy))) {
    end_abort("Activation energy must be one finite numeric value in eV.")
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

# The nonempty entries in each Miele template also specify the classes and
# coefficient names that the corresponding custom node rate must supply.
miele_node_coefficients <- list(
  growth_rate = list(producer = c(a = 1, b = -0.25)),
  mortality = list(producer = c(a = 0.0138, b = -0.25),
                   invertebrate = c(a = 0.0314, b = -0.25), ectotherm = c(a = 0.0314, b = -0.25)),
  metabolism = list(producer = c(a = 0, b = 0),
                    invertebrate = c(a = 0.314, b = -0.25), ectotherm = c(a = 0.88, b = -0.25)),
  maximum_consumption = list(invertebrate = c(a = 8, b = 0), ectotherm = c(a = 4, b = 0))
)

node_allometry_recipe <- function(id, x) {
  if (!is.null(x$activation_energy)) {
    end_abort(sprintf("Temperature-dependent allometry is unavailable for %s.", id), id = id)
  }
  required <- names(miele_node_coefficients[[id]])
  if (!length(required)) end_abort(sprintf("%s does not accept node allometry.", id), id = id)
  if (!setequal(names(x$coefficients), required)) {
    end_abort(sprintf("%s requires coefficients for exactly these classes: %s.",
                      id, paste(required, collapse = ", ")), id = id)
  }
  for (class in required) {
    if (!identical(names(x$coefficients[[class]]), c("a", "b"))) {
      end_abort(sprintf("%s requires exactly a and b for %s.", id, class), id = id)
    }
  }
  new_blueprint(id, "allometry", x)
}

realise_node_allometry <- function(bp, mass, classes, path) {
  coefficients <- if (bp$variant == "miele2019") miele_node_coefficients[[bp$id]] else
    bp$value$coefficients
  result <- stats::setNames(numeric(length(mass)), names(mass))
  for (class in names(coefficients)) {
    at <- classes == class
    values <- coefficients[[class]]
    result[at] <- values[["a"]] * mass[at]^values[["b"]]
  }
  bad <- which(!is.finite(result) | result < 0)
  if (length(bad)) {
    end_abort(sprintf("Allometry for %s produced an invalid rate for %s.",
                      bp$id, names(mass)[bad[1L]]), id = bp$id, path = path)
  }
  result
}
