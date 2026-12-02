#' Specify production, feeding and loss parameters
#'
#' Node rates accept a nonnegative scalar or a species vector. A scalar fills
#' the eligible species. All-species rates require a complete named or
#' positional vector. For a role-specific rate, use a named subset of eligible
#' species, or a full species vector with zeros outside that role. Growth and carrying
#' capacity apply to producers. Consumption rate, maximum consumption,
#' half-saturation density and intraspecific interference apply to consumers.
#' Metabolism and mortality apply to all species. Growth, metabolism, mortality, maximum consumption and
#' efficiency also accept the preset `"miele2019"`. Use [allometry()] to set
#' class-specific growth, metabolism, mortality or maximum consumption rates.
#'
#' The Hill exponent is a nonnegative scalar. Scalar preferences and efficiency
#' fill feeding links. Efficiency must be between 0 and 1, inclusive. The `"homogeneous"`
#' preference gives equal weight to each resource of a consumer. Weights can
#' also be a square numeric matrix (consumer rows, resource columns), or a
#' table with `consumer`, `resource` and `value`. A matrix implies links at
#' its nonzero entries. Every table row implies a link, including a row with
#' value zero. Fully labelled matrix axes are aligned to the species order.
#' Producer competition operates on producer pairs. Supply a scalar, a
#' species-by-species matrix, or a table with `producer`, `competitor` and
#' `value`. The row species experiences the effect of the column species.
#' A table row of weight zero remains in `producers$competition$mask`.
#' With a matrix or a diagonal/off-diagonal pattern, only nonzero weights
#' enter the mask. Use `diagonal` for self-competition and `off_diagonal`
#' for competition between producers.
#'
#' @param ... Component arguments. The ordinary data argument is `x`.
#'   `consumers_preferences()` defaults to `x = "homogeneous"`.
#'   `producers_competition()` accepts either `x` or pattern arguments
#'   `diagonal` and `off_diagonal`. For the Miele efficiency preset,
#'   `herbivorous` and `carnivorous` default to 0.45 and 0.85.
#'   All constructors accept a leading unnamed model specification.
#' @return A component blueprint, or the updated specification in a pipe.
#' @name feeding_parameters
NULL

#' @rdname feeding_parameters
#' @export
growth_rate <- function(...) {
  component_call(function(x) rate_recipe("growth_rate", x, "miele2019"), list(...))
}

#' @rdname feeding_parameters
#' @export
carrying_capacity <- function(...) {
  component_call(function(x) rate_recipe("carrying_capacity", x), list(...))
}

#' @rdname feeding_parameters
#' @export
metabolism <- function(...) {
  component_call(function(x) rate_recipe("metabolism", x, "miele2019"), list(...))
}

#' @rdname feeding_parameters
#' @export
mortality <- function(...) {
  component_call(function(x) rate_recipe("mortality", x, "miele2019"), list(...))
}

#' @rdname feeding_parameters
#' @export
maximum_consumption <- function(...) {
  component_call(function(x) rate_recipe("maximum_consumption", x, "miele2019"), list(...))
}

#' @rdname feeding_parameters
#' @export
consumption_rate <- function(...) {
  component_call(function(x) rate_recipe("consumption_rate", x), list(...))
}

#' @rdname feeding_parameters
#' @export
half_saturation_density <- function(...) {
  component_call(function(x) rate_recipe("half_saturation_density", x), list(...))
}

#' @rdname feeding_parameters
#' @export
intraspecific_interference <- function(...) {
  component_call(function(x) rate_recipe("intraspecific_interference", x), list(...))
}

#' @rdname feeding_parameters
#' @export
hill_exponent <- function(...) {
  component_call(function(x) rate_recipe("hill_exponent", x, scalar = TRUE), list(...))
}

#' @rdname feeding_parameters
#' @export
consumers_preferences <- function(...) {
  component_call(function(x = "homogeneous") {
    trophic_weight_recipe("consumers_preferences", x, "homogeneous")
  }, list(...))
}

#' @rdname feeding_parameters
#' @export
efficiency <- function(...) {
  component_call(efficiency_recipe, list(...))
}

efficiency_recipe <- function(x, herbivorous = 0.45, carnivorous = 0.85) {
  recipe <- trophic_weight_recipe("efficiency", x, "miele2019", upper = 1)
  if (!missing(herbivorous) || !missing(carnivorous)) {
    if (recipe$variant != "miele2019") {
      end_abort("Herbivorous and carnivorous efficiencies require the Miele preset.", id = "efficiency")
    }
    herbivorous <- rate_recipe("efficiency", herbivorous, scalar = TRUE, upper = 1)$value
    carnivorous <- rate_recipe("efficiency", carnivorous, scalar = TRUE, upper = 1)$value
    if (herbivorous != 0.45 || carnivorous != 0.85) {
      attr(recipe$value, "herbivorous") <- herbivorous
      attr(recipe$value, "carnivorous") <- carnivorous
    }
  }
  recipe
}

#' @rdname feeding_parameters
#' @export
producers_competition <- function(...) {
  component_call(competition_recipe, list(...))
}

competition_recipe <- function(x = NULL, diagonal = NULL, off_diagonal = NULL) {
  id <- "producers_competition"
  if (is.null(diagonal) && is.null(off_diagonal)) {
    return(species_weight_recipe(id, x, c("producer", "competitor")))
  }
  if (!is.null(x)) end_abort("Supply either competition data or a diagonal pattern.", id = id)
  if (is.null(diagonal)) diagonal <- 1
  if (is.null(off_diagonal)) off_diagonal <- 0
  values <- list(diagonal = rate_recipe(id, diagonal, scalar = TRUE)$value,
                 off_diagonal = rate_recipe(id, off_diagonal, scalar = TRUE)$value)
  new_blueprint(id, "diagonal", values)
}

rate_recipe <- function(id, x, presets = character(), scalar = FALSE, upper = Inf) {
  if (inherits(x, "end_allometry")) return(node_allometry_recipe(id, x))
  if (identical(x, "binzer2016") && id %in% c("growth_rate", "metabolism", "carrying_capacity")) {
    end_abort(sprintf("The temperature-dependent Binzer preset is unavailable for %s.", id), id = id)
  }
  if (is.character(x) && length(x) == 1L && is.null(attributes(x)) && x %in% presets) {
    return(new_blueprint(id, x, x))
  }
  if (!is.numeric(x) || is.object(x) || !is.null(dim(x)) ||
      any(!is.finite(x)) || any(x < 0 | x > upper)) {
    end_abort(sprintf("Supply finite nonnegative values in the allowed range for %s.", id), id = id)
  }
  labels <- names(x)
  if (scalar && (length(x) != 1L || !is.null(labels))) {
    end_abort(sprintf("%s requires one unnamed numeric value.", id), id = id)
  }
  if (!is.null(labels) && (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))) {
    end_abort(sprintf("Supply unique, nonmissing species labels for %s.", id), id = id)
  }
  value <- as.double(x)
  names(value) <- labels
  variant <- if (!is.null(labels)) "map" else if (length(x) == 1L) "scalar" else "vector"
  new_blueprint(id, variant, value)
}

#' Specify logistic growth and bioenergetic feeding
#'
#' The logistic law uses a growth rate, carrying capacity and competition
#' coefficients. Bioenergetic feeding scales intake by metabolic rate and
#' maximum consumption and accounts for resource preferences and assimilation.
#'
#' @param ... Child components, supplied as blueprints or as inputs to their
#'   constructors. Logistic growth takes `growth_rate`, `carrying_capacity`
#'   and `producers_competition`. Bioenergetic response takes `efficiency`,
#'   `maximum_consumption`, `hill_exponent`, `consumers_preferences`,
#'   `intraspecific_interference` and `half_saturation_density`, in that order.
#'   Omitted fields embed ordinary default recipes. An explicit `NULL` leaves
#'   that child for a separate declaration. A leading unnamed specification
#'   appends the blueprint.
#' @return A composite blueprint, or an updated specification.
#' @seealso [feeding_parameters]
#' @name trophic_laws
NULL

#' @rdname trophic_laws
#' @export
logistic_growth <- function(...) {
  component_call(logistic_recipe, list(...))
}

logistic_recipe <- function(growth_rate = "miele2019", carrying_capacity = 1,
                            producers_competition = list(diagonal = 1)) {
  composite_recipe("logistic_growth", growth_rate = growth_rate,
                   carrying_capacity = carrying_capacity,
                   producers_competition = producers_competition)
}

#' @rdname trophic_laws
#' @export
bioenergetic_response <- function(...) {
  component_call(bioenergetic_recipe, list(...))
}

bioenergetic_recipe <- function(efficiency = "miele2019", maximum_consumption = "miele2019",
                               hill_exponent = 2, consumers_preferences = "homogeneous",
                               intraspecific_interference = 0, half_saturation_density = 0.5) {
  composite_recipe("bioenergetic_response", efficiency = efficiency,
                   maximum_consumption = maximum_consumption, hill_exponent = hill_exponent,
                   consumers_preferences = consumers_preferences,
                   intraspecific_interference = intraspecific_interference,
                   half_saturation_density = half_saturation_density)
}

composite_recipe <- function(id, ...) {
  children <- list(...)
  for (field in names(children)) {
    child <- children[[field]]
    if (is.null(child)) next
    if (inherits(child, "end_blueprint")) {
      if (child$id != field) end_abort(sprintf("Expected %s in %s.", field, id), id = id)
      next
    }
    constructor <- get(field, envir = environment(composite_recipe), inherits = FALSE)
    if (field == "producers_competition" && is.list(child) && !is.data.frame(child)) {
      if (!length(child) || is.null(names(child)) ||
          any(!names(child) %in% c("diagonal", "off_diagonal"))) {
        end_abort("Supply named diagonal or off_diagonal competition coefficients.", id = id)
      }
      children[[field]] <- do.call(constructor, child, quote = TRUE)
    } else {
      children[[field]] <- constructor(child)
    }
  }
  new_blueprint(id, "composite", children)
}
