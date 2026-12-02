#' Specify classic feeding with attack rates and handling times
#'
#' A consumer divides its time among searching and handling its resources.
#' Each feeding link removes biomass from its resource. The consumer gains
#' the removed biomass multiplied by the link's assimilation efficiency.
#' Consumer body masses must be positive for simulation.
#'
#' @param ... The child components in constructor order are `body_mass = NULL`,
#'   `efficiency = "miele2019"`, `hill_exponent = 2`,
#'   `consumers_preferences = "homogeneous"`, `intraspecific_interference = 0`,
#'   `handling_time = "miele2019"`, and `attack_rate = "miele2019"`.
#'   Each field accepts its corresponding blueprint or raw constructor input.
#'   A `NULL` field leaves that component for another provider. A default
#'   model can provide the body mass. An unnamed leading model specification
#'   appends the classic response to that specification.
#' @return A classic-response blueprint or an updated model specification.
#' @examples
#' m <- build_model(default_model(food_web(list(grazer = "alga")), classic_response()))
#' m$attack_rate["grazer", "alga"]
#' @seealso [attack_rate()], [handling_time()], [body_mass()]
#' @export
classic_response <- function(...) {
  component_call(classic_recipe, list(...))
}

classic_recipe <- function(body_mass = NULL, efficiency = "miele2019", hill_exponent = 2,
                           consumers_preferences = "homogeneous", intraspecific_interference = 0,
                           handling_time = "miele2019", attack_rate = "miele2019") {
  composite_recipe("classic_response", body_mass = body_mass, efficiency = efficiency,
                   hill_exponent = hill_exponent, consumers_preferences = consumers_preferences,
                   intraspecific_interference = intraspecific_interference,
                   handling_time = handling_time, attack_rate = attack_rate)
}

#' Specify attack rates and handling times on feeding links
#'
#' The Miele attack rate from consumer `i` to resource `j` is
#' `50 * M[i]^0.45`, with an additional factor of `M[j]^0.15` when the
#' resource is itself a consumer. The Miele handling time on that link is
#' `0.3 * M[i]^(-0.48) * M[j]^(-0.66)`. Both use the food web and species
#' body masses. The Binzer preset and custom temperature-dependent
#' [allometry()] use the consumer's class for the prefactor and body-mass
#' exponent, and the resource's class for the resource-mass exponent.
#' All realised coefficients must be finite and nonnegative.
#'
#' @param ... The argument `x` takes a nonnegative scalar shared by all
#'   feeding links, a square matrix with consumer rows and resource columns,
#'   an edge table with `consumer`, `resource` and `value`, a preset
#'   (`"miele2019"` or `"binzer2016"`), or an [allometry()] with an
#'   activation energy. A matrix or table can supply the food web. Matrix
#'   nonzeros and all recorded table pairs identify links. A leading unnamed
#'   model specification appends the new blueprint.
#' @return A feeding-coefficient blueprint or an updated model specification.
#' @seealso [classic_response()]
#' @name classic_coefficients
NULL

#' @rdname classic_coefficients
#' @export
attack_rate <- function(...) {
  component_call(function(x) trophic_weight_recipe("attack_rate", x, c("miele2019", "binzer2016")), list(...))
}

#' @rdname classic_coefficients
#' @export
handling_time <- function(...) {
  component_call(function(x) trophic_weight_recipe("handling_time", x, c("miele2019", "binzer2016")), list(...))
}

realise_classic_coefficient <- function(bp, adjacency, mass, path, classes = NULL, temperature = NULL) {
  if (is.null(adjacency)) {
    end_abort(sprintf("%s requires a food web.", bp$id), "end_missing_component",
              id = bp$id, missing = "food_web", path = path)
  }
  if (bp$variant == "scalar") return(adjacency * bp$value)
  if (bp$variant %in% c("matrix", "edges")) return(realise_trophic_weights(bp, adjacency, path))
  if (is.null(mass)) {
    end_abort(sprintf("%s requires body mass for %s.", bp$id, bp$variant),
              "end_missing_component", id = bp$id, missing = "body_mass", path = path)
  }
  links <- Matrix::summary(adjacency)
  if (bp$variant %in% c("binzer2016", "temperature_allometry")) {
    if (is.null(classes)) {
      end_abort(sprintf("%s requires metabolic class.", bp$id),
                "end_missing_component", id = bp$id, missing = "metabolic_class", path = path)
    }
    scaling <- allometry_parameters(bp, temperature, path)
    coefficients <- do.call(rbind, scaling$coefficients)
    consumer <- classes[links$i]
    resource <- classes[links$j]
    weights <- scaling$multiplier * coefficients[consumer, "a"] *
      mass[links$i]^coefficients[consumer, "b"] * mass[links$j]^coefficients[resource, "c"]
  } else if (bp$id == "attack_rate") {
    mobile_resource <- Matrix::rowSums(adjacency)[links$j] > 0
    weights <- 50 * mass[links$i]^0.45 * ifelse(mobile_resource, mass[links$j]^0.15, 1)
  } else {
    weights <- 0.3 * mass[links$i]^(-0.48) * mass[links$j]^(-0.66)
  }
  bad <- which(!is.finite(weights) | weights < 0)
  if (length(bad)) {
    k <- bad[1L]
    end_abort(sprintf("%s is invalid for consumer %s and resource %s.", bp$id,
                      rownames(adjacency)[links$i[k]], colnames(adjacency)[links$j[k]]),
              id = bp$id, path = path)
  }
  Matrix::sparseMatrix(i = links$i, j = links$j, x = as.double(weights),
                       dims = dim(adjacency), dimnames = dimnames(adjacency))
}
