#' Assemble a specification with ecological defaults
#'
#' A bare food web acquires logistic producer growth, bioenergetic feeding,
#' metabolism and zero background mortality. Values are resolved at build time.
#'
#' @param ... Unnamed blueprints or bundles, as in [model_spec()].
#' @return An `end_spec` that can be extended with `+` or the native pipe.
#' @examples
#' m <- build_model(default_model(food_web(data.frame(consumer = "grazer", resource = "alga"))))
#' m$metabolism
#' @export
default_model <- function(...) {
  spec <- model_spec(...)
  spec$policy <- "default"
  spec
}

ordinary_growth_children <- c("growth_rate", "carrying_capacity", "producers_competition")
ordinary_feeding_children <- c("efficiency", "maximum_consumption", "hill_exponent",
                               "consumers_preferences", "intraspecific_interference",
                               "half_saturation_density")

bare_default_paths <- function() {
  parent_paths <- function(parent, children) {
    stats::setNames(as.list(paste0("default.", parent, ".", children)), children)
  }
  list_paths <- c(list(logistic_growth = "default.logistic_growth",
                       bioenergetic_response = "default.bioenergetic_response",
                       metabolism = "default.metabolism", mortality = "default.mortality",
                       body_mass = "hook.body_mass", metabolic_class = "hook.metabolic_class"),
                  parent_paths("logistic_growth", ordinary_growth_children),
                  parent_paths("bioenergetic_response", ordinary_feeding_children))
  list_paths
}

component_families <- function(ids) {
  families <- c(logistic_growth = "producer_growth", bioenergetic_response = "functional_response")
  unique(c(ids, unname(families[intersect(ids, names(families))])))
}

ecology_properties <- function(properties, parameters) {
  group <- function(...) structure(list(...), class = "end_property_group")
  direct <- setdiff(names(parameters), c("consumers_preferences", "producers_competition"))
  properties[direct] <- parameters[direct]
  if ("consumers_preferences" %in% names(parameters)) {
    properties$consumers <- group(preferences = parameters$consumers_preferences)
  }
  if ("producers_competition" %in% names(parameters)) {
    competition <- parameters$producers_competition
    properties$producers <- group(competition = group(matrix = competition,
                                                       mask = competition != 0))
  }
  properties
}
