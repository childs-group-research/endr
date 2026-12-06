#' Assemble a specification with ecological defaults
#'
#' A bare food web acquires logistic producer growth, bioenergetic feeding,
#' metabolism and zero background mortality. Values are resolved at build time.
#' Nutrient inputs select nutrient-limited growth. When the growth law is
#' inferred, a mycorrhizal-specific child such as [fungal_hosts()] or
#' [nutrient_stocks()] selects [mycorrhizal_intake()]. A [temperature()] declaration
#' selects classic feeding and the Binzer rates for automatically supplied
#' growth, carrying capacity (for logistic growth), metabolism, attack and
#' handling. Explicit component recipes retain their supplied values.
#' A full non-trophic layer selects classic feeding and requires logistic
#' growth in a runnable model. Individual layer parameters can be inspected
#' independently of an active layer.
#'
#' @param ... Unnamed blueprints or bundles, as in [model_spec()].
#' @param without Character vector of exact component or family IDs from
#'   [component_catalog()]. Suppress their automatic providers throughout the
#'   specification, including later additions and replay with [model_recipe()].
#'   An explicit declaration, including a child embedded in a declared
#'   component, can supply an excluded ID. A missing requirement is reported
#'   when building the model.
#' @return An `end_spec` that can be extended with `+` or the native pipe.
#' @examples
#' m <- build_model(default_model(food_web(data.frame(consumer = "grazer", resource = "alga"))))
#' m$metabolism
#' partial <- default_model(food_web(list(grazer = "alga")), without = "mortality")
#' has_component(build_model(partial), "mortality")
#' build_model(partial + mortality(0.1))$mortality
#' @export
default_model <- function(..., without = character()) {
  if (!is.character(without) || !is.null(dim(without)) || anyNA(without) ||
      any(!nzchar(without))) {
    end_abort("Supply without as a character vector of exact component or family IDs.")
  }
  if (length(without)) {
    catalog <- component_catalog()
    unknown <- setdiff(without, c(catalog$id, catalog$family))
    if (length(unknown)) {
      end_abort(paste("Unknown component or family ID in without:", paste(unknown, collapse = ", ")),
                id = unknown)
    }
  }
  spec <- model_spec(...)
  spec$policy <- "default"
  spec$without <- unique(unname(without))
  spec
}

is_excluded_component <- function(id, without) {
  id %in% without || component_family(id) %in% without
}

ordinary_growth_children <- c("growth_rate", "carrying_capacity", "producers_competition")
ordinary_feeding_children <- c("efficiency", "maximum_consumption", "hill_exponent",
                               "consumers_preferences", "intraspecific_interference",
                               "half_saturation_density")

nutrient_vector_ids <- c("nutrient_turnover", "nutrient_supply")
nutrient_matrix_ids <- c("nutrient_concentration", "nutrient_half_saturation")
nutrient_data_ids <- c(nutrient_vector_ids, nutrient_matrix_ids)
myco_rate_ids <- c("host_supply", "fungal_growth", "fungal_loss", "fungal_yield")
myco_ids <- c("fungal_hosts", "nutrient_stocks", "root_access", "fungal_access",
              "required_nutrients", myco_rate_ids, "host_selectivity")

layer_names <- c("competition", "facilitation", "interference", "refuge")
layer_ids <- paste0(layer_names, "_layer")
layer_fields <- function(layer) {
  c("topology", "intensity", if (layer != "interference") "functional_form")
}
layer_children <- stats::setNames(lapply(layer_names, function(layer) {
  paste(layer, layer_fields(layer), sep = "_")
}), layer_ids)
layer_child_ids <- unname(unlist(layer_children))

law_families <- c(logistic_growth = "producer_growth", nutrient_intake = "producer_growth",
                  mycorrhizal_intake = "producer_growth",
                  bioenergetic_response = "functional_response",
                  classic_response = "functional_response", linear_response = "functional_response")

consumer_rate_ids <- c("maximum_consumption", "half_saturation_density",
                       "intraspecific_interference", "consumption_rate")

component_slots <- function(ids) {
  family <- ids
  grouped <- ids %in% names(law_families)
  family[grouped] <- unname(law_families[ids[grouped]])
  family
}

component_families <- function(ids) {
  unique(c(ids, component_family(ids)))
}

# Layers share a family, while each occupies a separate slot in a model.
component_family <- function(ids) {
  family <- component_slots(ids)
  family[ids %in% layer_ids] <- "nontrophic_layer"
  family
}

ecology_properties <- function(properties, parameters, competition_mask) {
  group <- function(...) structure(list(...), class = "end_property_group")
  nutrient_ids <- intersect(nutrient_data_ids, names(parameters))
  for (id in nutrient_ids) {
    properties$nutrients[[sub("^nutrient_", "", id)]] <- parameters[[id]]
  }
  direct <- setdiff(names(parameters), c("consumers_preferences", "producers_competition", nutrient_ids))
  properties[direct] <- parameters[direct]
  if ("consumers_preferences" %in% names(parameters)) {
    properties$consumers <- group(preferences = parameters$consumers_preferences)
  }
  if ("producers_competition" %in% names(parameters)) {
    competition <- parameters$producers_competition
    properties$producers <- group(competition = group(matrix = competition,
                                                       mask = competition_mask))
  }
  properties
}
