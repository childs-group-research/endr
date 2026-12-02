#' Specify linear feeding
#'
#' For each feeding link, multiply the consumer's biomass and consumption
#' rate by its preference for the resource and the resource's biomass. This
#' is the biomass removed from the resource per unit time. The consumer gains
#' the fraction specified by the link's assimilation efficiency.
#'
#' @param ... In order, `consumption_rate` (default 1), `consumers_preferences`
#'   (default `"homogeneous"`) and `efficiency`. Each field accepts its
#'   component blueprint or an input to the corresponding constructor.
#'   The model can be built and inspected with efficiency omitted. To
#'   simulate it, supply assimilation efficiency here or as a separate
#'   component. A `NULL` field takes its value from a separate declaration.
#'   An unnamed leading specification appends the response to that specification.
#' @return A linear-response blueprint or an updated model specification.
#' @examples
#' web <- food_web(list(grazer = "alga"))
#' feeding <- linear_response(consumption_rate = 2, consumers_preferences = 1,
#'                            efficiency = 0.5)
#' model <- build_model(default_model(web, feeding))
#' model$consumption_rate
#' @seealso [feeding_parameters], [classic_response()], [bioenergetic_response()]
#' @export
linear_response <- function(...) {
  component_call(linear_recipe, list(...))
}

linear_recipe <- function(consumption_rate = 1, consumers_preferences = "homogeneous",
                          efficiency = NULL) {
  composite_recipe("linear_response", consumption_rate = consumption_rate,
                   consumers_preferences = consumers_preferences, efficiency = efficiency)
}
