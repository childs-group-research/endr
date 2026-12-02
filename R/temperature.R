#' Set the environmental temperature
#'
#' Temperature is a single value shared by all species. Under [default_model()],
#' supplying a temperature selects classic feeding and the Binzer 2016
#' temperature-dependent rates for components supplied by the default policy.
#' An explicitly supplied growth or feeding law retains its own child recipes.
#'
#' @param ... `kelvin` is a finite nonnegative number, defaulting to 293.15 K.
#'   Temperature-dependent allometry requires positive kelvin. In a pipe, a
#'   model specification may precede the value.
#' @return A temperature blueprint or the updated specification in a pipe.
#' @examples
#' web <- food_web(list(grazer = "alga"))
#' m <- build_model(default_model(web) |> temperature(298.15))
#' m$temperature
#' m$attack_rate["grazer", "alga"]
#' @export
temperature <- function(...) {
  component_call(function(kelvin = 293.15) {
    rate_recipe("temperature", kelvin, scalar = TRUE)
  }, list(...))
}
