#' Stop a simulation when rates remain small
#'
#' The simulation checks food-web species, nutrient and fungal derivatives at each requested
#' observation after the initial time. Every state must satisfy
#' `abs(rate) <= atol + rtol * abs(state)`. An extinction or intervention
#' resets the count. Counting can begin at the observation of the last
#' scheduled intervention, after the updates take effect.
#'
#' @param atol Nonnegative absolute tolerance in abundance per unit time.
#' @param rtol Nonnegative relative tolerance in inverse time units. At least
#'   one of the two tolerances must be positive.
#' @param consecutive Positive whole number of successive qualifying
#'   observations required to stop.
#' @return Controls for the `steady_state` argument of [simulate_model()].
#'   A qualifying run ends at the observation that completes the count and
#'   reports status `"steady_state"`.
#' @examples
#' model <- default_model(species("kelp"), food_web(matrix(0, 1, 1)))
#' run <- simulate_model(model, 1, 0:10, steady_state = steady_state_control())
#' run$time
#' @export
steady_state_control <- function(atol = 1e-8, rtol = 1e-6, consecutive = 3L) {
  scalar <- function(x) {
    is.numeric(x) && !is.object(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
  }
  if (!scalar(atol) || !scalar(rtol) || atol < 0 || rtol < 0 || (atol == 0 && rtol == 0)) {
    end_abort("Supply finite nonnegative steady-state tolerances with at least one positive value.")
  }
  if (!scalar(consecutive) || consecutive < 1 || consecutive != trunc(consecutive) ||
      consecutive > .Machine$integer.max) {
    end_abort("Supply a positive whole number of consecutive observations in the R integer range.")
  }
  structure(list(atol = as.double(atol), rtol = as.double(rtol), consecutive = as.integer(consecutive)),
            class = "end_steady_state_control")
}
