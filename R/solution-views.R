#' Inspect the realised model and its saved observations
#'
#' @param x A solution from [simulate_model()].
#' @param row.names Optional row names for the long data frame.
#' @param optional Standard argument to [as.data.frame()].
#' @param ... Additional graphical arguments for [graphics::matplot()].
#' @param type,xlab,ylab,col,lty,lwd Plot type, axis labels, colours, line
#'   types and widths. The default line plot labels species in model order.
#' @return `get_model()` returns the built model used for this run,
#'   including its realised random topologies. `as.data.frame()` returns one
#'   row per saved time and integrated state, with the columns `time`,
#'   `compartment`, `name` and `value`. Rows at each time follow
#'   [state_index()] order. Printing reports the simulated interval and
#'   solver. Plotting shows species biomass through time. Both methods return
#'   the solution invisibly.
#' @examples
#' model <- default_model(food_web(list(grazer = "alga")))
#' run <- simulate_model(model, initial = c(alga = 1, grazer = 0.2), times = 0:3)
#' get_model(run)$species$names
#' head(as.data.frame(run))
#' plot(run)
#' @name solution_views
NULL

#' @rdname solution_views
#' @export
get_model <- function(x) {
  if (missing(x) || !inherits(x, "end_solution")) end_abort("Supply a solution from simulate_model().")
  x[["model"]]
}

#' @rdname solution_views
#' @export
as.data.frame.end_solution <- function(x, row.names = NULL, optional = FALSE, ...) {
  index <- state_index(x)
  values <- cbind(biomass_matrix(x), nutrient_matrix(x), fungal_matrix(x))
  data.frame(time = rep(x$time, each = nrow(index)),
             compartment = rep(index$compartment, times = length(x$time)),
             name = rep(index$name, times = length(x$time)),
             value = as.double(t(values)), row.names = row.names, stringsAsFactors = FALSE)
}

#' @rdname solution_views
#' @export
print.end_solution <- function(x, ...) {
  times <- x$time
  cat(sprintf("endr solution (%s)\n", x$status))
  cat(sprintf("Time %s to %s, %d saved observations\n", format(times[1L]),
              format(times[length(times)]), length(times)))
  cat(sprintf("Species: %d, nutrients: %d\n", ncol(biomass_matrix(x)), ncol(nutrient_matrix(x))))
  cat(sprintf("Solver: %s (%s)\n", x$solver$engine, x$solver$method))
  invisible(x)
}

#' @rdname solution_views
#' @export
plot.end_solution <- function(x, ..., type = "l", xlab = "Time", ylab = "Biomass",
                              col = seq_len(ncol(biomass_matrix(x))), lty = 1, lwd = 1) {
  biomass <- biomass_matrix(x)
  graphics::matplot(x$time, biomass, type = type, xlab = xlab, ylab = ylab,
                    col = col, lty = lty, lwd = lwd, ...)
  if (ncol(biomass) > 1L && identical(type, "l")) {
    graphics::legend("topright", legend = colnames(biomass), col = col, lty = lty, lwd = lwd, bty = "n")
  }
  invisible(x)
}
