#' Configure species extinction thresholds
#'
#' Species at or below their threshold at the initial time are set to zero.
#' During integration each live species is removed at its first downward
#' crossing of that threshold. Removed species stay at zero. Nutrient states
#' remain dynamic throughout a run.
#'
#' @param threshold A finite nonnegative threshold in biomass units. Use an
#'   unnamed scalar for a common threshold, an unnamed vector in species
#'   order, or a named vector covering every species once.
#' @param verbose Whether to report each extinction time during integration.
#' @return An `end_extinction_control` for [simulate_model()].
#' @examples
#' extinction_control(c(grazer = 0.001, alga = 0))
#' @export
extinction_control <- function(threshold = 1e-12, verbose = FALSE) {
  if (!is.numeric(threshold) || is.object(threshold) || !is.null(dim(threshold)) ||
      !length(threshold) || any(!is.finite(threshold)) || any(threshold < 0)) {
    end_abort("Supply finite nonnegative species extinction thresholds.")
  }
  labels <- names(threshold)
  if (!is.null(labels) && (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))) {
    end_abort("Named extinction thresholds need unique, nonempty species labels.")
  }
  if (!is.logical(verbose) || length(verbose) != 1L || !is.null(dim(verbose)) || is.na(verbose)) {
    end_abort("verbose must be TRUE or FALSE.")
  }
  structure(list(threshold = stats::setNames(as.double(threshold), labels), verbose = verbose),
            class = "end_extinction_control")
}

#' Extract species extinctions through a given date
#'
#' @param x A solution from [simulate_model()].
#' @param date An optional finite time within the simulated interval. Include
#'   species removed at or before this time. The default returns the full log.
#' @return A data frame sorted by time, then original species index. Columns are
#'   `index` (one-based integer), `species` (label), `time` and `cause`
#'   (`"initial"` or `"threshold"`). A run with no removals has zero rows.
#' @examples
#' model <- default_model(species("alga"), food_web(matrix(0, 1, 1)),
#'                        growth_rate(0), metabolism(0), mortality(1))
#' run <- simulate_model(model, 1, 0:2, extinction = extinction_control(0.5))
#' extinctions(run)
#' @export
extinctions <- function(x, date = NULL) {
  if (missing(x) || !inherits(x, "end_solution")) end_abort("Supply a solution from simulate_model().")
  records <- x[["extinctions"]]
  if (is.null(records)) {
    # A solution saved before extinction recording has no event history.
    records <- extinction_log(character(), numeric(), character())
  }
  if (is.null(date)) return(records)
  times <- x[["time"]]
  if (!is.numeric(date) || is.object(date) || !is.null(dim(date)) || length(date) != 1L ||
      !is.finite(date) || date < times[1L] || date > times[length(times)]) {
    end_abort("Supply one finite date within the simulated interval.")
  }
  records[records$time <= date, , drop = FALSE]
}

extinction_log <- function(labels, dates, causes) {
  indices <- which(!is.na(dates))
  indices <- indices[order(dates[indices], indices)]
  data.frame(index = indices, species = labels[indices], time = dates[indices],
             cause = causes[indices], row.names = NULL, stringsAsFactors = FALSE)
}

integrate_extinctions <- function(plan, state, times, solver, control) {
  species <- plan$labels
  threshold <- NULL
  if (!is.null(control)) {
    control <- extinction_control(control$threshold, control$verbose)
    threshold <- align_initial_state(control$threshold, species, "species thresholds")
  }
  initial_threshold <- if (is.null(threshold)) 0 else threshold
  live <- state[seq_along(species)] > initial_threshold
  dates <- rep(NA_real_, length(species))
  causes <- rep(NA_character_, length(species))
  record <- function(indices, time, cause) {
    dates[indices] <<- time
    causes[indices] <<- cause
    if (isTRUE(control$verbose)) {
      message(sprintf("Extinction at time %s (%s): %s", format(time, digits = 12L), cause,
                      paste(species[indices], collapse = ", ")))
    }
  }
  current <- times[1L]
  removed <- which(!live)
  if (length(removed)) {
    state[removed] <- 0
    record(removed, current, "initial")
  }
  states <- matrix(NA_real_, nrow = length(times), ncol = length(state),
                   dimnames = list(NULL, names(state)))
  states[1L, ] <- state
  next_row <- 2L
  while (next_row <= length(times)) {
    requested <- c(current, times[seq.int(next_row, length(times))])
    segment <- solve_segment(plan, state, requested, solver, live, threshold)
    last <- length(segment$time)
    reached <- segment$time[last]
    removed <- segment$extinct
    if (reached <= current || (!length(removed) && reached < times[length(times)])) {
      reason <- "The solver stopped without advancing to a new extinction or the end of the run."
      end_abort(reason, "end_solver_error", engine = solver$engine, method = solver$method,
                last_time = current, backend_message = reason)
    }
    if (length(removed)) {
      live[removed] <- FALSE
      segment$states[last, removed] <- 0
      record(removed, reached, "threshold")
    }
    # Save only requested observations, after applying a removal at the same
    # time. An intervening root supplies a restart state without adding a row.
    rows <- match(segment$time, times)
    save <- !is.na(rows)
    states[rows[save], ] <- segment$states[save, , drop = FALSE]
    current <- reached
    state <- stats::setNames(as.numeric(segment$states[last, ]), colnames(states))
    next_row <- findInterval(current, times) + 1L
  }
  list(states = states, log = extinction_log(species, dates, causes))
}
