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
#'   (`"initial"`, `"threshold"` or `"intervention"`). A run with no
#'   removals has zero rows.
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

integrate_states <- function(model, state, times, solver, control, steady_state, events,
                             native = model[["plan"]]$cache$pointer) {
  calls <- c(rhs = 0, root = 0)
  plan <- model[["plan"]]
  species <- plan$labels
  positions <- seq_along(species)
  schedule <- prepare_state_events(events, times)
  next_event <- 1L
  threshold <- NULL
  if (!is.null(control)) {
    control <- extinction_control(control$threshold, control$verbose)
    threshold <- align_initial_state(control$threshold, species, "species thresholds")
  }
  removal_limit <- if (is.null(threshold)) 0 else threshold
  live <- rep(TRUE, length(species))
  dates <- rep(NA_real_, length(species))
  causes <- rep(NA_character_, length(species))
  remove_species <- function(indices, cause) {
    state[indices] <<- 0
    live[indices] <<- FALSE
    dates[indices] <<- current
    causes[indices] <<- cause
  }
  current <- times[1L]
  end <- times[length(times)]
  removed <- which(state[positions] <= removal_limit)
  cause <- "initial"
  status <- "completed"
  consecutive <- 0L
  next_row <- 1L
  states <- matrix(NA_real_, nrow = length(times), ncol = length(state),
                   dimnames = list(NULL, names(state)))

  repeat {
    # The state brought to this boundary is continuous. All removals and
    # callbacks here precede an observation at this exact date.
    if (length(removed)) {
      remove_species(removed, cause)
      consecutive <- 0L
    }
    while (next_event <= nrow(schedule) && schedule$time[next_event] == current) {
      consecutive <- 0L
      event <- events[[schedule$event[next_event]]]
      state <- apply_state_event(event, current, state, model)
      biomass <- state[positions]
      revived <- which(!live & biomass > 0)
      if (length(revived)) {
        end_abort(sprintf("An intervention at time %s cannot revive extinct species %s.",
                          current, paste(species[revived], collapse = ", ")),
                  time = current, species = species[revived])
      }
      removals <- which(live & biomass <= removal_limit)
      if (length(removals)) remove_species(removals, "intervention")
      next_event <- next_event + 1L
    }
    if (isTRUE(control$verbose)) {
      at_time <- which(dates == current)
      if (length(at_time)) {
        message(sprintf("Extinction at time %s: %s", format(current, digits = 12L),
                        paste(species[at_time], collapse = ", ")))
      }
    }
    pending_event <- next_event <= nrow(schedule)
    if (current == times[next_row]) {
      states[next_row, ] <- state
      next_row <- next_row + 1L
      if (!is.null(steady_state) && current != times[1L] && !pending_event) {
        rates <- if (is.null(native)) biomass_rates(current, state, plan, live) else
          native_rates(plan, state, live, native)
        if (any(!is.finite(rates))) {
          reason <- "The derivative was nonfinite at a steady-state check."
          end_abort(reason, "end_solver_error", engine = solver$engine, method = solver$method,
                    last_time = current, backend_message = reason)
        }
        limit <- steady_state$atol + steady_state$rtol * abs(state)
        consecutive <- if (all(abs(rates) <= limit)) consecutive + 1L else 0L
        if (consecutive >= steady_state$consecutive) {
          status <- "steady_state"
          break
        }
      }
    }
    if (current == end) break

    # When early stopping is possible, the next observation is a hard
    # boundary. Otherwise the solver can traverse the grid in one segment.
    if (!is.null(steady_state) && !pending_event) {
      boundary <- times[next_row]
      requested <- c(current, boundary)
    } else {
      boundary <- if (pending_event) schedule$time[next_event] else end
      requested <- c(current, times[times > current & times < boundary], boundary)
    }
    segment <- solve_segment(plan, state, requested, solver, live, threshold, native)
    calls <- calls + segment$native_calls
    last <- length(segment$time)
    reached <- segment$time[last]
    removed <- segment$extinct
    if (reached <= current || reached > boundary || (!length(removed) && reached != boundary)) {
      reason <- "The solver stopped without advancing to a new extinction or the segment boundary."
      end_abort(reason, "end_solver_error", engine = solver$engine, method = solver$method,
                last_time = current, backend_message = reason)
    }
    interior <- which(segment$time > current & segment$time < reached)
    if (length(interior)) {
      rows <- seq.int(next_row, length.out = length(interior))
      states[rows, ] <- segment$states[interior, , drop = FALSE]
      next_row <- next_row + length(interior)
    }
    current <- reached
    state <- stats::setNames(as.numeric(segment$states[last, ]), colnames(states))
    cause <- "threshold"
  }
  if (current != end) {
    saved <- seq_len(next_row - 1L)
    times <- times[saved]
    states <- states[saved, , drop = FALSE]
  }
  list(time = times, states = states, status = status, log = extinction_log(species, dates, causes),
       native_calls = calls)
}
