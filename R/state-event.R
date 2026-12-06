#' Schedule a change to species biomasses or nutrient abundances
#'
#' @param times Finite, strictly increasing times within the simulation
#'   interval, including its endpoints. An empty numeric vector schedules
#'   no updates.
#' @param update A function called as `update(time, state, model)`. Its
#'   `state` argument is a list containing named numeric vectors `species`
#'   and `nutrients` in model order, plus `fungi` in communities with fungal
#'   states. Return the same fields, with one
#'   finite nonnegative value for every label. Use `numeric(0)` for an empty
#'   compartment. A species that is already extinct must stay at zero.
#' @return A scheduled event for the `events` list in [simulate_model()].
#'   Events sharing a time are applied in list order, after any continuous
#'   extinction. Each saved observation includes all updates at that time.
#' @examples
#' harvest <- state_event(1, function(time, state, model) {
#'   state$species["kelp"] <- state$species["kelp"] / 2
#'   state
#' })
#' model <- default_model(species("kelp"), food_web(matrix(0, 1, 1)))
#' run <- simulate_model(model, 1, 0:2, events = list(harvest))
#' biomass_matrix(run)
#' @export
state_event <- function(times, update) {
  if (missing(times) || !is.numeric(times) || is.object(times) || !is.null(dim(times)) ||
      any(!is.finite(times)) || is.unsorted(times, strictly = TRUE)) {
    end_abort("Supply finite, strictly increasing event times.")
  }
  if (missing(update) || !is.function(update)) {
    end_abort("Supply an update function taking time, state and model.")
  }
  structure(list(times = as.double(times), update = update), class = "end_state_event")
}

prepare_state_events <- function(events, times) {
  if (!is.list(events) || is.object(events) || !is.null(dim(events))) {
    end_abort("Supply an ordered list of state_event() objects.")
  }
  dates <- lapply(events, function(event) {
    if (!inherits(event, "end_state_event")) end_abort("Each event must come from state_event().")
    validated <- state_event(event$times, event$update)
    if (any(validated$times < times[1L] | validated$times > times[length(times)])) {
      end_abort("Scheduled event times must lie within the simulation interval.")
    }
    validated$times
  })
  schedule <- data.frame(time = as.double(unlist(dates, use.names = FALSE)),
                         event = rep(seq_along(events), lengths(dates)))
  schedule[order(schedule$time, schedule$event), , drop = FALSE]
}

apply_state_event <- function(event, time, state, model) {
  plan <- model[["plan"]]
  columns <- state_columns(plan)
  if (!length(columns$fungi)) columns$fungi <- NULL
  compartments <- lapply(columns, function(i) state[i])
  updated <- tryCatch(event$update(time, compartments, model), error = function(e) {
    end_abort(sprintf("State update at time %s failed: %s", time, conditionMessage(e)), time = time)
  })
  if (!is.list(updated) || is.object(updated) || !is.null(dim(updated)) ||
      length(updated) != length(compartments) || !setequal(names(updated), names(compartments))) {
    end_abort(sprintf("Return the state fields %s.", paste(names(compartments), collapse = ", ")), time = time)
  }
  for (field in names(compartments)) {
    x <- updated[[field]]
    labels <- names(compartments[[field]])
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != length(labels) ||
        !setequal(names(x), labels) || any(!is.finite(x)) || any(x < 0)) {
      end_abort(sprintf("Return one named finite nonnegative value for every %s state.", field),
                time = time)
    }
    compartments[[field]] <- stats::setNames(as.double(x[labels]), labels)
  }
  do.call(c, unname(compartments))
}
