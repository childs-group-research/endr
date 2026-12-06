#' Configure the continuous solver for species and nutrients
#'
#' @param engine The solver package, `"deSolve"`.
#' @param method The integration method, `"lsodar"` or `"radau"`.
#' @param rtol,atol Positive finite relative and absolute error tolerances.
#' @param options A named list of optional settings: `hini` (initial step
#'   size), `hmax` (maximum step size) and `maxsteps` (positive integer
#'   step limit). Step sizes are positive and use model time units.
#' @return An `end_solver_control` for [simulate_model()].
#' @export
solver_control <- function(engine = "deSolve", method = "lsodar", rtol = 1e-8,
                           atol = 1e-14, options = list()) {
  if (!identical(engine, "deSolve")) end_abort("The supported solver engine is 'deSolve'.")
  if (!identical(method, "lsodar") && !identical(method, "radau")) {
    end_abort("Choose solver method 'lsodar' or 'radau'.")
  }
  positive_scalar <- function(x) {
    is.numeric(x) && !is.object(x) && is.null(dim(x)) &&
      length(x) == 1L && is.finite(x) && x > 0
  }
  if (!positive_scalar(rtol) || !positive_scalar(atol)) {
    end_abort("rtol and atol must each be a positive finite number.")
  }
  if (!is.list(options) || !is.null(dim(options))) {
    end_abort("Supply solver options in a named list.")
  }
  keys <- names(options)
  if (length(options) != length(keys) || anyDuplicated(keys) ||
      any(!keys %in% c("hini", "hmax", "maxsteps"))) {
    end_abort("Use each solver option at most once, named 'hini', 'hmax' or 'maxsteps'.")
  }
  for (name in keys) {
    value <- options[[name]]
    if (!positive_scalar(value)) end_abort(sprintf("'%s' must be a positive finite number.", name))
    if (name == "maxsteps" && (value != trunc(value) || value > .Machine$integer.max)) {
      end_abort("'maxsteps' must be a positive integer within R's integer range.")
    }
  }
  structure(list(engine = engine, method = method, rtol = as.double(rtol),
                 atol = as.double(atol), options = options), class = "end_solver_control")
}

with_native_segment <- function(segment, code) {
  previous <- .Call(C_endr_bound_segment)
  on.exit(.Call(C_endr_bind_segment, previous))
  .Call(C_endr_bind_segment, segment)
  force(code)
}

solve_segment <- function(plan, initial, times, solver, live, threshold, native = plan$cache$pointer) {
  controls <- solver_control(solver$engine, solver$method, solver$rtol, solver$atol,
                             solver$options)
  times <- as.double(times)
  active <- if (is.null(threshold)) integer() else which(live)
  if (length(threshold) == 1L) threshold <- rep(threshold, length(live))
  backend_warnings <- character()
  fail <- function(reason, last_time = times[[1L]]) {
    diagnostic <- paste(unique(c(reason, backend_warnings)), collapse = " ")
    end_abort(sprintf("%s integration failed: %s", controls$method, diagnostic),
              "end_solver_error", engine = controls$engine, method = controls$method,
              last_time = last_time, backend_message = diagnostic)
  }
  args <- c(list(y = initial, times = times, method = controls$method,
                 rtol = controls$rtol, atol = controls$atol), controls$options)
  segment <- NULL
  if (is.null(native)) {
    rates <- function(t, y) biomass_rates(t, y, plan, live)
    args$func <- function(t, y, parms) list(rates(t, y))
    args$parms <- plan
  } else {
    segment <- .Call(C_endr_segment, native, live, as.double(initial), as.double(threshold))
    rates <- function(t, y) .Call(C_endr_segment_values, segment, as.double(y), FALSE)
    args <- c(args, list(func = "endr_rhs", dllname = "endr", parms = numeric(),
                         initfunc = NULL, nout = 0L))
  }
  # LSODAR normally interpolates back to the last output after stepping
  # beyond it. The pre-intervention model is valid only through this boundary.
  if (controls$method == "lsodar") args$tcrit <- times[length(times)]
  if (length(active)) {
    start_gap <- initial[active] - threshold[active]
    start_slope <- rates(times[1L], initial)[active]
    falling <- start_slope < 0
    if (any(falling)) {
      first <- min(start_gap[falling] / -start_slope[falling])
      if (times[1L] + first <= times[1L]) {
        fail("Extinction root is too close to the segment start to advance time.")
      }
      # RADAU's automatic first step can straddle a very close starting
      # root without registering it. Start inside the estimated interval.
      if (controls$method == "radau" && first < 1e-6) {
        args$hini <- min(c(args$hini, first))
      }
    }
    if (is.null(segment)) {
      args$rootfunc <- function(t, y, parms) {
        downward_root_values(y[active] - threshold[active], rates(t, y)[active], start_gap)
      }
    } else {
      args$rootfunc <- paste0("endr_root_", controls$method)
      args$nroot <- length(active)
    }
    args$events <- list(func = function(t, y, parms) y, root = TRUE,
                        terminalroot = seq_along(active))
  }
  integrate <- function() {
    if (is.null(segment)) do.call(deSolve::ode, args)
    else with_native_segment(segment, do.call(deSolve::ode, args))
  }
  out <- tryCatch(
    withCallingHandlers(integrate(), warning = function(w) {
      backend_warnings <<- c(backend_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) fail(conditionMessage(e))
  )
  if (!is.matrix(out) || !is.numeric(out) || !nrow(out) ||
      ncol(out) != length(initial) + 1L) {
    fail("The solver returned an invalid state matrix.")
  }

  # Read by position because an ecological state can have the name 'time'.
  observed <- as.double(out[, 1L])
  states <- out[, -1L, drop = FALSE]
  bad <- which(!is.finite(observed) | rowSums(!is.finite(states)) > 0L)
  if (length(bad)) {
    previous <- max(1L, bad[[1L]] - 1L)
    last_time <- if (bad[[1L]] == 1L) times[[1L]] else observed[[previous]]
    fail("The solver returned a nonfinite time or an invalid state value.", last_time)
  }
  status <- attr(out, "istate", exact = TRUE)[1L]
  success <- if (controls$method == "lsodar") 2L else 1L
  root_status <- if (controls$method == "lsodar") 3L else -2L
  last <- length(observed)
  last_time <- observed[last]
  root <- length(active) > 0L && identical(status, root_status)
  if (!root && !identical(status, success)) {
    fail(sprintf("Solver return code %s.", paste(status, collapse = " ")), last_time)
  }
  if (!root && !identical(observed, times)) {
    fail("The solver did not return the complete observation grid.", last_time)
  }
  extinct <- integer()
  if (length(active)) {
    if (root) {
      logged <- attr(out, "troot", exact = TRUE)
      if (length(logged) != 1L || !is.finite(logged) ||
          abs(logged - last_time) > root_time_roundoff(last_time)) {
        fail("Terminal status without a matching root time.", last_time)
      }
      before <- observed[-last]
      if (!identical(before, times[seq_along(before)]) || last_time < times[1L] ||
          last_time > times[length(times)] + root_time_roundoff(last_time) ||
          (length(before) && last_time < before[length(before)] - root_time_roundoff(last_time))) {
        fail("Invalid observation grid at the reported extinction.", last_time)
      }
    }
    # LSODAR can report ordinary completion for a root at the final time.
    y <- as.numeric(states[last, ])
    slope <- rates(last_time, y)
    hit <- segment_crossing(active, threshold, y, slope, last_time, root)
    extinct <- hit$indices
    if (root) {
      if (!length(extinct)) fail("No downward crossing at the reported root.", last_time)
      # Refine the backend's root estimate with its local slope. In particular,
      # RADAU may return a state slightly beyond the first crossing.
      estimate <- last_time + hit$offset
      finish <- times[length(times)]
      corrected <- min(estimate, finish)
      if (estimate > finish + root_time_roundoff(finish)) extinct <- integer()
      nearest <- times[-1L][which.min(abs(times[-1L] - corrected))]
      if (abs(corrected - nearest) <= root_time_roundoff(corrected)) corrected <- nearest
      if (corrected <= times[1L]) fail("Extinction root made no time progress.", times[1L])
      states[last, ] <- y + (corrected - last_time) * slope
      states[last, extinct] <- threshold[extinct]
      observed[last] <- corrected
      # RADAU can return both the observation and a root one ULP later.
      keep <- c(which(observed[-last] < corrected), last)
      observed <- observed[keep]
      states <- states[keep, , drop = FALSE]
      if (!identical(observed[-length(observed)], times[times < corrected])) {
        fail("Incomplete observation grid before the reported extinction.", corrected)
      }
    }
    # A backend can ignore a root effectively coincident with the beginning
    # of its segment. Never return an apparently successful live trajectory
    # through a material downward crossing in this case.
    tolerance <- controls$atol + controls$rtol * threshold[active]
    below <- sweep(states[, active, drop = FALSE], 2L, threshold[active] - tolerance, "<")
    missed <- which(rowSums(below) > 0L)
    if (length(missed)) {
      fail("A live species passed below its extinction threshold without a located crossing.",
           observed[max(1L, missed[1L] - 1L)])
    }
  }
  bad <- which(rowSums(!is.finite(states) | states < -controls$atol) > 0L)
  if (length(bad)) fail("Invalid state value.", observed[max(1L, bad[1L] - 1L)])
  # Retain any diagnostic issued on a successful integration.
  for (note in unique(backend_warnings)) warning(note, call. = FALSE)
  states[states < 0] <- 0
  dimnames(states) <- list(NULL, c(plan$labels, plan$nutrient_labels, plan$fungal_labels))
  counts <- if (is.null(segment)) c(rhs = 0, root = 0) else .Call(C_endr_segment_counts, segment)
  list(time = observed, states = states, extinct = extinct, native_calls = counts)
}
