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

solve_continuous <- function(plan, initial, times, solver) {
  controls <- solver_control(solver$engine, solver$method, solver$rtol, solver$atol,
                             solver$options)
  backend_warnings <- character()
  fail <- function(reason, last_time = times[[1L]]) {
    diagnostic <- paste(unique(c(reason, backend_warnings)), collapse = " ")
    end_abort(sprintf("%s integration failed: %s", controls$method, diagnostic),
              "end_solver_error", engine = controls$engine, method = controls$method,
              last_time = last_time, backend_message = diagnostic)
  }
  rhs <- function(t, y, parms) list(biomass_rates(t, y, parms))
  args <- c(list(y = initial, times = times, func = rhs, parms = plan,
                 method = controls$method, rtol = controls$rtol, atol = controls$atol),
            controls$options)
  out <- tryCatch(
    withCallingHandlers(do.call(deSolve::ode, args), warning = function(w) {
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
  bad <- which(!is.finite(observed) |
                 rowSums(!is.finite(states) | states < -controls$atol) > 0L)
  if (length(bad)) {
    previous <- max(1L, bad[[1L]] - 1L)
    last_time <- if (bad[[1L]] == 1L) times[[1L]] else observed[[previous]]
    fail("The solver returned a nonfinite time or an invalid state value.", last_time)
  }
  status <- attr(out, "istate", exact = TRUE)[1L]
  success <- if (controls$method == "lsodar") 2L else 1L
  last_time <- observed[[length(observed)]]
  if (length(status) != 1L || is.na(status) || status != success) {
    fail(sprintf("Solver return code %s.", paste(status, collapse = " ")), last_time)
  }
  if (!identical(observed, as.double(times))) {
    fail("The solver did not return the complete observation grid.", last_time)
  }
  # Retain any diagnostic issued on a successful integration.
  for (note in unique(backend_warnings)) warning(note, call. = FALSE)
  states[states < 0] <- 0
  dimnames(states) <- list(NULL, c(plan$labels, plan$nutrient_labels))
  states
}
