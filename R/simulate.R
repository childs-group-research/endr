#' Integrate a model on an observation grid
#'
#' Solve the biomass equations for food-web species, the environmental stock
#' equations for nutrient-limited growth and, where present, the equations
#' for fungal partners. Both LSODAR and
#' RADAU locate downward crossings of species extinction thresholds between
#' observations.
#'
#' @param model A built model or specification to build once before integration.
#' @param initial Nonnegative finite initial biomasses. Supply an unnamed scalar
#'   to repeat, one value per species in model order, or a fully named vector.
#' @param times At least two strictly increasing finite observation times.
#' @param ... Reserved. Solver settings must be supplied through `solver`.
#' @param nutrients Initial abundances for the pools in [nutrient_intake()] or
#'   the stocks in [mycorrhizal_intake()]. Supply an unnamed scalar to repeat,
#'   one value per pool or stock in model order, or a
#'   fully named vector. All values must be finite and nonnegative. Models
#'   with logistic growth use `NULL` even if nutrient nodes were declared.
#' @param fungi Initial fungal biomasses for [mycorrhizal_intake()]. Supply an
#'   unnamed scalar or a complete positional or named vector when fungi are present.
#' @param solver Controls from [solver_control()].
#' @param extinction Controls from [extinction_control()]. Use `NULL` to
#'   disable threshold detection. Species initially at zero stay extinct.
#' @param steady_state Optional [steady_state_control()] for early stopping.
#'   After the initial time, test the rates of all integrated states on the observation
#'   grid. The default `NULL` integrates to the final requested time.
#' @param events A list of [state_event()] updates. At a shared time, the
#'   solver applies continuous extinctions first and updates in list order.
#'   Saved observations show the resulting state.
#' @param show_degenerated A single logical. By default, report an empty or
#'   disconnected final topology, isolated producers and starving consumers
#'   in one message. Use [get_topology()] to inspect the final live graph.
#' @param backend An optional derivative backend as in [build_model()]. Omit it
#'   to inherit a built model's selection. An explicit `"auto"` selects again
#'   using the realised model. An override applies only to this simulation.
#' @return An `end_solution` with saved `time`, `status` and `solver`.
#'   Status is `"steady_state"` when the stopping criterion is met, including
#'   at the final observation, and `"completed"` for other successful runs.
#'   Use [state_index()] to see the integrated state order and [biomass_matrix()]
#'   for food-web species, [nutrient_matrix()] for stocks and [fungal_matrix()]
#'   for fungal partners. Read
#'   removal times and causes with [extinctions()].
#' @examples
#' web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
#' run <- simulate_model(default_model(web), c(alga = 0.5, grazer = 0.1),
#'                       times = 0:2, extinction = NULL)
#' biomass_matrix(run)
#' @export
simulate_model <- function(model, initial, times, ..., nutrients = NULL, fungi = NULL,
                           solver = solver_control(), extinction = extinction_control(),
                           steady_state = NULL, events = list(), show_degenerated = TRUE,
                           backend = "auto") {
  if (...length()) end_abort("Unknown simulation argument. Pass solver settings in solver_control().")
  if (!is.logical(show_degenerated) || length(show_degenerated) != 1L ||
      !is.null(dim(show_degenerated)) || is.na(show_degenerated)) {
    end_abort("Supply TRUE or FALSE for show_degenerated.")
  }
  if (!is.null(extinction) && !inherits(extinction, "end_extinction_control")) {
    end_abort("Supply extinction_control() or NULL.")
  }
  if (!is.null(steady_state)) {
    if (!inherits(steady_state, "end_steady_state_control")) {
      end_abort("Supply steady_state_control() or NULL.")
    }
    steady_state <- steady_state_control(steady_state$atol, steady_state$rtol, steady_state$consecutive)
  }
  if (!inherits(solver, "end_solver_control")) end_abort("Supply a solver_control() object.")
  inherit_backend <- missing(backend)
  from_spec <- inherits(model, "end_spec")
  if (from_spec) {
    model <- build_model(model, backend = backend)
    inherit_backend <- TRUE
  }
  check_model(model)
  model <- restore_native_model(model)
  choice <- if (inherit_backend) model[["plan"]]$cache else
    select_backend(model[["plan"]], check_backend_request(backend))
  if (!is.numeric(times) || !is.null(dim(times)) || length(times) < 2L ||
      any(!is.finite(times)) || is.unsorted(times, strictly = TRUE)) {
    end_abort("Supply at least two finite, strictly increasing observation times.")
  }
  times <- as.double(times)
  plan <- model[["plan"]]
  biomass <- align_initial_state(initial, plan$labels, "species")
  nutrient_labels <- plan$nutrient_labels
  if (length(nutrient_labels) && is.null(nutrients)) {
    end_abort("Supply initial nutrient abundances in nutrients for nutrient-limited growth.")
  }
  if (!length(nutrient_labels) && !is.null(nutrients)) {
    end_abort("This growth law has no nutrient states. Supply nutrients = NULL.")
  }
  if (length(nutrient_labels)) nutrients <- align_initial_state(nutrients, nutrient_labels, "nutrients")
  if (length(plan$fungal_labels)) {
    if (is.null(fungi)) end_abort("Supply initial fungal biomasses in fungi.")
    fungi <- align_initial_state(fungi, plan$fungal_labels, "fungi")
  } else if (length(fungi)) {
    end_abort("This community has no fungal states.")
  }
  if (!from_spec && !is.null(choice$notice)) message(choice$notice)
  run <- integrate_states(model, c(biomass, nutrients, fungi), times, solver, extinction,
                          steady_state, events, native = choice$pointer)
  info <- choice$info
  info$adapter <- if (is.null(choice$pointer)) "r" else "native"
  columns <- state_columns(plan)
  solution <- structure(
    list(time = run$time, status = run$status, solver = solver, model = model,
         backend = info, native_calls = run$native_calls,
         extinction = extinction, steady_state = steady_state, events = events, extinctions = run$log,
         biomass = run$states[, columns$species, drop = FALSE],
         nutrients = run$states[, columns$nutrients, drop = FALSE],
         fungi = run$states[, columns$fungi, drop = FALSE]),
    class = "end_solution"
  )
  if (show_degenerated) report_final_topology(solution)
  solution
}

align_initial_state <- function(x, labels, compartment) {
  if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)) || any(x < 0)) {
    end_abort(sprintf("Initial values for %s must be finite nonnegative numbers.", compartment))
  }
  if (!is.null(names(x))) {
    if (length(x) != length(labels) || !setequal(names(x), labels)) {
      end_abort(sprintf("Supply each name in the %s index exactly once.", compartment))
    }
    x <- x[labels]
  } else if (length(x) == 1L) {
    x <- rep(x, length(labels))
  } else if (length(x) != length(labels)) {
    end_abort(sprintf("Supply a scalar or one initial value per entry in the %s index.", compartment))
  }
  stats::setNames(as.double(x), labels)
}
