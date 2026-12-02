#' Integrate a model on an observation grid
#'
#' Solve the continuous biomass equations at the requested times. This stage
#' supports species-only runs with extinction disabled, using either LSODAR or
#' RADAU. An incomplete model reports all missing simulation components.
#'
#' @param model A built model or specification to build once before integration.
#' @param initial Nonnegative finite initial biomasses. Supply an unnamed scalar
#'   to repeat, one value per species in model order, or a fully named vector.
#' @param times At least two strictly increasing finite observation times.
#' @param ... Reserved. Solver settings must be supplied through `solver`.
#' @param solver Controls from [solver_control()].
#' @param extinction Use `NULL` for continuous integration without removals.
#' @return An `end_solution` with saved `time`, `status` and `solver`.
#'   Use [biomass_matrix()] to extract the time-by-species observations.
#' @examples
#' web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
#' run <- simulate_model(default_model(web), c(alga = 0.5, grazer = 0.1),
#'                       times = 0:2, extinction = NULL)
#' biomass_matrix(run)
#' @export
simulate_model <- function(model, initial, times, ..., solver = solver_control(), extinction = NULL) {
  if (...length()) end_abort("Unknown simulation argument. Pass solver settings in solver_control().")
  if (!is.null(extinction)) end_abort("This continuous solver requires extinction = NULL.")
  if (!inherits(solver, "end_solver_control")) end_abort("Supply a solver_control() object.")
  if (inherits(model, "end_spec")) model <- build_model(model)
  check_model(model)
  if (!is.numeric(times) || !is.null(dim(times)) || length(times) < 2L ||
      any(!is.finite(times)) || is.unsorted(times, strictly = TRUE)) {
    end_abort("Supply at least two finite, strictly increasing observation times.")
  }
  times <- as.double(times)
  labels <- model$species$names
  initial <- align_initial_biomass(initial, labels)
  values <- solve_continuous(model[["plan"]], initial, times, solver)
  structure(list(time = times, status = "completed", solver = solver,
                 model = model, biomass = values), class = "end_solution")
}

align_initial_biomass <- function(x, labels) {
  if (!is.numeric(x) || !is.null(dim(x)) || any(!is.finite(x)) || any(x < 0)) {
    end_abort("Initial biomasses must be finite nonnegative numbers.")
  }
  if (!is.null(names(x))) {
    if (length(x) != length(labels) || !setequal(names(x), labels)) {
      end_abort("Named initial biomasses must identify every species exactly once.")
    }
    x <- x[labels]
  } else if (length(x) == 1L) {
    x <- rep(x, length(labels))
  } else if (length(x) != length(labels)) {
    end_abort("Supply a scalar initial biomass or one value per species.")
  }
  stats::setNames(as.double(x), labels)
}

#' Extract the saved biomasses
#'
#' @param x A solution from [simulate_model()].
#' @param species Species labels or positive whole-number indices, in the
#'   desired order. The default selects all species.
#' @return A double matrix with one row per saved time and one labelled column
#'   per selected species, including for an empty or single-species selection.
#' @export
biomass_matrix <- function(x, species = NULL) {
  if (!inherits(x, "end_solution")) end_abort("Supply a solution from simulate_model().")
  biomass <- x[["biomass"]]
  if (is.null(species)) return(biomass)
  if (!is.null(dim(species)) || anyNA(species) || anyDuplicated(species)) {
    end_abort("Species selectors must be a vector of unique labels or indices.")
  }
  if (is.character(species)) {
    if (any(!species %in% colnames(biomass))) end_abort("Unknown species label.")
  } else if (!is.numeric(species) || any(!is.finite(species)) ||
             any(species != trunc(species) | species < 1L | species > ncol(biomass))) {
    end_abort("Species indices must be positive whole numbers within the model.")
  }
  biomass[, species, drop = FALSE]
}
