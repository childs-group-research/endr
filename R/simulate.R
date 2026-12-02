#' Integrate a model on an observation grid
#'
#' Solve the species biomass equations and, for nutrient-limited growth,
#' the nutrient abundance equations at the requested times. Both LSODAR and
#' RADAU support continuous integration with extinction disabled.
#'
#' @param model A built model or specification to build once before integration.
#' @param initial Nonnegative finite initial biomasses. Supply an unnamed scalar
#'   to repeat, one value per species in model order, or a fully named vector.
#' @param times At least two strictly increasing finite observation times.
#' @param ... Reserved. Solver settings must be supplied through `solver`.
#' @param nutrients Initial nutrient abundances for [nutrient_intake()]. Supply
#'   an unnamed scalar to repeat, one value per nutrient in model order, or a
#'   fully named vector. All values must be finite and nonnegative. Models
#'   with logistic growth use `NULL` even if nutrient nodes were declared.
#' @param solver Controls from [solver_control()].
#' @param extinction Use `NULL` for continuous integration without removals.
#' @return An `end_solution` with saved `time`, `status` and `solver`.
#'   Use [biomass_matrix()] to extract the time-by-species observations. The
#'   `nutrients` matrix has one column per integrated nutrient and one row per
#'   observation time.
#' @examples
#' web <- food_web(data.frame(consumer = "grazer", resource = "alga"))
#' run <- simulate_model(default_model(web), c(alga = 0.5, grazer = 0.1),
#'                       times = 0:2, extinction = NULL)
#' biomass_matrix(run)
#' @export
simulate_model <- function(model, initial, times, ..., nutrients = NULL,
                           solver = solver_control(), extinction = NULL) {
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
  values <- solve_continuous(plan, c(biomass, nutrients), times, solver)
  species_columns <- seq_along(biomass)
  nutrient_columns <- length(biomass) + seq_along(nutrient_labels)
  structure(list(time = times, status = "completed", solver = solver,
                 model = model, biomass = values[, species_columns, drop = FALSE],
                 nutrients = values[, nutrient_columns, drop = FALSE]), class = "end_solution")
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
