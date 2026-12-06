#' Inspect the order of the integrated states
#'
#' Species precede environmental stocks and fungi. A nutrient-intake model integrates nutrient
#' abundances. A logistic model integrates species alone, even when its
#' structural network contains nutrient nodes.
#'
#' @param x A solution from [simulate_model()].
#' @return A data frame with the one-based `state_index`, the `compartment`
#'   (`"species"`, `"nutrients"` or `"fungi"`), the one-based `index` within the
#'   compartment and the state `name`. Within each compartment, the order
#'   matches the columns of [biomass_matrix()] or [nutrient_matrix()].
#' @examples
#' web <- food_web(list(grazer = "alga"))
#' model <- default_model(web, nutrient_nodes(c("N", "P")))
#' run <- simulate_model(model, initial = 0.5, times = 0:2, nutrients = 2)
#' state_index(run)
#' @export
state_index <- function(x) {
  species <- colnames(biomass_matrix(x))
  nutrients <- colnames(nutrient_matrix(x))
  fungi <- colnames(fungal_matrix(x))
  labels <- c(species, nutrients, fungi)
  data.frame(state_index = seq_along(labels),
             compartment = rep(c("species", "nutrients", "fungi"), c(length(species), length(nutrients), length(fungi))),
             index = c(seq_along(species), seq_along(nutrients), seq_along(fungi)),
             name = labels, stringsAsFactors = FALSE)
}

#' Extract species biomasses or nutrient abundances
#'
#' @param x A solution from [simulate_model()].
#' @param species,nutrients,fungi A vector of unique labels or positive whole-number
#'   indices in the desired order, within the corresponding compartment.
#'   `NULL` selects all states in that compartment.
#' @return A double matrix with one row per saved time and one labelled column
#'   per selected state. Pair the rows with `x$time`. An empty selection or a
#'   model without nutrient states yields a matrix with zero columns for that
#'   selection or compartment. A single selected state gives a one-column matrix.
#' @seealso [state_index()]
#' @examples
#' web <- food_web(list(grazer = "alga"))
#' model <- default_model(web, nutrient_nodes(c("N", "P")))
#' run <- simulate_model(model, initial = 0.5, times = 0:2, nutrients = 2)
#' biomass_matrix(run, "alga")
#' nutrient_matrix(run, c("P", "N"))
#' @export
biomass_matrix <- function(x, species = NULL) {
  solution_matrix(x, "biomass", species)
}

#' @rdname biomass_matrix
#' @export
nutrient_matrix <- function(x, nutrients = NULL) {
  solution_matrix(x, "nutrients", nutrients)
}

#' @rdname biomass_matrix
#' @export
fungal_matrix <- function(x, fungi = NULL) solution_matrix(x, "fungi", fungi)

state_columns <- function(plan) {
  n <- length(plan$labels)
  k <- length(plan$nutrient_labels)
  list(species = seq_len(n), nutrients = n + seq_len(k), fungi = n + k + seq_along(plan$fungal_labels))
}

solution_matrix <- function(x, field, select) {
  if (!inherits(x, "end_solution")) end_abort("Supply a solution from simulate_model().")
  values <- x[[field]]
  if (is.null(values) && field %in% c("nutrients", "fungi")) {
    # Saved species-only solutions predate the nutrient matrix field.
    values <- x[["biomass"]][, integer(), drop = FALSE]
  }
  if (is.null(select)) return(values)
  if ((!is.character(select) && !is.numeric(select)) || !is.null(dim(select)) ||
      anyNA(select) || anyDuplicated(select)) {
    end_abort(sprintf("Select %s columns with a vector of unique labels or indices.", field))
  }
  if (is.character(select)) {
    select <- match(select, colnames(values))
    if (anyNA(select)) end_abort(sprintf("Unknown column label for %s.", field))
  } else if (any(!is.finite(select) | select != trunc(select) | select < 1L | select > ncol(values))) {
    end_abort(sprintf("Column indices for %s must be positive whole numbers within the compartment.", field))
  }
  values[, select, drop = FALSE]
}
