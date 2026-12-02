#' Specify nutrient nodes and producer nutrient parameters
#'
#' Nutrients have their own ordered index. Supply and turnover have one value
#' per nutrient. Concentration and half-saturation have one value for every
#' producer and nutrient pair, including pairs with value zero.
#'
#' @param ... For `nutrient_nodes()`, use `x` for a nonnegative whole-number
#'   count or unique nutrient labels. Alternatively, use `per_producer` for a
#'   nonnegative number of nutrients per producer (default 1). Counts generate
#'   the names `n1`, `n2`, and so on.
#'
#'   Each parameter constructor takes `x`. Supply an unnamed scalar to use
#'   one value throughout. Supply and turnover also accept a full positional
#'   or named nutrient vector. Concentration and half-saturation also accept
#'   a producer-by-nutrient matrix or a complete table with columns
#'   `producer`, `nutrient`, and `value`. Matrix rows follow producer order.
#'   In a table, numeric producer indices refer to positions among all
#'   species. Numeric nutrient indices refer to positions among nutrients.
#'   Each table axis may independently use labels or indices.
#'   All parameter values must be finite and nonnegative. Each constructor
#'   accepts a model specification as the first unnamed argument.
#' @return A component blueprint, or the updated specification in a pipe.
#' @examples
#' nutrient_nodes(c("nitrogen", "phosphorus"))
#' nutrient_turnover(c(phosphorus = 0.2, nitrogen = 0.4))
#' @name nutrient_parameters
NULL

#' @rdname nutrient_parameters
#' @export
nutrient_nodes <- function(...) {
  component_call(nutrient_nodes_recipe, list(...))
}

nutrient_nodes_recipe <- function(x = NULL, per_producer = NULL) {
  id <- "nutrient_nodes"
  if (!is.null(x) && !is.null(per_producer)) {
    end_abort("Specify a nutrient count or labels, or nutrients per producer.", id = id)
  }
  if (is.character(x)) {
    labels <- species_labels(x, "Nutrient labels", id)
    if (anyDuplicated(labels)) end_abort("Nutrient labels must be unique.", id = id)
    return(new_blueprint(id, "names", labels))
  }
  variant <- if (is.null(x)) "per_producer" else "count"
  count <- if (!is.null(x)) x else if (!is.null(per_producer)) per_producer else 1L
  if (!is.numeric(count) || is.object(count) || !is.null(dim(count)) || length(count) != 1L ||
      !is.finite(count) || count < 0 || count > .Machine$integer.max || count != trunc(count)) {
    end_abort("The nutrient count must be a nonnegative whole number.", id = id)
  }
  new_blueprint(id, variant, as.integer(count))
}

#' @rdname nutrient_parameters
#' @export
nutrient_turnover <- function(...) {
  component_call(function(x) rate_recipe("nutrient_turnover", x), list(...))
}

#' @rdname nutrient_parameters
#' @export
nutrient_supply <- function(...) {
  component_call(function(x) rate_recipe("nutrient_supply", x), list(...))
}

#' @rdname nutrient_parameters
#' @export
nutrient_concentration <- function(...) {
  component_call(function(x) nutrient_matrix_recipe("nutrient_concentration", x), list(...))
}

#' @rdname nutrient_parameters
#' @export
nutrient_half_saturation <- function(...) {
  component_call(function(x) nutrient_matrix_recipe("nutrient_half_saturation", x), list(...))
}

nutrient_matrix_recipe <- function(id, x) {
  if (is.data.frame(x)) {
    bp <- species_weight_recipe(id, x, c("producer", "nutrient"))
    names(bp$value) <- c("producer", "nutrient", "value")
    return(bp)
  }
  if (!is.matrix(x) && !inherits(x, "Matrix")) return(rate_recipe(id, x, scalar = TRUE))
  value <- as.matrix(x)
  if (!is.numeric(value) || any(!is.finite(value)) || any(value < 0)) {
    end_abort(sprintf("%s requires a finite nonnegative numeric matrix.", id), id = id)
  }
  rows <- rownames(value)
  columns <- colnames(value)
  if ((nrow(value) > 0L && ncol(value) > 0L && xor(is.null(rows), is.null(columns))) ||
      anyNA(c(rows, columns)) || any(!nzchar(c(rows, columns))) ||
      anyDuplicated(rows) || anyDuplicated(columns)) {
    end_abort(sprintf("Use complete unique labels on both axes of %s, or leave both positional.", id),
              id = id)
  }
  storage.mode(value) <- "double"
  new_blueprint(id, "matrix", value)
}

realise_nutrient_parameter <- function(bp, species_labels, producer_indices, nutrient_labels, path) {
  id <- bp$id
  values <- bp$value
  if (id %in% c("nutrient_turnover", "nutrient_supply")) {
    if (bp$variant == "scalar") values <- rep(values, length(nutrient_labels))
    if (length(values) != length(nutrient_labels) ||
        (bp$variant == "map" && !setequal(names(values), nutrient_labels))) {
      end_abort(sprintf("%s needs a value for every nutrient.", id), id = id, path = path)
    }
    if (bp$variant == "map") values <- values[nutrient_labels]
    return(stats::setNames(as.double(values), nutrient_labels))
  }

  producers <- species_labels[producer_indices]
  axes <- list(producers, nutrient_labels)
  dims <- lengths(axes)
  if (bp$variant == "scalar") {
    return(matrix(values, dims[1L], dims[2L], dimnames = axes))
  }
  if (bp$variant == "matrix") {
    rows <- rownames(values)
    columns <- colnames(values)
    if (!identical(dim(values), dims) ||
        (!is.null(rows) && !setequal(rows, producers)) ||
        (!is.null(columns) && !setequal(columns, nutrient_labels))) {
      end_abort(sprintf("%s must cover all %d producers and %d nutrients.", id, dims[1L], dims[2L]),
                id = id, path = path)
    }
    if (!is.null(rows)) values <- values[match(producers, rows), , drop = FALSE]
    if (!is.null(columns)) values <- values[, match(nutrient_labels, columns), drop = FALSE]
    dimnames(values) <- axes
    return(values)
  }
  # Table producer positions are in the full species index, even when
  # consumers separate two consecutive producer rows of the output matrix.
  i <- if (is.integer(values$producer)) match(values$producer, producer_indices) else
    match(values$producer, producers)
  j <- if (is.integer(values$nutrient)) values$nutrient else match(values$nutrient, nutrient_labels)
  if (anyNA(i) || anyNA(j) || any(j > dims[2L])) {
    end_abort(sprintf("%s refers to an unknown nutrient or an ineligible producer.", id),
              id = id, path = path)
  }
  # The constructor rejects duplicate pairs, so the row count now proves coverage.
  if (nrow(values) != prod(dims)) {
    end_abort(sprintf("%s requires every producer and nutrient pair exactly once.", id),
              id = id, path = path)
  }
  result <- matrix(0, dims[1L], dims[2L], dimnames = axes)
  result[cbind(i, j)] <- values$value
  result
}
