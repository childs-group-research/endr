#' Specify access to environmental stocks
#'
#' @param ... A stock-named numeric profile shared by all actors, a list of
#'   profiles named by actor, a table with `producer` (roots) or `fungus`,
#'   `stock` and `value` columns, or a numeric actor-by-stock matrix.
#'   Coefficients are finite and nonnegative. Omitted pairs have zero access.
#'   Use `list()` to select no routes. Each labelled matrix axis is matched
#'   independently. A specification can precede the data in a pipe.
#' @return A blueprint or an extended specification. Built access properties
#'   are numeric sparse matrices with actor rows and environmental stock columns.
#' @examples
#' root_access(c(labile_P = 1))
#' fungal_access(list(first = c(bound_P = 0.8)))
#' @export
root_access <- function(...) component_call(function(x) access_recipe("root_access", x), list(...))

#' @rdname root_access
#' @export
fungal_access <- function(...) component_call(function(x) access_recipe("fungal_access", x), list(...))

access_recipe <- function(id, x) {
  actor <- if (id == "root_access") "producer" else "fungus"
  check_values <- function(v) {
    if (!is.numeric(v) || any(!is.finite(v)) || any(v < 0)) {
      end_abort(sprintf("%s requires finite nonnegative coefficients.", id), id = id)
    }
  }
  profile <- function(v) {
    check_values(v)
    if (!is.null(dim(v))) end_abort("Supply a named stock profile.", id = id)
    if (length(v)) mapping_labels(names(v), id, TRUE)
    stats::setNames(as.double(v), names(v))
  }
  if (is.data.frame(x)) {
    variant <- "table"
    mapping_columns(x, c(actor, "stock", "value"), id)
    x <- data.frame(actor = mapping_labels(x[[actor]], id), stock = mapping_labels(x$stock, id),
                    value = x$value)
    check_values(x$value)
    if (anyDuplicated(x[c("actor", "stock")])) end_abort("Repeated actor and stock pair.", id = id)
  } else if (is.matrix(x) || inherits(x, "Matrix")) {
    variant <- "matrix"
    if (inherits(x, "Matrix") && !inherits(x, "dMatrix")) end_abort("Supply numeric access.", id = id)
    check_values(if (inherits(x, "sparseMatrix")) x@x else as.matrix(x))
    for (axis in dimnames(x)) if (!is.null(axis)) mapping_labels(axis, id, TRUE)
    x <- methods::as(Matrix::Matrix(x, sparse = TRUE), "generalMatrix")
    x <- methods::as(methods::as(x, "dMatrix"), "CsparseMatrix")
  } else if (is.list(x)) {
    variant <- "profiles"
    if (length(x)) mapping_labels(names(x), id, TRUE)
    x <- lapply(x, profile)
  } else {
    variant <- "profile"
    x <- profile(x)
  }
  new_blueprint(id, variant, x)
}

realise_access <- function(bp, actors, stocks, path) {
  id <- bp$id
  coords <- function(keys, axis) {
    pos <- match(keys, axis)
    if (anyNA(pos)) end_abort(sprintf("Unknown %s label '%s'.", id, keys[which(is.na(pos))[1L]]),
                              id = id, path = path)
    pos
  }
  x <- bp$value
  axes <- list(actors, stocks)
  if (bp$variant == "matrix") {
    if (!identical(dim(x), lengths(axes))) end_abort("Incorrect access dimensions.", id = id, path = path)
    if (!is.null(rownames(x))) x <- x[coords(actors, rownames(x)), , drop = FALSE]
    if (!is.null(colnames(x))) x <- x[, coords(stocks, colnames(x)), drop = FALSE]
    dimnames(x) <- axes
    return(Matrix::drop0(x))
  }
  if (bp$variant == "table") {
    i <- coords(x$actor, actors)
    j <- coords(x$stock, stocks)
    values <- x$value
  } else if (bp$variant == "profile") {
    j <- rep(coords(names(x), stocks), times = length(actors))
    i <- rep(seq_along(actors), each = length(x))
    values <- rep(x, times = length(actors))
  } else {
    i <- rep(coords(names(x), actors), lengths(x))
    j <- unlist(lapply(x, function(v) coords(names(v), stocks)), use.names = FALSE)
    values <- unlist(x, use.names = FALSE)
  }
  Matrix::drop0(Matrix::sparseMatrix(i = as.integer(i), j = as.integer(j), x = as.double(values),
                                     dims = lengths(axes), dimnames = axes))
}
