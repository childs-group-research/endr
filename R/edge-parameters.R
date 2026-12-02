# Weighted trophic edges use the same endpoint convention as food_web().
# Keep all rows of a table, including zeros that explicitly declare a link.
trophic_weight_recipe <- function(id, x, preset, upper = Inf) {
  if (is.matrix(x) || inherits(x, "Matrix")) {
    value <- weighted_species_matrix(x, id, upper)
    return(new_blueprint(id, "matrix", value))
  }
  if (is.data.frame(x)) {
    if (sum(names(x) %in% "value") != 1L) {
      end_abort(sprintf("The %s edge table needs exactly one value column.", id), id = id)
    }
    edges <- tryCatch(food_web_recipe(x)$value, end_input_error = function(e) {
      e$id <- id
      stop(e)
    })
    value <- x[["value"]]
    if (!is.numeric(value) || is.object(value) || !is.null(dim(value))) {
      end_abort(sprintf("The %s value column must be numeric.", id), id = id)
    }
    check_edge_values(value, id, upper)
    edges$value <- as.double(value)
    return(new_blueprint(id, "edges", edges))
  }
  rate_recipe(id, x, preset, scalar = TRUE, upper = upper)
}

check_edge_values <- function(values, id, upper) {
  if (any(!is.finite(values)) || any(values < 0 | values > upper)) {
    end_abort(sprintf("%s weights must be finite and between 0 and %s.", id, upper), id = id)
  }
}

weighted_species_matrix <- function(x, id, upper = Inf) {
  if (nrow(x) != ncol(x) || !(is.numeric(x) || inherits(x, c("dMatrix", "iMatrix")))) {
    end_abort(sprintf("%s requires a square numeric matrix.", id), id = id)
  }
  rows <- rownames(x)
  columns <- colnames(x)
  if (xor(is.null(rows), is.null(columns)) || anyNA(c(rows, columns)) ||
      any(!nzchar(c(rows, columns))) || anyDuplicated(rows) || anyDuplicated(columns) ||
      !setequal(rows, columns)) {
    end_abort(sprintf("Both axes of %s must be fully labelled or both positional.", id), id = id)
  }
  if (anyNA(x)) end_abort(sprintf("%s weights cannot contain missing values.", id), id = id)
  coords <- Matrix::which(x != 0, arr.ind = TRUE)
  values <- as.double(x[coords])
  check_edge_values(values, id, upper)
  Matrix::sparseMatrix(i = coords[, 1L], j = coords[, 2L], x = values,
                       dims = dim(x), dimnames = list(rows, columns))
}

weighted_web <- function(bp) {
  if (bp$variant == "matrix") return(food_web(bp$value != 0))
  food_web(bp$value)
}

realise_trophic_weights <- function(bp, adjacency, path) {
  labels <- rownames(adjacency)
  weights <- bp$value
  if (bp$variant == "matrix") {
    if (nrow(weights) != nrow(adjacency) ||
        (!is.null(rownames(weights)) && !setequal(rownames(weights), labels))) {
      end_abort(sprintf("%s matrix axes must cover all model species.", bp$id),
                id = bp$id, path = path)
    }
    if (!is.null(rownames(weights))) weights <- weights[labels, labels, drop = FALSE]
    dimnames(weights) <- dimnames(adjacency)
    coords <- Matrix::which(weights != 0, arr.ind = TRUE)
  } else {
    if (is.integer(weights$consumer)) {
      i <- weights$consumer
      j <- weights$resource
    } else {
      i <- match(weights$consumer, labels)
      j <- match(weights$resource, labels)
    }
    if (anyNA(i) || anyNA(j) || any(i > length(labels) | j > length(labels))) {
      end_abort(sprintf("%s references species outside the model.", bp$id),
                id = bp$id, path = path)
    }
    coords <- cbind(i, j)
    weights <- Matrix::sparseMatrix(i = i, j = j, x = weights$value,
                                    dims = dim(adjacency), dimnames = dimnames(adjacency))
  }
  if (any(!adjacency[coords])) {
    end_abort(sprintf("%s includes a pair outside the food web.", bp$id), id = bp$id, path = path)
  }
  weights
}
